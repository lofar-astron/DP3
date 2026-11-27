// PhaseShift.cc: DPPP step class to shift the data to another phase center
// Copyright (C) 2020 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later
//
// @author Ger van Diepen

#include "PhaseShift.h"

#include "base/Direction.h"
#include "base/DPBuffer.h"
#include "base/DPInfo.h"

#include "common/ParameterSet.h"
#include "common/StreamUtil.h"

#include <schaapcommon/threading/dynamicfor.h>

#include <casacore/casa/Arrays/MatrixMath.h>
#include <casacore/casa/Quanta/Quantum.h>
#include <casacore/casa/Quanta/MVAngle.h>
#include <casacore/casa/BasicSL/Constants.h>
#include <casacore/measures/Measures/MEpoch.h>

#include <cmath>
#include <iostream>
#include <iomanip>

#include <boost/algorithm/string/case_conv.hpp>

using dp3::base::DPBuffer;
using dp3::base::DPInfo;
using dp3::base::FlagCounter;
using dp3::common::operator<<;

using casacore::IPosition;
using casacore::Matrix;
using casacore::MDirection;
using casacore::MEpoch;
using casacore::MVEpoch;

namespace dp3 {
namespace steps {

namespace {
inline MDirection::Types GetFrame(const std::string& frame_string) {
  if (frame_string.empty()) {
    return MDirection::J2000;
  } else {
    MDirection::Types frame;
    const bool success =
        MDirection::getType(frame, boost::to_upper_copy(frame_string));
    if (!success)
      throw std::runtime_error("Invalid frame specified in phase shift step: " +
                               frame_string);
    return frame;
  }
}

}  // namespace

PhaseShift::PhaseShift(const common::ParameterSet& parset,
                       const std::string& prefix)
    : name_(prefix),
      center_(parset.getStringVector(prefix + "phasecenter",
                                     std::vector<std::string>{})),
      frame_(GetFrame(parset.getString(prefix + "frame", ""))) {}

PhaseShift::PhaseShift(const common::ParameterSet& parset,
                       const std::string& prefix,
                       const std::vector<std::string>& defVal)
    : name_(prefix),
      center_(parset.getStringVector(prefix + "phasecenter", defVal)),
      frame_(GetFrame(parset.getString(prefix + "frame", ""))) {}

void PhaseShift::updateInfo(const DPInfo& infoIn) {
  Step::updateInfo(infoIn);
  GetWritableInfoOut().setMetaChanged();
  // Default phase center is the original one.
  MDirection newDir(infoIn.originalPhaseCenter());
  moving_frame_ = infoIn.phaseCenter().getRef().getType() != MDirection::J2000;
  if (!center_.empty()) {
    newDir = handleCenter();
  }
  if (frame_ != MDirection::J2000) {
    if (center_.empty())
      newDir = MDirection(frame_);
    else
      newDir = MDirection(newDir.getAngle(), frame_);
    moving_frame_ = true;
  }
  GetWritableInfoOut().setPhaseCenter(newDir);

  if (moving_frame_) {
    // Moving directions need an epoch to be converted to J2000.
    meas_frame_.set(infoIn.arrayPosCopy());
    meas_frame_.set(MEpoch(MVEpoch(infoIn.startTime() / 86400.0), MEpoch::UTC));
    frame_to_j2000_.set(newDir,
                        MDirection::Ref(MDirection::J2000, meas_frame_));
    input_to_j2000_.set(infoIn.phaseCenter(),
                        MDirection::Ref(MDirection::J2000, meas_frame_));
    updateConversionWhenMoving(infoIn.startTime());
  } else {
    const base::Direction new_direction(newDir.getValue().get()[0],
                                        newDir.getValue().get()[1]);
    const base::Direction old_direction(
        infoIn.phaseCenter().getValue().get()[0],
        infoIn.phaseCenter().getValue().get()[1]);
    updateConversionMatrix(old_direction, new_direction);
  }

  // Calculate 2*pi*freq/C to get correct phase term (in wavelengths).
  const std::vector<double>& freq = infoIn.chanFreqs();
  frequency_over_c_.reserve(freq.size());
  for (unsigned int i = 0; i < freq.size(); ++i) {
    frequency_over_c_.push_back(2.0 * M_PI * freq[i] / casacore::C::c);
  }

  std::array<size_t, 2> phasors_shape{infoIn.nbaselines(), infoIn.nchan()};
  phasors_.resize(phasors_shape);
}

void PhaseShift::show(std::ostream& os) const {
  os << "PhaseShift " << name_ << '\n';
  os << "  phasecenter:    " << center_ << '\n';
  os << "  frame:          " << MDirection::showType(frame_) << '\n';
}

void PhaseShift::showTimings(std::ostream& os, double duration) const {
  os << "  ";
  FlagCounter::showPerc1(os, timer_.getElapsed(), duration);
  os << " PhaseShift " << name_ << '\n';
}

bool PhaseShift::process(std::unique_ptr<base::DPBuffer> buffer) {
  StepProcessingStart();
  timer_.start();

  int ncorr = buffer->GetData().shape(2);
  int nchan = buffer->GetData().shape(1);
  int nbl = buffer->GetData().shape(0);
  if (moving_frame_) {
    updateConversionWhenMoving(buffer->GetTime());
  }
  const double* mat1 = euler_matrix_.data();

  schaapcommon::StaticFor<size_t> loop;
  loop.Run(0, nbl, [&](size_t begin, size_t end) {
    for (unsigned int bl = begin; bl != end; ++bl) {
      std::complex<float>* __restrict__ data = &buffer->GetData()(bl, 0, 0);
      double* __restrict__ uvw = &buffer->GetUvw()(bl, 0);
      std::complex<double>* __restrict__ phasors = &phasors_(bl, 0);
      double u = uvw[0] * mat1[0] + uvw[1] * mat1[3] + uvw[2] * mat1[6];
      double v = uvw[0] * mat1[1] + uvw[1] * mat1[4] + uvw[2] * mat1[7];
      double w = uvw[0] * mat1[2] + uvw[1] * mat1[5] + uvw[2] * mat1[8];
      double phase = xyz_[0] * uvw[0] + xyz_[1] * uvw[1] + xyz_[2] * uvw[2];
      for (int j = 0; j < nchan; ++j) {
        // Shift the phase of the data of this baseline.
        // Converting the phase term to wavelengths (and applying 2*pi)
        //      u_wvl = u_m / wvl = u_m * freq / c
        // has been done once in the beginning (in updateInfo).
        double phasewvl = phase * frequency_over_c_[j];
        std::complex<double> phasor(cos(phasewvl), sin(phasewvl));
        *phasors++ = phasor;
        for (int k = 0; k < ncorr; ++k) {
          *data = std::complex<double>(*data) * phasor;
          data++;
        }
      }
      uvw[0] = u;
      uvw[1] = v;
      uvw[2] = w;
      uvw += 3;
    }
  });
  timer_.stop();
  StepProcessingEnd();
  getNextStep()->process(std::move(buffer));
  return true;
}

void PhaseShift::finish() {
  // Let the next steps finish.
  getNextStep()->finish();
}

void PhaseShift::updateConversionMatrix(const base::Direction& old_direction,
                                        const base::Direction& new_direction) {
  Matrix<double> old_uvw(3, 3);
  Matrix<double> new_uvw(3, 3);
  fillEulerMatrix(old_uvw, old_direction);
  fillEulerMatrix(new_uvw, new_direction);

  euler_matrix_ = product(transpose(new_uvw), old_uvw);
  Matrix<double> w_old(old_uvw(IPosition(2, 0, 2), IPosition(2, 2, 2)));
  Matrix<double> w_new(new_uvw(IPosition(2, 0, 2), IPosition(2, 2, 2)));
  Matrix<double> tt =
      product(transpose(Matrix<double>(w_old - w_new)), old_uvw);
  xyz_[0] = tt(0, 0);
  xyz_[1] = tt(0, 1);
  xyz_[2] = tt(0, 2);
}

void PhaseShift::updateConversionWhenMoving(double time) {
  meas_frame_.resetEpoch(MEpoch(MVEpoch(time / 86400.0), MEpoch::UTC));

  const MDirection frame_j2000 = frame_to_j2000_();
  const casacore::Quantum<casacore::Vector<double>> angles =
      frame_j2000.getAngle();
  const casacore::Quantum<casacore::Vector<double>> input_angles =
      input_to_j2000_().getAngle();

  const base::Direction new_direction(angles.getBaseValue()[0],
                                      angles.getBaseValue()[1]);
  const base::Direction old_direction(input_angles.getBaseValue()[0],
                                      input_angles.getBaseValue()[1]);
  updateConversionMatrix(old_direction, new_direction);
}

MDirection PhaseShift::handleCenter() {
  // A case-insensitive name can be given for a moving source (e.g. SUN)
  // or a known source (e.g. CygA).
  if (center_.size() == 1) {
    if (frame_ != MDirection::J2000) {
      throw std::runtime_error(
          "The phasecenter direction specifies a named source. This cannot be "
          "combined with a frame that is not J2000.");
    }
    const MDirection direction = MDirection::makeMDirection(center_[0]);
    if (direction.getRef().getType() != MDirection::J2000) {
      throw std::runtime_error(
          "The phasecenter direction specifies a moving source. Use the "
          "'frame' keyword to set the frame to this source.");
    }
    return direction;
  }
  // The phase center must be given in J2000 as two values (ra,dec).
  // In the future time dependent frames can be done as in UVWFlagger.
  if (center_.size() != 2)
    throw std::runtime_error(
        "2 values must be given in PhaseShift phasecenter");
  /// ASSERTSTR (itsCenter.size() < 4,
  ///"Up to 3 values can be given in PhaseShift phasecenter");
  casacore::MDirection phaseCenter;
  if (center_.size() == 1) {
    std::string str = boost::to_upper_copy(center_[0]);
    MDirection::Types tp;
    if (!MDirection::getType(tp, str))
      throw std::runtime_error(str +
                               " is an invalid source type"
                               " in PhaseShift phasecenter");
    return MDirection(tp);
  }
  casacore::Quantity q0, q1;
  if (!casacore::MVAngle::read(q0, center_[0]))
    throw std::runtime_error(center_[0] +
                             " is an invalid RA or longitude"
                             " in PhaseShift phasecenter");
  if (!casacore::MVAngle::read(q1, center_[1]))
    throw std::runtime_error(center_[1] +
                             " is an invalid DEC or latitude"
                             " in PhaseShift phasecenter");
  MDirection::Types type = MDirection::J2000;
  if (center_.size() > 2) {
    std::string str = boost::to_upper_copy(center_[2]);
    MDirection::Types tp;
    if (!MDirection::getType(tp, str))
      throw std::runtime_error(str +
                               " is an invalid direction type"
                               " in PhaseShift phasecenter");
  }
  return MDirection(q0, q1, type);
}

void PhaseShift::fillEulerMatrix(Matrix<double>& mat,
                                 const base::Direction& direction) {
  const double sinra = std::sin(direction.ra);
  const double cosra = std::cos(direction.ra);
  const double sindec = std::sin(direction.dec);
  const double cosdec = std::cos(direction.dec);
  mat(0, 0) = cosra;
  mat(1, 0) = -sinra;
  mat(2, 0) = 0;
  mat(0, 1) = -sinra * sindec;
  mat(1, 1) = -cosra * sindec;
  mat(2, 1) = cosdec;
  mat(0, 2) = sinra * cosdec;
  mat(1, 2) = cosra * cosdec;
  mat(2, 2) = sindec;
}

}  // namespace steps
}  // namespace dp3
