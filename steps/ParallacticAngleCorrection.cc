// Copyright (C) 2026 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#include "ParallacticAngleCorrection.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <functional>
#include <numbers>
#include <ostream>
#include <stdexcept>
#include <unordered_map>
#include <utility>

#include <aocommon/logger.h>
#include <aocommon/matrix2x2.h>
#include <boost/algorithm/string/case_conv.hpp>
#include <casacore/casa/Quanta/MVDirection.h>
#include <casacore/measures/Measures/MCDirection.h>
#include <casacore/measures/Measures/MEpoch.h>
#include <casacore/measures/Measures/Stokes.h>
#include <casacore/tables/Tables/ArrayColumn.h>
#include <casacore/tables/Tables/ScalarColumn.h>
#include <casacore/tables/Tables/Table.h>
#include <casacore/tables/Tables/TableRecord.h>

#include "base/FlagCounter.h"
#include "common/ParameterSet.h"
#include "MultiMsReader.h"

using casacore::MDirection;
using casacore::Stokes;

namespace dp3::steps {
namespace {

bool IsCorrection(const std::string& mode) {
  if (mode == "correct") return true;
  if (mode == "corrupt") return false;
  throw std::invalid_argument(
      "ParallacticAngleCorrection: mode must be correct or corrupt");
}

MDirection::Types ParseFrame(const std::string& frame) {
  if (frame == "apparent") return MDirection::APP;
  if (frame == "j2000") return MDirection::J2000;
  throw std::invalid_argument(
      "ParallacticAngleCorrection: frame must be apparent or J2000");
}

std::vector<int> ReadCorrelations(const casacore::Table& ms, int band) {
  const casacore::Table descriptions =
      ms.keywordSet().asTable("DATA_DESCRIPTION");
  const casacore::ScalarColumn<int> polarization_ids(descriptions,
                                                     "POLARIZATION_ID");
  const casacore::Table polarization = ms.keywordSet().asTable("POLARIZATION");
  const casacore::ArrayColumn<int> types(polarization, "CORR_TYPE");
  return types(polarization_ids(band)).tovector();
}

bool SameReceptorAngle(double a, double b) {
  return std::abs(a - b) <= 1e-12;  // Radians.
}

std::vector<double> ReadReceptorAngles(
    const casacore::Table& ms, int band,
    const casacore::ScalarColumn<casacore::String>& names) {
  const casacore::Table descriptions =
      ms.keywordSet().asTable("DATA_DESCRIPTION");
  const casacore::ScalarColumn<int> spectral_windows(descriptions,
                                                     "SPECTRAL_WINDOW_ID");
  const int selected_window = spectral_windows(band);
  const casacore::Table feed = ms.keywordSet().asTable("FEED");
  const casacore::ScalarColumn<int> antenna_ids(feed, "ANTENNA_ID");
  const casacore::ScalarColumn<int> feed_windows(feed, "SPECTRAL_WINDOW_ID");
  const casacore::ArrayColumn<double> angles(feed, "RECEPTOR_ANGLE");
  const size_t n_antennas = names.nrow();
  std::vector<double> result(n_antennas, 0.0);
  std::vector<bool> found(n_antennas, false);
  for (casacore::rownr_t row = 0; row < feed.nrow(); ++row) {
    const int window = feed_windows(row);
    if (window != -1 && window != selected_window) continue;
    const int antenna = antenna_ids(row);
    if (antenna < 0 || static_cast<size_t>(antenna) >= n_antennas) continue;
    const casacore::Array<double> receptor_angles = angles(row);
    const double angle =
        receptor_angles.empty() ? 0.0 : *receptor_angles.cbegin();
    if (!std::isfinite(angle)) {
      throw std::runtime_error(
          "ParallacticAngleCorrection: nonfinite receptor angle for antenna " +
          names(antenna) + " in " + ms.tableName());
    }
    if (found[antenna]) {
      if (!SameReceptorAngle(result[antenna], angle)) {
        throw std::runtime_error(
            "ParallacticAngleCorrection: conflicting receptor angles in FEED "
            "for antenna " +
            names(antenna) + " in " + ms.tableName());
      }
    } else {
      result[antenna] = angle;
      found[antenna] = true;
    }
  }
  return result;
}

}  // namespace

ParallacticAngleCorrection::ParallacticAngleCorrection(
    const common::ParameterSet& parset, const std::string& prefix)
    : name_(prefix),
      feed_type_(
          boost::to_lower_copy(parset.getString(prefix + "feedtype", ""))),
      correct_(IsCorrection(
          boost::to_lower_copy(parset.getString(prefix + "mode", "correct")))),
      swap_feeds_(parset.getBool(prefix + "swapfeeds", false)),
      use_receptor_angle_(parset.getBool(prefix + "receptorangle", true) &&
                          !swap_feeds_),
      reference_frame_(ParseFrame(boost::to_lower_copy(
          parset.getString(prefix + "frame", "apparent")))) {
  if (!feed_type_.empty() && feed_type_ != "linear" &&
      feed_type_ != "circular") {
    throw std::invalid_argument(
        "ParallacticAngleCorrection: feedtype must be linear or circular");
  }
}

common::Fields ParallacticAngleCorrection::getProvidedFields() const {
  common::Fields fields = kDataField;
  if (feed_type_ != "circular") fields |= kFlagsField;
  if (swap_feeds_) fields |= kWeightsField;
  return fields;
}

void ParallacticAngleCorrection::updateInfo(const base::DPInfo& info) {
  Step::updateInfo(info);
  if (info.msName().empty()) {
    throw std::runtime_error(
        "ParallacticAngleCorrection: an input Measurement Set is required");
  }
  if (boost::to_upper_copy(info.GetTelescopeName()) == "LOFAR") {
    throw std::runtime_error(
        "ParallacticAngleCorrection: use applybeam for LOFAR aperture arrays");
  }
  if (info.antennaPos().empty()) {
    throw std::runtime_error(
        "ParallacticAngleCorrection: antenna positions are required");
  }
  // MultiMsReader's combined DPInfo retains only one Measurement Set name.
  const Step* input_step = this;
  while (input_step->getPrevStep()) input_step = input_step->getPrevStep();
  std::vector<std::reference_wrapper<const base::DPInfo>> bands{info};
  if (const auto* reader = dynamic_cast<const MultiMsReader*>(input_step)) {
    bands = reader->GetBandInfo();
  }
  const base::DPInfo& first_band = bands.front();
  const casacore::Table ms(first_band.msName(), casacore::Table::Old);
  const std::vector<int> input_correlations =
      feed_type_.empty() || bands.size() > 1
          ? ReadCorrelations(ms, first_band.spectralWindow())
          : std::vector<int>{};
  const std::vector<int> linear{Stokes::XX, Stokes::XY, Stokes::YX, Stokes::YY};
  const std::vector<int> circular =
      info.ncorr() == 2
          ? std::vector<int>{Stokes::RR, Stokes::LL}
          : std::vector<int>{Stokes::RR, Stokes::RL, Stokes::LR, Stokes::LL};
  std::vector<int> correlations;
  if (feed_type_.empty()) {
    correlations = input_correlations;
  } else {
    // An override describes the order of the correlations in the DP3 stream.
    correlations = feed_type_ == "linear" ? linear : circular;
  }
  if (correlations.size() != info.ncorr()) {
    throw std::runtime_error(
        "ParallacticAngleCorrection: feed type does not match the number of "
        "input correlations");
  }
  if (std::is_permutation(correlations.begin(), correlations.end(),
                          linear.begin(), linear.end())) {
    circular_ = false;
  } else if (std::is_permutation(correlations.begin(), correlations.end(),
                                 circular.begin(), circular.end())) {
    circular_ = true;
  } else {
    throw std::runtime_error(
        "ParallacticAngleCorrection: expected XX,XY,YX,YY, RR,RL,LR,LL, or "
        "RR,LL");
  }
  if (circular_ && swap_feeds_) {
    throw std::runtime_error(
        "ParallacticAngleCorrection: swapfeeds requires linear feeds");
  }
  const std::vector<int>& canonical = circular_ ? circular : linear;
  for (size_t i = 0; i < canonical.size(); ++i) {
    correlation_indices_[i] =
        std::find(correlations.begin(), correlations.end(), canonical[i]) -
        correlations.begin();
  }

  antennas_ = ReadAntennas(ms, first_band.spectralWindow(), info);
  for (size_t i = 1; i < bands.size(); ++i) {
    const base::DPInfo& band = bands[i];
    const casacore::Table other_ms(band.msName(), casacore::Table::Old);
    if (ReadCorrelations(other_ms, band.spectralWindow()) !=
        input_correlations) {
      throw std::runtime_error(
          "ParallacticAngleCorrection: correlation order differs between " +
          first_band.msName() + " and " + band.msName());
    }
    if (band.antennaNames() != first_band.antennaNames()) {
      throw std::runtime_error(
          "ParallacticAngleCorrection: antenna order differs between " +
          first_band.msName() + " and " + band.msName());
    }
    const auto other_antennas =
        ReadAntennas(other_ms, band.spectralWindow(), info);
    for (size_t antenna = 0; antenna < antennas_.size(); ++antenna) {
      const auto& a = antennas_[antenna];
      const auto& b = other_antennas[antenna];
      if (a.alt_az != b.alt_az ||
          !SameReceptorAngle(a.receptor_angle, b.receptor_angle)) {
        throw std::runtime_error(
            "ParallacticAngleCorrection: feed settings differ for antenna " +
            info.antennaNames()[antenna] + " between " + first_band.msName() +
            " and " + band.msName());
      }
    }
  }

  frame_.set(casacore::MEpoch(), info.antennaPos().front());
  const MDirection::Ref target(reference_frame_, frame_);
  field_converter_.set(info.phaseCenter(), target);
  zenith_converter_.set(
      MDirection(casacore::MVDirection(0.0, std::numbers::pi / 2.0),
                 MDirection::Ref(MDirection::AZEL, frame_)),
      target);
}

std::vector<ParallacticAngleCorrection::Antenna>
ParallacticAngleCorrection::ReadAntennas(const casacore::Table& ms, int band,
                                         const base::DPInfo& info) const {
  const casacore::Table antenna_table = ms.keywordSet().asTable("ANTENNA");
  const casacore::ScalarColumn<casacore::String> names(antenna_table, "NAME");
  const casacore::ScalarColumn<casacore::String> mounts(antenna_table, "MOUNT");
  std::unordered_map<std::string, casacore::rownr_t> antenna_rows;
  for (casacore::rownr_t row = 0; row < antenna_table.nrow(); ++row) {
    antenna_rows.emplace(names(row), row);
  }
  const std::vector<double> receptor_angles =
      use_receptor_angle_ ? ReadReceptorAngles(ms, band, names)
                          : std::vector<double>(antenna_table.nrow(), 0.0);
  std::vector<Antenna> antennas(info.nantenna());
  for (size_t i = 0; i < antennas.size(); ++i) {
    const std::string& name = info.antennaNames()[i];
    const auto row = antenna_rows.find(name);
    if (row == antenna_rows.end()) {
      aocommon::Logger::Warn << "ParallacticAngleCorrection: antenna " << name
                             << " is missing from ANTENNA. Assuming ALT-AZ and "
                                "a zero receptor angle.\n";
      continue;
    }
    const std::string mount = boost::to_upper_copy(mounts(row->second));
    if (mount == "EQUATORIAL") {
      antennas[i].alt_az = false;
    } else if (!mount.empty() && mount != "ALT-AZ" && mount != "ALTAZ" &&
               mount != "ALT_AZ") {
      throw std::runtime_error(
          "ParallacticAngleCorrection: unsupported mount " + mount +
          " for antenna " + name);
    }
    antennas[i].receptor_angle = receptor_angles[row->second];
  }
  return antennas;
}

std::vector<double> ParallacticAngleCorrection::FeedAngles(double time) {
  frame_.resetEpoch(casacore::Quantity(time, "s"));
  std::vector<double> angles(antennas_.size());
  for (size_t i = 0; i < antennas_.size(); ++i) {
    double angle = antennas_[i].receptor_angle;
    if (antennas_[i].alt_az) {
      frame_.resetPosition(getInfoIn().antennaPos()[i]);
      const MDirection field = field_converter_();
      const MDirection zenith = zenith_converter_();
      angle += field.getValue().positionAngle(zenith.getValue());
    }
    angles[i] = correct_ ? -angle : angle;
  }
  return angles;
}

void ParallacticAngleCorrection::RotateCircular(
    base::DPBuffer& buffer, const std::vector<double>& angles) const {
  std::vector<std::complex<float>> gains;
  gains.reserve(angles.size());
  for (double angle : angles) gains.emplace_back(std::polar(1.0, -angle));

  auto& data = buffer.GetData();
  const auto& ant1 = getInfoIn().getAnt1();
  const auto& ant2 = getInfoIn().getAnt2();
  const bool full = data.shape(2) == 4;
  const auto& index = correlation_indices_;
  for (size_t baseline = 0; baseline < ant1.size(); ++baseline) {
    const auto p = gains[ant1[baseline]];
    const auto q = gains[ant2[baseline]];
    const auto parallel = p * std::conj(q);
    const auto cross = p * q;
    for (size_t channel = 0; channel < data.shape(1); ++channel) {
      auto* vis = &data(baseline, channel, 0);
      vis[index[0]] *= parallel;
      if (full) {
        vis[index[1]] *= cross;
        vis[index[2]] *= std::conj(cross);
        vis[index[3]] *= std::conj(parallel);
      } else {
        vis[index[1]] *= std::conj(parallel);
      }
    }
  }
}

void ParallacticAngleCorrection::RotateLinear(
    base::DPBuffer& buffer, const std::vector<double>& angles) const {
  const aocommon::MC2x2F swap(0.0f, 1.0f, 1.0f, 0.0f);
  std::vector<aocommon::MC2x2F> gains;
  gains.reserve(angles.size());
  for (double angle : angles) {
    const float cos = std::cos(angle);
    const float sin = std::sin(angle);
    const aocommon::MC2x2F rotation(cos, sin, -sin, cos);
    if (swap_feeds_) {
      // Remove the swap before derotation, or apply it after rotation.
      gains.push_back(correct_ ? rotation * swap : swap * rotation);
    } else {
      gains.push_back(rotation);
    }
  }

  auto& data = buffer.GetData();
  auto& flags = buffer.GetFlags();
  const auto& ant1 = getInfoIn().getAnt1();
  const auto& ant2 = getInfoIn().getAnt2();
  const auto& index = correlation_indices_;
  for (size_t baseline = 0; baseline < ant1.size(); ++baseline) {
    const aocommon::MC2x2F& left = gains[ant1[baseline]];
    const aocommon::MC2x2F right = gains[ant2[baseline]].HermTranspose();
    for (size_t channel = 0; channel < data.shape(1); ++channel) {
      auto* vis = &data(baseline, channel, 0);
      auto* flag = &flags(baseline, channel, 0);
      if (swap_feeds_) {
        auto* weights = &buffer.GetWeights()(baseline, channel, 0);
        std::swap(weights[index[0]], weights[index[3]]);
        std::swap(weights[index[1]], weights[index[2]]);
      }
      if (std::any_of(flag, flag + 4, [](bool value) { return value; })) {
        std::fill_n(flag, 4, true);
        std::fill_n(vis, 4, std::complex<float>{});
      } else {
        const aocommon::MC2x2F matrix(vis[index[0]], vis[index[1]],
                                      vis[index[2]], vis[index[3]]);
        const aocommon::MC2x2F rotated = left * matrix * right;
        for (size_t i = 0; i < index.size(); ++i)
          vis[index[i]] = rotated.Get(i);
      }
    }
  }
}

bool ParallacticAngleCorrection::process(
    std::unique_ptr<base::DPBuffer> buffer) {
  StepProcessingStart();
  {
    const common::NSTimer::StartStop timer(timer_);
    const std::vector<double> angles = FeedAngles(buffer->GetTime());
    if (circular_) {
      RotateCircular(*buffer, angles);
    } else {
      RotateLinear(*buffer, angles);
    }
  }
  StepProcessingEnd();
  return getNextStep()->process(std::move(buffer));
}

void ParallacticAngleCorrection::finish() { getNextStep()->finish(); }

void ParallacticAngleCorrection::show(std::ostream& os) const {
  os << "ParallacticAngleCorrection " << name_ << '\n'
     << "  mode:          " << (correct_ ? "correct" : "corrupt") << '\n'
     << "  feedtype:      " << (circular_ ? "circular" : "linear") << '\n'
     << "  frame:         "
     << (reference_frame_ == MDirection::APP ? "apparent" : "J2000") << '\n'
     << "  receptorangle: " << (use_receptor_angle_ ? "true" : "false") << '\n'
     << "  swapfeeds:     " << (swap_feeds_ ? "true" : "false") << '\n';
}

void ParallacticAngleCorrection::showTimings(std::ostream& os,
                                             double duration) const {
  os << "  ";
  base::FlagCounter::showPerc1(os, timer_.getElapsed(), duration);
  os << " ParallacticAngleCorrection " << name_ << '\n';
}

}  // namespace dp3::steps
