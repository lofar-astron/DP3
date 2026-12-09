// ApplyCal.cc: DP3 step class that applies gain solutions to visibilities.
// Copyright (C) 2023 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later
//
// @author Tammo Jan Dijkema

#include "ApplyCal.h"

#include <stddef.h>
#include <string>
#include <sstream>
#include <utility>
#include <vector>
#include <algorithm>

#include <xtensor/views/xview.hpp>

#include "common/ParameterSet.h"
#include "common/ParameterValue.h"
#include "common/Timer.h"

using dp3::base::BdaBuffer;
using dp3::base::DPBuffer;
using dp3::base::DPInfo;

namespace {

inline bool isfinite(casacore::DComplex val) {
  return casacore::isFinite(val.real()) && casacore::isFinite(val.imag());
}

inline void CheckBuffer(const DPBuffer& buffer, std::size_t baseline,
                        std::size_t channel) {
  assert(baseline < buffer.GetData().shape(0));
  assert(channel < buffer.GetData().shape(1));
  assert(4 == buffer.GetData().shape(2));

  assert(buffer.GetFlags().shape(0) == buffer.GetData().shape(0));
  assert(buffer.GetFlags().shape(1) == buffer.GetData().shape(1));
}

}  // namespace

namespace dp3::steps {

ApplyCal::ApplyCal(const common::ParameterSet& parset,
                   const std::string& prefix, bool substep,
                   std::string predictDirection, MsType input_type)
    : is_sub_step_(substep), ms_type_(input_type) {
  std::vector<std::string> subStepNames;
  common::ParameterValue namesPar(parset.getString(prefix + "steps", ""));

  if (namesPar.isVector()) {
    subStepNames = namesPar.getStringVector();
  } else {
    subStepNames.push_back(namesPar.getString());
  }

  std::vector<std::string>::const_iterator subStepNameIter;
  for (subStepNameIter = subStepNames.begin();
       subStepNameIter != subStepNames.end(); ++subStepNameIter) {
    std::string subStepName = (*subStepNameIter);
    std::string subStepPrefix;
    if (subStepName.empty()) {
      // No substeps given, use parameters of this step
      subStepPrefix = prefix;
    } else {
      // Substeps given, use named parameters like applycal.applySol.parmdb
      subStepPrefix = prefix + subStepName + ".";
    }
    apply_cals_.push_back(std::make_shared<OneApplyCal>(
        parset, subStepPrefix, prefix, substep, predictDirection, input_type));
  }

  Step::setNextStep(apply_cals_.front());
  for (unsigned int step = 0; step < apply_cals_.size() - 1; ++step) {
    apply_cals_[step]->setNextStep(apply_cals_[step + 1]);
  }
}

void ApplyCal::setNextStep(std::shared_ptr<Step> nextStep) {
  apply_cals_.back()->setNextStep(std::move(nextStep));
}

void ApplyCal::show(std::ostream& os) const {
  // If not a substep, show will be called by DPRun,
  // through the nextStep() mechanism
  if (is_sub_step_) {
    for (const std::shared_ptr<OneApplyCal>& apply_cal : apply_cals_) {
      apply_cal->show(os);
    }
  }
}

void ApplyCal::showTimings(std::ostream& os, double duration) const {
  if (is_sub_step_) {
    for (const std::shared_ptr<OneApplyCal>& apply_cal : apply_cals_) {
      apply_cal->showTimings(os, duration);
    }
  }
}

bool ApplyCal::process(std::unique_ptr<DPBuffer> buffer) {
  getNextStep()->process(std::move(buffer));
  return true;
}

bool ApplyCal::process(std::unique_ptr<BdaBuffer> buffer) {
  getNextStep()->process(std::move(buffer));
  return true;
}

void ApplyCal::finish() {
  // Let the next steps finish.
  getNextStep()->finish();
}

void ApplyCal::ApplyDiag(const aocommon::MC2x2FDiag& gain_a,
                         const aocommon::MC2x2FDiag& gain_b, DPBuffer& buffer,
                         unsigned int baseline, unsigned int channel,
                         bool update_weights, base::FlagCounter& flag_counter,
                         const std::string& direction) {
  CheckBuffer(buffer, baseline, channel);

  // If parameter is NaN or inf, do not apply anything and flag the data
  if (!(isfinite(gain_a.Get(0)) && isfinite(gain_b.Get(0)) &&
        isfinite(gain_a.Get(1)) && isfinite(gain_b.Get(1)))) {
    // Only update flagcounter for first correlation
    if (!buffer.GetFlags()(baseline, channel, 0)) {
      flag_counter.incrChannel(channel);
      flag_counter.incrBaseline(baseline);
    }
    xt::view(buffer.GetFlags(), baseline, channel, xt::all()).fill(true);
    return;
  }

  aocommon::MC2x2F visibilities(
      &buffer.GetData(direction)(baseline, channel, 0));
  visibilities = gain_a * visibilities * gain_b.HermTranspose();
  visibilities.AssignTo(&buffer.GetData(direction)(baseline, channel, 0));

  if (update_weights) {
    DPBuffer::WeightsType& weights = buffer.GetWeights();
    weights(baseline, channel, 0) /=
        std::norm(gain_a.Get(0)) * std::norm(gain_b.Get(0));
    weights(baseline, channel, 1) /=
        std::norm(gain_a.Get(0)) * std::norm(gain_b.Get(1));
    weights(baseline, channel, 2) /=
        std::norm(gain_a.Get(1)) * std::norm(gain_b.Get(0));
    weights(baseline, channel, 3) /=
        std::norm(gain_a.Get(1)) * std::norm(gain_b.Get(1));
  }
}

void ApplyCal::ApplyScalar(const std::complex<float>& gain_a,
                           const std::complex<float>& gain_b, DPBuffer& buffer,
                           unsigned int baseline, unsigned int channel,
                           bool update_weights,
                           base::FlagCounter& flag_counter) {
  CheckBuffer(buffer, baseline, channel);

  // If parameter is NaN or inf, do not apply anything and flag the data
  if (!(isfinite(gain_a) && isfinite(gain_b))) {
    // Only update flagcounter for first correlation
    if (!buffer.GetFlags()(baseline, channel, 0)) {
      flag_counter.incrChannel(channel);
      flag_counter.incrBaseline(baseline);
    }
    xt::view(buffer.GetFlags(), baseline, channel, xt::all()).fill(true);
    return;
  }

  aocommon::MC2x2F visibilities(&buffer.GetData()(baseline, channel, 0));
  visibilities = visibilities * (gain_a * std::conj(gain_b));
  visibilities.AssignTo(&buffer.GetData()(baseline, channel, 0));

  if (update_weights) {
    DPBuffer::WeightsType& weights = buffer.GetWeights();
    const float norm_gain_a_b = std::norm(gain_a) * std::norm(gain_b);
    weights(baseline, channel, 0) /= norm_gain_a_b;
    weights(baseline, channel, 1) /= norm_gain_a_b;
    weights(baseline, channel, 2) /= norm_gain_a_b;
    weights(baseline, channel, 3) /= norm_gain_a_b;
  }
}

// Inverts complex 2x2 input matrix
template <typename NumType>
void ApplyCal::invert(std::complex<NumType>* v) {
  // Compute inverse in the usual way.
  const std::complex<NumType> invDet(NumType(1.0) /
                                     (v[0] * v[3] - v[1] * v[2]));
  const std::complex<NumType> old_v0 = v[0];
  v[0] = v[3] * invDet;
  v[2] = v[2] * -invDet;
  v[1] = v[1] * -invDet;
  v[3] = old_v0 * invDet;
}
template void ApplyCal::invert(std::complex<double>* v);
template void ApplyCal::invert(std::complex<float>* v);

void ApplyCal::ApplyFull(const aocommon::MC2x2F& gain_a,
                         const aocommon::MC2x2F& gain_b, DPBuffer& buffer,
                         unsigned int baseline, unsigned int channel,
                         bool update_weights, base::FlagCounter& flag_counter,
                         const std::string& direction) {
  CheckBuffer(buffer, baseline, channel);

  // If parameter is NaN or inf, do not apply anything and flag the data
  bool anyinfnan = false;
  for (unsigned int corr = 0; corr < 4; ++corr) {
    if (!(isfinite(gain_a.Get(corr)) && isfinite(gain_b.Get(corr)))) {
      anyinfnan = true;
      break;
    }
  }
  if (anyinfnan) {
    // Only update flag counter for first correlation
    if (!buffer.GetFlags()(baseline, channel, 0)) {
      flag_counter.incrChannel(channel);
      flag_counter.incrBaseline(baseline);
    }
    xt::view(buffer.GetFlags(), baseline, channel, xt::all()).fill(true);
    return;
  }

  aocommon::MC2x2F visibilities(
      &buffer.GetData(direction)(baseline, channel, 0));
  visibilities = gain_a * visibilities.MultiplyHerm(gain_b);
  visibilities.AssignTo(&buffer.GetData(direction)(baseline, channel, 0));

  if (update_weights) {
    ApplyWeights(gain_a, gain_b, &buffer.GetWeights()(baseline, channel, 0));
  }
}

void ApplyCal::ApplyDiagBda(const aocommon::MC2x2FDiag& gain_a,
                            const aocommon::MC2x2FDiag& gain_b,
                            std::complex<float>* data, bool* flags,
                            float* weights, std::size_t baseline,
                            std::size_t channel, bool update_weights,
                            base::FlagCounter& flag_counter) {
  // If parameter is NaN or inf, do not apply anything and flag the data
  if (!(isfinite(gain_a.Get(0)) && isfinite(gain_b.Get(0)) &&
        isfinite(gain_a.Get(1)) && isfinite(gain_b.Get(1)))) {
    // Only update flagcounter for first correlation
    if (!flags[0]) {
      flag_counter.incrChannel(channel);
      flag_counter.incrBaseline(baseline);
    }
    std::fill(flags, flags + 4, true);
    return;
  }

  aocommon::MC2x2F visibilities(data);
  visibilities = gain_a * visibilities * gain_b.HermTranspose();
  visibilities.AssignTo(data);

  if (update_weights) {
    weights[0] /= std::norm(gain_a.Get(0)) * std::norm(gain_b.Get(0));
    weights[1] /= std::norm(gain_a.Get(0)) * std::norm(gain_b.Get(1));
    weights[2] /= std::norm(gain_a.Get(1)) * std::norm(gain_b.Get(0));
    weights[3] /= std::norm(gain_a.Get(1)) * std::norm(gain_b.Get(1));
  }
}

void ApplyCal::ApplyFullBda(const aocommon::MC2x2F& gain_a,
                            const aocommon::MC2x2F& gain_b,
                            std::complex<float>* data, bool* flags,
                            float* weights, std::size_t baseline,
                            std::size_t channel, bool update_weights,
                            base::FlagCounter& flag_counter) {
  // If parameter is NaN or inf, do not apply anything and flag the data
  bool anyinfnan = false;
  for (unsigned int corr = 0; corr < 4; ++corr) {
    if (!(isfinite(gain_a.Get(corr)) && isfinite(gain_b.Get(corr)))) {
      anyinfnan = true;
      break;
    }
  }
  if (anyinfnan) {
    if (!flags[0]) {
      flag_counter.incrChannel(channel);
      flag_counter.incrBaseline(baseline);
    }
    std::fill(flags, flags + 4, true);
    return;
  }

  aocommon::MC2x2F visibilities(data);
  visibilities = gain_a * visibilities.MultiplyHerm(gain_b);
  visibilities.AssignTo(data);

  if (update_weights) {
    ApplyWeights(gain_a, gain_b, weights);
  }
}

void ApplyCal::ApplyWeights(const aocommon::MC2x2F& gain_a,
                            const aocommon::MC2x2F& gain_b, float* weight) {
  float cov[4], normGainA[4], normGainB[4];
  for (unsigned int i = 0; i < 4; ++i) {
    cov[i] = 1. / weight[i];
    normGainA[i] = std::norm(gain_a.Get(i));
    normGainB[i] = std::norm(gain_b.Get(i));
  }

  weight[0] = cov[0] * (normGainA[0] * normGainB[0]) +
              cov[1] * (normGainA[0] * normGainB[1]) +
              cov[2] * (normGainA[1] * normGainB[0]) +
              cov[3] * (normGainA[1] * normGainB[1]);
  weight[0] = 1. / weight[0];

  weight[1] = cov[0] * (normGainA[0] * normGainB[2]) +
              cov[1] * (normGainA[0] * normGainB[3]) +
              cov[2] * (normGainA[1] * normGainB[2]) +
              cov[3] * (normGainA[1] * normGainB[3]);
  weight[1] = 1. / weight[1];

  weight[2] = cov[0] * (normGainA[2] * normGainB[0]) +
              cov[1] * (normGainA[2] * normGainB[1]) +
              cov[2] * (normGainA[3] * normGainB[0]) +
              cov[3] * (normGainA[3] * normGainB[1]);
  weight[2] = 1. / weight[2];

  weight[3] = cov[0] * (normGainA[2] * normGainB[2]) +
              cov[1] * (normGainA[2] * normGainB[3]) +
              cov[2] * (normGainA[3] * normGainB[2]) +
              cov[3] * (normGainA[3] * normGainB[3]);
  weight[3] = 1. / weight[3];
}

}  // namespace dp3::steps
