// Copyright (C) 2026 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef DP3_STEPS_PARALLACTICANGLECORRECTION_H_
#define DP3_STEPS_PARALLACTICANGLECORRECTION_H_

#include <array>
#include <cstddef>
#include <string>
#include <vector>

#include <casacore/measures/Measures/MDirection.h>
#include <casacore/measures/Measures/MeasConvert.h>
#include <casacore/measures/Measures/MeasFrame.h>

#include "Step.h"

#include "common/Timer.h"

namespace casacore {
class Table;
}

namespace dp3::common {
class ParameterSet;
}

namespace dp3::steps {

/// Apply or remove feed rotation at the phase center of the input data.
class ParallacticAngleCorrection final : public Step {
 public:
  ParallacticAngleCorrection(const common::ParameterSet& parset,
                             const std::string& prefix);

  common::Fields getRequiredFields() const override {
    return getProvidedFields();
  }
  common::Fields getProvidedFields() const override;
  std::string_view getStepName() const override {
    return "ParallacticAngleCorrection";
  }

  void updateInfo(const base::DPInfo& info) override;
  bool process(std::unique_ptr<base::DPBuffer> buffer) override;
  void finish() override;
  void show(std::ostream& os) const override;
  void showTimings(std::ostream& os, double duration) const override;

 private:
  struct Antenna {
    bool alt_az = true;
    double receptor_angle = 0.0;
  };

  std::vector<Antenna> ReadAntennas(const casacore::Table& ms, int band,
                                    const base::DPInfo& info) const;
  std::vector<double> FeedAngles(double time);
  void RotateCircular(base::DPBuffer& buffer,
                      const std::vector<double>& angles) const;
  void RotateLinear(base::DPBuffer& buffer,
                    const std::vector<double>& angles) const;

  std::string name_;
  std::string feed_type_;
  bool correct_;
  bool swap_feeds_;
  bool use_receptor_angle_;
  casacore::MDirection::Types reference_frame_;
  bool circular_ = false;
  std::array<std::size_t, 4> correlation_indices_{};
  std::vector<Antenna> antennas_;
  casacore::MeasFrame frame_;
  casacore::MDirection::Convert field_converter_;
  casacore::MDirection::Convert zenith_converter_;
  common::NSTimer timer_;
};

}  // namespace dp3::steps

#endif  // DP3_STEPS_PARALLACTICANGLECORRECTION_H_
