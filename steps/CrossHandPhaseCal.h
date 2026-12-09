// Copyright (C) 2026 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef DP3_STEPS_CROSSHANDPHASECAL_H_
#define DP3_STEPS_CROSSHANDPHASECAL_H_

#include <complex>
#include <array>
#include <memory>
#include <string>
#include <vector>

#include <casacore/tables/Tables/ArrayColumn.h>
#include <casacore/tables/Tables/Table.h>

#include "common/ParameterSet.h"
#include "common/Timer.h"
#include "steps/Step.h"

namespace dp3 {
namespace steps {

/// Solve one cross-hand phase per time and frequency cell.
class CrossHandPhaseCal final : public Step {
 public:
  CrossHandPhaseCal(const common::ParameterSet& parset,
                    const std::string& prefix);
  ~CrossHandPhaseCal() override = default;

  common::Fields getRequiredFields() const override {
    return kDataField | kFlagsField | kWeightsField;
  }
  common::Fields getProvidedFields() const override { return {}; }

  bool process(std::unique_ptr<base::DPBuffer> buffer) override;
  void finish() override;
  void updateInfo(const base::DPInfo& info) override;
  void show(std::ostream& os) const override;
  void showTimings(std::ostream& os, double duration) const override;
  std::string_view getStepName() const override { return "CrossHandPhaseCal"; }

 private:
  void WriteSolutions();

  std::string name_;
  std::string h5parm_name_;
  std::string numpy_filename_;
  std::string mode_;
  std::string model_column_name_;
  int solint_;
  size_t channels_per_solution_;

  bool is_linear_ = false;
  bool has_model_ = false;
  size_t slot_count_ = 0;
  size_t n_time_blocks_ = 0;
  size_t n_freq_blocks_ = 0;
  size_t n_antennas_ = 0;
  size_t n_correlations_ = 0;
  size_t xy_index_ = 1;
  size_t yx_index_ = 2;
  size_t xx_index_ = 0;
  size_t yy_index_ = 3;
  size_t start_channel_ = 0;
  std::vector<bool> cross_correlations_;
  std::vector<size_t> frequency_blocks_;
  std::vector<std::complex<double>> sums_;
  std::vector<double> weights_;
  std::vector<double> model_crosshand_power_;
  std::vector<double> model_polarized_power_;
  std::vector<double> time_sums_;
  std::vector<size_t> time_counts_;
  double previous_slot_time_ = 0.0;
  double final_time_block_boundary_ = 0.0;
  std::vector<double> frequencies_;
  std::vector<std::string> antenna_names_;
  std::vector<std::array<double, 3>> antenna_positions_;

  std::unique_ptr<casacore::Table> ms_table_;
  std::unique_ptr<casacore::ArrayColumn<casacore::Complex>> model_column_;
  common::NSTimer timer_;
};

}  // namespace steps
}  // namespace dp3

#endif  // DP3_STEPS_CROSSHANDPHASECAL_H_
