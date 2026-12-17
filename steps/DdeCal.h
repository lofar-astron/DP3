// Copyright (C) 2023 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef DP3_STEPS_DDECAL_H_
#define DP3_STEPS_DDECAL_H_

#include "DdeCalBase.h"

#include <fstream>
#include <string>
#include <vector>

#include <schaapcommon/h5parm/jonesparameters.h>
#include <schaapcommon/h5parm/soltab.h>
#include <schaapcommon/threading/recursivefor.h>

#include "common/ParameterSet.h"

#include "ddecal/InitialSolutions.h"
#include "ddecal/SolutionWriter.h"
#include "ddecal/gain_solvers/SolverBase.h"
#ifdef HAVE_CALIBRATION_AGGREGATION
#include "ddecal/gain_solvers/AggregateSolveData.h"
#endif

#include "MultiResultStep.h"
#include "ResultStep.h"
#include "UVWFlagger.h"

namespace dp3 {
namespace common {
class FastPredictBatcher;
}
}  // namespace dp3
namespace dp3::steps {

/** @brief This class is a Step class to calibrate (direction dependent) gains.
 */
class DdeCal : public DdeCalBase {
 public:
  /**
   * Construct the object.
   * Parameters are obtained from the parset using the given prefix.
   */
  DdeCal(const common::ParameterSet& parameterSet, const std::string& prefix);

  common::Fields getRequiredFields() const override {
    return kDataField | kFlagsField | kWeightsField | kUvwField;
  }
  bool process(std::unique_ptr<base::DPBuffer> buffer) override;
  /** Finish the processing of this step and subsequent steps. */
  void finish() override;
  void show(std::ostream&) const override;
  void showTimings(std::ostream&, double duration) const override;
  std::string_view getStepName() const override { return "DDECal"; }
  void updateInfo(const base::DPInfo&) override;

  std::vector<bool> CheckMinimumVisibilities(size_t bufferIndex);
  void FlagChannelBlock(size_t cbIndex, size_t bufferIndex);
  /** Call the actual solver (called once per solution interval) */
  void DoSolve();

 protected:
  void InitializeModelReuse() override;
  /** Determine mean frequencies of channel blocks */
  std::vector<double> GetChannelBlockFrequencies() const override;
  /** Initialize channel_block_start_. */
  void DetermineChannelBlocks(std::vector<size_t>& channel_blocks) const;

 private:
  void InitializeColumnReaders(const common::ParameterSet&,
                               const std::string& prefix);
  void InitializePredictSteps(const common::ParameterSet& parset,
                              const std::string& prefix);
  void InitializeIDG(const common::ParameterSet& parset,
                     const std::string& prefix);

  void SetModelNextSteps(Step&, const std::string& direction,
                         const common::ParameterSet& parset,
                         const std::string& prefix) const;

  void DoPrepare();

#ifdef HAVE_CALIBRATION_AGGREGATION
  void FoldInputBuffers();
  std::vector<base::DPBuffer> FinalizeAggregation(
      size_t interval, const std::vector<bool>& rejected_channels);
  void ShowAggregateTimings(std::ostream& os, double total_time) const;
#endif

  /**
   * Initializes solutions for a new solution interval.
   * Based on progation settings, either copies the previous solution or
   * writes default values to the new solution.
   * @param buffer_index Index within the current solution interval set.
   * @param time Mean time of the solution interval, at which the initial
   * solutions are read.
   */
  void InitializeSolutions(size_t buffer_index, double time);

  /**
   * Sums all model data buffers into the main data buffer.
   * Removes the model data buffers if 'keepmodel' is false.
   * This function implements the behavior for the "onlypredict" setting.
   */
  void SumModels(size_t buffer_index);

  /**
   * Applies a single solution to all directions.
   * If "subtract" is true, subtracts all corrected model data from the main
   * input data buffer.
   * (Helper function for CorrectAndSubtractModels.)
   */
  void ApplySolutionAndSubtract(
      base::DPBuffer& buffer, size_t baseline, size_t channel,
      const std::vector<std::complex<double>>& channel_block_solutions) const;

  /**
   * Applies the solutions to the model data for all directions.
   * If "keepmodel" is true, overwrites the model data with the corrected model
   * data. If "keepmodel" is false, removes the model data buffers.
   * If "subtract" is true, subtracts all corrected model data from the main
   * input data buffer.
   */
  void CorrectAndSubtractModels(size_t buffer_index);

  /**
   * Read the Jones matrix for a single time step and a single direction from
   * one or two solution tables.
   */
  xt::xtensor<std::complex<float>, 3> ReadJonesMatrixFromH5Parm(
      const base::Direction& direction, double timestamp,
      schaapcommon::h5parm::GainType gain_type,
      schaapcommon::h5parm::SolTab* first_soltab,
      schaapcommon::h5parm::SolTab* second_soltab);

  /**
   * The input data buffers for the current set of solution intervals.
   * Maximum dimensions: itsSolIntCount x itsRequestedSolInt
   */
  std::vector<std::vector<std::unique_ptr<base::DPBuffer>>> input_buffers_;
#ifdef HAVE_CALIBRATION_AGGREGATION
  size_t next_aggregate_result_ = 0;
  std::vector<std::unique_ptr<ddecal::SolveDataAggregator>> aggregators_;
  base::DPBuffer weighted_aggregate_buffer_;
#endif
  /**
   * Original flags of the input buffers for the current solution interval.
   * This member is only used if itsUVWFlagger is active.
   * Dimensions: ( solution_interval x step_within_interval x baseline x
   * channel x correlation )
   */
  xt::xtensor<bool, 5> original_flags_;

  /**
   * For each time, for each channel block, a vector of size nAntennas *
   * SolverBase::NSolutions() * nPolarizations, with nPolarizations changing
   * fastest.
   */
  std::vector<std::vector<std::vector<casacore::DComplex>>> solutions_;
  std::vector<size_t> n_iterations_;  // Number of iterations taken
  std::vector<size_t> n_approximating_iterations_;

  size_t n_solution_intervals_; /** Number of solution intervals to buffer */
  /** Index of the first solution in the current solution interval set. */
  size_t first_solution_index_;
  size_t n_channels_;
  /** For each channel block, the nr of unflagged vis and the total nr of vis.
   */
  std::vector<std::pair<size_t, size_t>> visibilities_in_interval_;
  /**
   * For each channel block, the index in the channels at which this channel
   * block starts.
   */
  std::vector<size_t> channel_block_start_;
  std::vector<double> channel_block_frequencies_;
  /** original direction names, used to verify bufin model data */
  std::vector<std::string> model_direction_names_;

  /** Number of threads to use for the outer and inner loop of FastPredict. */
  size_t n_outer_threads = 1;
  size_t n_inner_threads = 1;

  /** Use serial loop for predict steps. */
  bool use_serial_predict_loop = false;

  /** First antenna for each baseline. Contains used antennas only. */
  std::vector<int> antennas1_;
  /** Second antenna for each baseline. Contains used antennas only. */
  std::vector<int> antennas2_;
  std::vector<double> weights_per_antenna_;

  UVWFlagger uvw_flag_step_;
  /** Result step for data after UV-flagging */
  std::shared_ptr<ResultStep> data_result_step_;
  /**
   * For each direction, the required fields of the step chain.
   */
  std::vector<common::Fields> required_fields_;
  /**
   * For each directions, a multiresultstep with all times.
   * When reusing model data, the result step for that direction is empty/null.
   */
  std::vector<std::shared_ptr<MultiResultStep>> result_steps_;

  /**
   * Store solutions for later steps of processing in the first DPBuffer of
   * each solution interval.
   */
  bool store_solution_in_buffer_;

  common::NSTimer aggregation_accumulation_timer_;
  common::NSTimer aggregation_weighting_timer_;
  common::NSTimer aggregation_finalization_timer_;
  /**
   * Wall-clock breakdown of aggregation finalization, in seconds, summed
   * over the Finish() calls of all aggregators (see
   * SolveDataAggregator::FinishTimings).
   */
  double aggregation_identity_seconds_ = 0.0;
  double aggregation_square_root_seconds_ = 0.0;
  double aggregation_apply_seconds_ = 0.0;
  double aggregation_check_seconds_ = 0.0;
  double aggregation_copy_seconds_ = 0.0;
  /**
   * Shape of the reduced systems, for the timing printout. The aggregators
   * are cleared before the timings are shown, so this is captured when
   * Finish() runs.
   */
  size_t aggregation_n_batches_ = 0;
  size_t aggregation_linear_size_ = 0;
  std::mutex measures_mutex_;
  std::unique_ptr<std::ofstream> statistics_stream_;
  std::shared_ptr<common::FastPredictBatcher> multi_predict_;
};

}  // namespace dp3::steps

#endif
