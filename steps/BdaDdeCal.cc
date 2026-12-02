// Copyright (C) 2022 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#include "BdaDdeCal.h"

#include <algorithm>
#include <atomic>
#include <sstream>
#include <stdexcept>

#include <aocommon/logger.h>

#include "BdaGroupPredict.h"
#include "MsColumnReader.h"
#include "Predict.h"
#include "PredictionGpuResources.h"
#if defined(HAVE_GPU_SUPPORT)
#include "common/FastPredictBatcher.h"
#endif

#include "base/DP3.h"
#include "base/Version.h"

#include "common/StreamUtil.h"

#include "ddecal/gain_solvers/SolveData.h"
#include "ddecal/SolverFactory.h"

#include "sky_model/SkyModelFunctions.h"

using dp3::base::BdaBuffer;
using dp3::base::DPInfo;
using dp3::ddecal::BdaSolverBuffer;
using dp3::ddecal::SolveData;
using dp3::steps::BdaGroupPredict;
using dp3::common::operator<<;

namespace dp3::steps {
namespace {

void InitializeModelStepChain(Step& step, const std::string& direction,
                              const common::ParameterSet& parset,
                              const std::string& prefix) {
  std::string step_names_key = prefix + "modelnextsteps." + direction;
  if (!parset.isDefined(step_names_key)) {
    step_names_key = prefix + "modelnextsteps";  // Fall back setting.
  }

  if (parset.isDefined(step_names_key)) {
    Step::ShPtr first_step = base::MakeStepsFromParset(
        parset, "", step_names_key, "", false, steps::Step::MsType::kBda);

    if (first_step) {
      step.setNextStep(std::move(first_step));
    }
  }
}

}  // namespace

BdaDdeCal::BdaDdeCal(const common::ParameterSet& parset,
                     const std::string& prefix)
    : settings_(parset, prefix),
      solution_writer_(),
      initial_solutions_(parset, prefix),
      steps_(),
      result_steps_(),
      patches_per_direction_(),
      input_buffers_(),
      solver_buffer_(),
      solver_(),
      solution_interval_duration_(0.0),
      chan_block_start_freqs_(),
      antennas1_(),
      antennas2_(),
      solutions_(),
      iterations_(),
      approx_iterations_(),
      constraint_solutions_(),
      timer_(),
      predict_timer_(),
      solve_timer_(),
      write_timer_() {
  uvw_flagger_step_ =
      std::make_unique<UVWFlagger>(parset, prefix, Step::MsType::kBda);
  uvw_flagger_result_step_ = std::make_shared<BDAResultStep>();
  uvw_flagger_step_->setNextStep(uvw_flagger_result_step_);

  InitializeColumnReaders(parset, prefix);
  InitializePredictSteps(parset, prefix);
}

void BdaDdeCal::InitializeModelReuse() {
  const std::vector<std::pair<std::string, std::string>> reused_directions =
      settings_.GetReusedDirections(getInfoIn().GetDirections());

  for (const auto& [name, name_without_prefix] : reused_directions) {
    // Keep using the original name with prefix in BdaBuffers.
    direction_names_.emplace_back(name);

    // For the patches, use the name without prefix
    patches_per_direction_.emplace_back(1, name_without_prefix);
  }
}

void BdaDdeCal::InitializeColumnReaders(const common::ParameterSet& parset,
                                        const std::string& prefix) {
  for (const std::string& col : settings_.model_data_columns) {
    patches_per_direction_.emplace_back(1, col);
    direction_names_.emplace_back(prefix + col);
    steps_.push_back(
        std::make_shared<MsColumnReader>(parset, prefix, MsType::kBda, col));
    InitializeModelStepChain(*steps_.back(), col, parset, prefix);

    result_steps_.push_back(std::make_shared<BDAResultStep>());
    steps_.back()->setNextStep(result_steps_.back());
  }
}

void BdaDdeCal::InitializePredictSteps(const common::ParameterSet& parset,
                                       const std::string& prefix) {
  std::vector<std::vector<std::string>> directions =
      sky_model::MakeDirectionList(settings_.directions, settings_.source_db);

  const bool bda_group_predict = parset.getBool(prefix + "grouppredict", false);

#if !defined(HAVE_GPU_SUPPORT)
  if (parset.getBool(prefix + "usegpuprediction", false)) {
    aocommon::Logger::Warn
        << "Setting '" << prefix
        << "usegpuprediction' is ignored because DP3 was built without GPU "
           "support (BUILD_WITH_CUDA=OFF).\n";
  }
#endif

#ifdef USE_FAST_PREDICT
  if (!directions.empty() && !bda_group_predict &&
      parset.getBool(prefix + "usefastpredict", true) &&
      parset.getBool(prefix + "usegpuprediction", false)) {
#if defined(HAVE_GPU_SUPPORT)
    const auto resources = GetPredictionGpuResources();
    device_ = resources.first;
    context_ = resources.second;
    multi_predict_ =
        std::make_shared<common::FastPredictBatcher>(device_, context_);

#if defined(ENABLE_TRACY_PROFILING)
    tracy_cuda_ctx_ = TracyCUDAContext();
    TracyCUDAContextName(tracy_cuda_ctx_, "CUDA", 4);
    TracyCUDAStartProfiling(tracy_cuda_ctx_);
#endif
#endif
  }
#endif

  for (const std::vector<std::string>& direction : directions) {
    if (bda_group_predict) {
      steps_.push_back(
          std::make_shared<BdaGroupPredict>(parset, prefix, direction));
    } else {
      auto predict = std::make_shared<Predict>(parset, prefix, direction,
                                               Step::MsType::kBda);
#if defined(USE_FAST_PREDICT) && defined(HAVE_GPU_SUPPORT)
      predict->SetFastPredictBatcher(multi_predict_);
#endif
      steps_.push_back(predict);
    }
    result_steps_.push_back(std::make_shared<BDAResultStep>());
    steps_.back()->setNextStep(result_steps_.back());

    direction_names_.push_back(prefix + direction.front());
  }

  // TODO: make some parameters configurable.
  const size_t n_threads =
      schaapcommon::ThreadPool::GetInstance().NThreads() * 2;

  if (steps_.size() >= n_threads) {
    n_outer_threads = n_threads;
    n_inner_threads = 1;
  } else {
    n_outer_threads = std::max<size_t>(1, steps_.size() / 2);
    n_inner_threads = std::max<size_t>(
        1, std::ceil(static_cast<double>(n_threads) / n_outer_threads));
  }

  use_serial_predict_loop = false;

  aocommon::Logger::Debug << "BdaDdeCal: Using " << n_outer_threads
                          << " outer threads and " << n_inner_threads
                          << " inner threads for " << steps_.size()
                          << " predict steps.\n";

  for (const std::shared_ptr<ModelDataStep>& step : steps_) {
    if (auto* predict = dynamic_cast<Predict*>(step.get());
        predict && predict->UsesFastPredict()) {
      predict->SetNumThreads(n_inner_threads);

      if (!use_serial_predict_loop) {
        use_serial_predict_loop = true;
      }
    }
  }

  patches_per_direction_.insert(patches_per_direction_.end(),
                                std::make_move_iterator(directions.begin()),
                                std::make_move_iterator(directions.end()));
}

common::Fields BdaDdeCal::getRequiredFields() const {
  common::Fields fields = uvw_flagger_step_->getRequiredFields();
  for (std::shared_ptr<ModelDataStep> direction_first_step : steps_) {
    fields |= base::GetChainRequiredFields(direction_first_step);
  }
  if (settings_.subtract) fields |= kDataField;
  if (!settings_.only_predict)
    fields |= kDataField | kWeightsField | kFlagsField;
  return fields;
}

void BdaDdeCal::updateInfo(const DPInfo& _info) {
  Step::updateInfo(_info);

  // Update info for substeps.
  uvw_flagger_step_->updateInfo(_info);
  for (std::shared_ptr<ModelDataStep>& step : steps_) step->setInfo(_info);

  // Add reused model data directions.
  InitializeModelReuse();

  // After InitializeModelReuse, direction_names_ is complete.
  if (direction_names_.empty()) {
    throw std::runtime_error(
        "Invalid DDECal configuration: no directions specified");
  }
  SetSourceDirections();

  if (!settings_.only_predict) {
    solver_ = ddecal::CreateSolver(settings_, _info.antennaNames());
    solution_writer_ =
        std::make_unique<ddecal::SolutionWriter>(settings_.h5parm_name);
  }

  settings_.PrepareSubSolutionsPerDirection(direction_names_.size());

  // The aggregation folds samples over a solution interval, which assumes the
  // fixed-size buffers of the regular DDECal path. BdaDdeCal builds its
  // BdaSolverBuffer differently, so reject it explicitly rather than silently
  // ignoring the setting.
  if (settings_.aggregate) {
    throw std::runtime_error(
        "Aggregation is not supported by the BDA DDECal variant. "
        "Disable aggregation or use regular data.");
  }

  // Convert antenna positions from Casacore to STL, if necessary.
  std::vector<std::array<double, 3>> antenna_pos;
  if (!settings_.only_predict || solution_writer_) {
    antenna_pos.resize(getInfoOut().antennaPos().size());
    for (size_t i = 0; i < getInfoOut().antennaPos().size(); ++i) {
      casacore::Quantum<casacore::Vector<double>> pos =
          getInfoOut().antennaPos()[i].get("m");
      antenna_pos[i][0] = pos.getValue()[0];
      antenna_pos[i][1] = pos.getValue()[1];
      antenna_pos[i][2] = pos.getValue()[2];
    }
  }

  if (!settings_.only_predict) {
    if (settings_.solution_interval > 0) {
      solution_interval_duration_ =
          _info.timeInterval() * settings_.solution_interval;
    } else {
      solution_interval_duration_ = _info.timeInterval() * getInfoOut().ntime();
    }

    const double max_bda_interval =
        *std::max_element(getInfoOut().ntimeAvgs().begin(),
                          getInfoOut().ntimeAvgs().end()) *
        getInfoOut().timeInterval();
    if (solution_interval_duration_ < max_bda_interval) {
      throw std::invalid_argument(
          "Using BDA rows that are longer than the solution interval is not "
          "supported. Use less BDA time averaging or a larger solution "
          "interval.");
    }

    // TODO This is currently commented out, because it does not work properly
    // when using a channel selection. To fix this, the pre-BDA nr of channels
    // should be stored in getInfoOut(), not the pre-channel-selection value
    // origNChan().
    /*
    double max_chan_avg = 1.0;
    for (size_t i = 0; i < getInfoOut().nbaselines(); i++) {
      const double chan_avg =
          static_cast<double>(getInfoOut().origNChan()) /
    getInfoOut().chanWidths(i).size(); if (chan_avg > max_chan_avg) {
        max_chan_avg = chan_avg;
      }
    }

    const size_t channels_per_chan_block =
        (settings_.n_channels == 0)
        ? getInfoOut().origNChan()
        : settings_.n_channels;
    if (max_chan_avg > channels_per_chan_block) {
      throw std::invalid_argument(
          "BDA frequency averaging scheme gives a maximum amount of channel "
          "averaged of " +
          std::to_string(max_chan_avg) +
          ", which is higher than the number of channels in each channel block "
          "set for BdaDdeCal of " +
          std::to_string(channels_per_chan_block) +
          ". Please adjust the BDA settings to have a lower frequency "
          "averaging factor.");
    }
    */

    solver_buffer_ = std::make_unique<ddecal::BdaSolverBuffer>(
        _info.startTime(), solution_interval_duration_, _info.nbaselines());

    DetermineChannelBlocks();

    // Create lists with used antenna indices, similarly to
    // DPInfo::RemoveUnusedAntennas.
    antennas1_.resize(getInfoOut().getAnt1().size());
    antennas2_.resize(getInfoOut().getAnt2().size());
    for (size_t i = 0; i < antennas1_.size(); ++i) {
      antennas1_[i] = getInfoOut().antennaMap()[getInfoOut().getAnt1()[i]];
      antennas2_[i] = getInfoOut().antennaMap()[getInfoOut().getAnt2()[i]];
    }

    std::vector<std::string> used_antenna_names;
    std::vector<std::array<double, 3>> used_antenna_positions;
    used_antenna_names.reserve(getInfoOut().antennaUsed().size());
    used_antenna_positions.reserve(getInfoOut().antennaUsed().size());
    for (const int& ant : getInfoOut().antennaUsed()) {
      used_antenna_names.push_back(getInfoOut().antennaNames()[ant]);
      used_antenna_positions.push_back(antenna_pos[ant]);
    }

    const std::vector<double> channel_block_frequencies =
        GetChannelBlockFrequencies();
    for (ddecal::SolverBase* solver : solver_->ConstraintSolvers()) {
      InitializeSolverConstraints(*solver, settings_, used_antenna_positions,
                                  used_antenna_names, source_directions_,
                                  channel_block_frequencies);
    }

    solver_->Initialize(getInfoOut().antennaUsed().size(),
                        settings_.sub_solutions_per_direction,
                        chan_block_start_freqs_.size() - 1);

    initial_solutions_.Initialize(patches_per_direction_.size(),
                                  solver_->NSolutionPolarizations());

    // SolveCurrentInterval will add solution intervals to the solutions.
    const size_t n_solutions = settings_.GetNSolutions();
    solutions_.reserve(n_solutions);
    constraint_solutions_.reserve(n_solutions);
    iterations_.reserve(n_solutions);
    approx_iterations_.reserve(n_solutions);
  }

  if (solution_writer_) {
    solution_writer_->AddAntennas(getInfoOut().antennaNames(), antenna_pos);
  }
}

void BdaDdeCal::DetermineChannelBlocks() {
  // Combine channels into channel blocks. Since many baselines are not
  // averaged, use the same strategy as the regular DdeCal.
  size_t n_channel_blocks = 1;
  if (settings_.n_channels > 0) {
    n_channel_blocks =
        std::max(getInfoOut().nchan() / settings_.n_channels, size_t(1));
  }

  // Although getInfoOut().chanWidths(baseline) differs between baselines,
  // min_freq and max_freq should be equal for all baselines.
  const double min_freq = getInfoOut().chanFreqs(0).front() -
                          (getInfoOut().chanWidths(0).front() / 2);
  const double max_freq = getInfoOut().chanFreqs(0).back() +
                          (getInfoOut().chanWidths(0).back() / 2);
  const double chan_width = (max_freq - min_freq) / getInfoOut().nchan();

  chan_block_start_freqs_.clear();
  chan_block_start_freqs_.reserve(n_channel_blocks + 1);
  chan_block_start_freqs_.push_back(min_freq);
  size_t start_index = 0;
  double start_freq = min_freq;

  for (size_t ch_block = 0; ch_block < n_channel_blocks; ++ch_block) {
    const size_t next_index =
        (ch_block + 1) * getInfoOut().nchan() / n_channel_blocks;
    const size_t block_size = next_index - start_index;
    const double next_freq = start_freq + block_size * chan_width;
    chan_block_start_freqs_.push_back(next_freq);
    start_index = next_index;
    start_freq = next_freq;
  }
}

void BdaDdeCal::SetSourceDirections() {
  assert(source_directions_.empty());
  source_directions_.reserve(direction_names_.size());
  std::map<std::string, dp3::base::Direction>& directions =
      GetWritableInfoOut().GetDirections();

  // Process sub-steps by calling their GetFirstDirection() method.
  for (std::size_t i = 0; i < steps_.size(); ++i) {
    const base::Direction direction = steps_[i]->GetFirstDirection();
    if (settings_.keep_model_data) {
      // Save the directions for next steps.
      directions[direction_names_[i]] = direction;
    }
    source_directions_.push_back(direction);
  }

  // Process reused model data directions, for which there's no sub-step.
  for (std::size_t i = steps_.size(); i < direction_names_.size(); ++i) {
    // Look up the direction in directions. Use the phase center as fall back.
    base::Direction direction = getInfoOut().phaseCenterDirection();
    const auto search_result = directions.find(direction_names_[i]);
    if (search_result != directions.end()) {
      direction = search_result->second;
      if (!settings_.keep_model_data) {
        // Remove the consumed directions from the output directions list.
        directions.erase(search_result);
      }
    }
    source_directions_.push_back(direction);
  }
}

std::vector<double> BdaDdeCal::GetChannelBlockFrequencies() const {
  std::vector<double> frequencies;
  if (chan_block_start_freqs_.empty()) {
    assert(false);
  } else {
    frequencies.reserve(chan_block_start_freqs_.size() - 1);
    for (size_t i = 0; i < chan_block_start_freqs_.size() - 1; ++i) {
      frequencies.push_back(
          (chan_block_start_freqs_[i] + chan_block_start_freqs_[i + 1]) * 0.5);
    }
  }
  return frequencies;
}

bool BdaDdeCal::process(std::unique_ptr<base::BdaBuffer> buffer) {
  StepProcessingStart();
  timer_.start();

  for (size_t i = steps_.size(); i < direction_names_.size(); ++i) {
    // Reused model data must exist.
    if (!buffer->HasData(direction_names_[i])) {
      throw std::runtime_error("BdaDdeCal '" + settings_.name +
                               "' did not receive model data named '" +
                               direction_names_[i] + "'.");
    }
  }

  if (!uvw_flagger_step_->isDegenerate()) {
    uvw_flagger_step_->process(std::move(buffer));
    std::vector<std::unique_ptr<base::BdaBuffer>> uvw_flagged_buffer =
        uvw_flagger_result_step_->Extract();
    assert(1 == uvw_flagged_buffer.size());
    buffer = std::move(uvw_flagged_buffer.front());
  }

  predict_timer_.start();

  aocommon::Logger::Debug
      << "Acquiring one timestep of model data for DDECal.\n";

#if defined(USE_FAST_PREDICT) && defined(HAVE_GPU_SUPPORT)
  common::FastPredictBatcher::Scope prediction_batch(multi_predict_.get());
#endif
  if (use_serial_predict_loop) {
    schaapcommon::RecursiveFor recursive_for;
    std::atomic<size_t> next_direction{0};
    const size_t n_workers = std::min(n_outer_threads, steps_.size());
    recursive_for.Run(0, n_workers, [&](size_t) {
      while (true) {
        const size_t direction =
            next_direction.fetch_add(1, std::memory_order_relaxed);
        if (direction >= steps_.size()) break;

        steps_[direction]->process(
            std::make_unique<BdaBuffer>(*buffer, common::Fields()));
      }
    });
  } else {
    for (std::shared_ptr<ModelDataStep>& step : steps_) {
      // Feed metadata-only copies of the BDA buffer to the steps.
      // The steps will create and fill the data field in the copy.
      step->process(std::make_unique<BdaBuffer>(*buffer, common::Fields()));
    }
  }

#if defined(USE_FAST_PREDICT) && defined(HAVE_GPU_SUPPORT)
  prediction_batch.Flush();
#endif

  predict_timer_.stop();

  // Always store the input buffer, since BdaDdeCal should forward the
  // unmodified weights and flags to its next step.

  // When only_predict is false and all predict sub-steps have completed a model
  // buffer, solver_buffer_ will receive the input buffer and all model buffers.
  input_buffers_.push_back(std::move(buffer));

  ExtractResults();

  timer_.stop();
  StepProcessingEnd();
  ProcessCompleteDirections();

  return true;
}

void BdaDdeCal::ExtractResults() {
  // The BdaBuffers from the sub-steps should have the same shape, however, a
  // step may delay outputting steps, e.g., due to internal buffering.
  for (size_t direction = 0; direction < result_steps_.size(); direction++) {
    std::vector<std::unique_ptr<BdaBuffer>> results =
        result_steps_[direction]->Extract();
    const std::string& direction_name = direction_names_[direction];
    if (!results.empty()) {
      // Find the queue index of the first free slot for this direction.
      size_t queue_index = 0;
      while (input_buffers_.size() > queue_index &&
             input_buffers_[queue_index]->HasData(direction_name)) {
        ++queue_index;
      }

      for (std::unique_ptr<BdaBuffer>& result : results) {
        assert(queue_index < input_buffers_.size());
        assert(input_buffers_[queue_index]->IsMetadataEqual(*result));
        input_buffers_[queue_index]->MoveData(*result, "", direction_name);
        ++queue_index;
      }
    }
  }
}

bool BdaDdeCal::HasAllDirections(const BdaBuffer& buffer) const {
  for (const std::string& name : direction_names_) {
    if (!buffer.HasData(name)) {
      return false;
    }
  }
  return true;
}

void BdaDdeCal::SumModels(BdaBuffer& buffer) const {
  // Move the data for the first direction to the main data buffer.
  buffer.MoveData(buffer, direction_names_.front(), "");

  // Add the data for the other directions to the main data buffer.
  std::complex<float> restrict* main_data = buffer.GetData();
  const size_t data_size = buffer.GetNumberOfElements();
  for (std::size_t d = 1; d < direction_names_.size(); ++d) {
    const std::complex<float> restrict* direction_data =
        buffer.GetData(direction_names_[d]);

    for (std::size_t j = 0; j < data_size; ++j) {
      main_data[j] += direction_data[j];
    }

    buffer.RemoveData(direction_names_[d]);
  }
}

void BdaDdeCal::ProcessCompleteDirections() {
  if (settings_.only_predict) {
    while (!input_buffers_.empty() &&
           HasAllDirections(*input_buffers_.front())) {
      std::unique_ptr<BdaBuffer> buffer = std::move(input_buffers_.front());
      input_buffers_.pop_front();
      if (!settings_.keep_model_data) SumModels(*buffer);
      getNextStep()->process(std::move(buffer));
    }
  } else {
    const bool keep_unweighted_model_data =
        settings_.keep_model_data || settings_.subtract;
    while (!input_buffers_.empty() &&
           HasAllDirections(*input_buffers_.front())) {
      // Send the input buffer to solver_buffer_.
      solver_buffer_->AppendAndWeight(std::move(input_buffers_.front()),
                                      direction_names_,
                                      keep_unweighted_model_data);
      input_buffers_.pop_front();
    }

    while (solver_buffer_->IntervalIsComplete()) {
      SolveCurrentInterval();
      solver_buffer_->AdvanceInterval();
    }

    ProcessDone();
  }
}

void BdaDdeCal::SolveCurrentInterval() {
  timer_.start();
  solve_timer_.start();
  const size_t n_channel_blocks = chan_block_start_freqs_.size() - 1;
  const size_t n_antennas = getInfoOut().antennaUsed().size();

  const bool linear_mode =
      settings_.solver_algorithm == ddecal::SolverAlgorithm::kLowRank;
  using UniPtr = std::unique_ptr<dp3::ddecal::UniSolveData>;
  using DuoPtr = std::unique_ptr<dp3::ddecal::DuoSolveData>;
  using FullPtr = std::unique_ptr<dp3::ddecal::FullSolveData>;
  std::variant<UniPtr, DuoPtr, FullPtr> solve_data;
  switch (settings_.solver_data_use) {
    case ddecal::SolverDataUse::kSingle:
      solve_data = std::make_unique<dp3::ddecal::UniSolveData>(
          *solver_buffer_, n_channel_blocks, n_antennas,
          settings_.sub_solutions_per_direction, antennas1_, antennas2_,
          linear_mode);
      break;
    case ddecal::SolverDataUse::kDual:
      solve_data = std::make_unique<dp3::ddecal::DuoSolveData>(
          *solver_buffer_, n_channel_blocks, n_antennas,
          settings_.sub_solutions_per_direction, antennas1_, antennas2_,
          linear_mode);
      break;
    case ddecal::SolverDataUse::kFull:
      solve_data = std::make_unique<dp3::ddecal::FullSolveData>(
          *solver_buffer_, n_channel_blocks, n_antennas,
          settings_.sub_solutions_per_direction, antennas1_, antennas2_,
          linear_mode);
      break;
  }

  const int current_interval = solutions_.size();
  assert(current_interval == solver_buffer_->GetCurrentInterval());
  const double current_center_time =
      getInfoOut().startTime() +
      (current_interval + 0.5) * solution_interval_duration_;

  solutions_.emplace_back(n_channel_blocks);
  const size_t block_solution_size = settings_.GetNSolutions() * n_antennas *
                                     solver_->NSolutionPolarizations();
  for (std::vector<std::complex<double>>& block_solution : solutions_.back()) {
    block_solution.assign(block_solution_size, 1.0);
  }

  // The variables below hold the count of the number of time intervals present
  // in current solution interval per each antenna: this is needed for a correct
  // normalization, as different antennas may have different averaging schemes.
  std::vector<double> antenna1_interval_count(n_antennas, 0);
  std::vector<double> antenna2_interval_count(n_antennas, 0);

  // Get antenna weights
  std::vector<double> weights_per_antenna(n_channel_blocks * n_antennas, 0.0);
  for (const BdaSolverBuffer::IntervalRow& row :
       solver_buffer_->GetIntervalRows()) {
    const size_t antenna1 = antennas1_[row.baseline_nr];
    const size_t antenna2 = antennas2_[row.baseline_nr];
    ++antenna1_interval_count[antenna1];
    ++antenna2_interval_count[antenna2];

    if (antenna1 != antenna2) {
      for (size_t ch = 0; ch < row.n_channels; ++ch) {
        const size_t index = ch * row.n_correlations;
        const bool* const flag_ptr = row.flags + index;
        const float* const weights_ptr = row.weights + index;

        const double normalization_factor =
            1.0 / (row.n_correlations * row.n_channels * n_antennas);

        // Add the weights for current antenna and channel block
        const size_t channel_block_index =
            GetChanBlockIndex(ch, row.n_channels, n_channel_blocks);

        for (size_t corr = 0; corr < row.n_correlations; ++corr) {
          if (!(flag_ptr[corr])) {
            weights_per_antenna[antenna1 * n_channel_blocks +
                                channel_block_index] +=
                weights_ptr[corr] * normalization_factor;
            weights_per_antenna[antenna2 * n_channel_blocks +
                                channel_block_index] +=
                weights_ptr[corr] * normalization_factor;
          }
        }
      }
    }
  }

  // Normalize the weights to the number of intervals contained in current
  // solution interval, per antenna
  for (size_t k = 0; k < antenna1_interval_count.size(); ++k) {
    for (size_t i = 0; i < n_channel_blocks; ++i) {
      weights_per_antenna[k * n_channel_blocks + i] /=
          (antenna1_interval_count[k] + antenna2_interval_count[k]);
    }
  }

  std::vector<ddecal::SolverBase*> solvers = solver_->ConstraintSolvers();
  for (ddecal::SolverBase* solver : solvers) {
    for (const std::unique_ptr<ddecal::Constraint>& constraint :
         solver->GetConstraints()) {
      constraint->SetWeights(weights_per_antenna);
    }
  }

  InitializeCurrentSolutions(current_center_time);

  ddecal::SolverBase::SolveResult result;
  switch (settings_.solver_data_use) {
    case ddecal::SolverDataUse::kSingle:
      if (settings_.model_weighted_constraints) {
        solver_->SetDdConstraintWeights(
            std::get<UniPtr>(solve_data)->GetSolutionWeights());
      }
      result = solver_->Solve(*std::get<UniPtr>(solve_data), solutions_.back(),
                              current_center_time);
      break;
    case ddecal::SolverDataUse::kDual:
      if (settings_.model_weighted_constraints) {
        solver_->SetDdConstraintWeights(
            std::get<DuoPtr>(solve_data)->GetSolutionWeights());
      }
      result = solver_->Solve(*std::get<DuoPtr>(solve_data), solutions_.back(),
                              current_center_time);
      break;
    case ddecal::SolverDataUse::kFull:
      if (settings_.model_weighted_constraints) {
        solver_->SetDdConstraintWeights(
            std::get<FullPtr>(solve_data)->GetSolutionWeights());
      }
      result = solver_->Solve(*std::get<FullPtr>(solve_data), solutions_.back(),
                              current_center_time);
      break;
  }

  assert(iterations_.size() == solutions_.size() - 1);
  assert(approx_iterations_.size() == solutions_.size() - 1);
  iterations_.push_back(result.iterations);
  approx_iterations_.push_back(result.constraint_iterations);

  if (settings_.subtract || settings_.keep_model_data) {
    solver_buffer_->ApplySolutions(solutions_.back(), chan_block_start_freqs_,
                                   solver_->NSolutionPolarizations(),
                                   antennas1_, antennas2_,
                                   getInfoOut().BdaChanFreqs());
  }

  // Check for nonconvergence and flag if desired. Unconverged solutions are
  // identified by the number of iterations being one more than the max
  // allowed number.
  if (settings_.flag_unconverged &&
      result.iterations > solver_->GetMaxIterations()) {
    if (settings_.flag_diverged_only) {
      // Set negative weights (indicating unconverged solutions that diverged)
      // to zero. All other unconverged solutions remain unflagged.
      for (auto& constraint_results : result.results) {
        for (auto& constraint_result : constraint_results) {
          for (double& weight : constraint_result.weights) {
            weight = std::max(weight, 0.0);
          }
        }
      }
    } else {
      // Set all weights to zero
      for (auto& constraint_results : result.results) {
        for (auto& constraint_result : constraint_results) {
          std::fill(constraint_result.weights.begin(),
                    constraint_result.weights.end(), 0.0);
        }
      }
    }
  } else {
    // Set negative weights (indicating unconverged solutions that diverged)
    // to one. All other unconverged solutions are unflagged already.
    for (auto& constraint_results : result.results) {
      for (auto& constraint_result : constraint_results) {
        for (double& weight : constraint_result.weights) {
          if (weight < 0.0) weight = 1.0;
        }
      }
    }
  }

  // Store constraint solutions if any constaint has a non-empty result.
  if (std::any_of(
          result.results.begin(), result.results.end(),
          [](const std::vector<ddecal::ConstraintResult>& constraint_results) {
            return !constraint_results.empty();
          })) {
    constraint_solutions_.push_back(std::move(result.results));
  } else {  // Add an empty constraint solution for the solution interval.
    constraint_solutions_.emplace_back();
  }
  assert(solutions_.size() == constraint_solutions_.size());

  solve_timer_.stop();
  timer_.stop();
}

void BdaDdeCal::InitializeCurrentSolutions(double interval_center_time) {
  std::vector<std::vector<std::complex<double>>>& current_solution =
      solutions_.back();

  bool propagate = solutions_.size() > 1 && settings_.propagate_solutions;
  if (propagate && settings_.propagate_converged_only &&
      iterations_[solutions_.size() - 2] > solver_->GetMaxIterations()) {
    propagate = false;
  }

  if (propagate) {
    // Copy the data from the previous solution, without reallocating
    // data structures.
    const std::vector<std::vector<std::complex<double>>>& prev_solution =
        *(solutions_.end() - 2);
    assert(current_solution.size() == prev_solution.size());

    for (size_t block = 0; block < current_solution.size(); ++block) {
      auto& current_block = current_solution[block];
      const auto& prev_block = prev_solution[block];
      assert(current_block.size() == prev_block.size());
      std::copy(prev_block.begin(), prev_block.end(), current_block.begin());
    }
  } else if (!initial_solutions_.Empty()) {
    initial_solutions_.Read(
        settings_, current_solution, getInfoOut().GetUsedAntennaNames(),
        GetChannelBlockFrequencies(), source_directions_, interval_center_time);
  } else if (solver_->NSolutionPolarizations() == 4) {
    // Initialize full jones solutions with unity matrix.
    for (auto& current_block : current_solution) {
      for (size_t i = 0; i < current_block.size(); i += 4) {
        current_block[i + 0] = 1.0;
        current_block[i + 1] = 0.0;
        current_block[i + 2] = 0.0;
        current_block[i + 3] = 1.0;
      }
    }
  } else {
    // Initial scalar and diagonal solutions with 1.0.
    for (auto& block_solution : current_solution) {
      std::fill(block_solution.begin(), block_solution.end(), 1.0);
    }
  }
}

void BdaDdeCal::finish() {
  timer_.start();
  predict_timer_.start();
  for (std::shared_ptr<ModelDataStep>& step : steps_) {
    step->finish();
  }
  predict_timer_.stop();
  timer_.stop();

  ExtractResults();
  ProcessCompleteDirections();
  assert(input_buffers_.empty());

  if (!settings_.only_predict) {
    while (solver_buffer_->BufferCount() > 0) {
      SolveCurrentInterval();
      solver_buffer_->AdvanceInterval();
    }
    ProcessDone();
    if (solution_writer_) WriteSolutions();
  }

  getNextStep()->finish();
}

void BdaDdeCal::ProcessDone() {
  for (std::unique_ptr<BdaBuffer>& done_buffer : solver_buffer_->GetDone()) {
    if (settings_.subtract) {
      // Subtract model data for all directions from the main data.
      // SolveCurrentInterval() already applied the solutions to the model data.
      std::complex<float> restrict* main_data = done_buffer->GetData();
      const std::size_t data_size = done_buffer->GetNumberOfElements();

      for (const std::string& direction_name : direction_names_) {
        const std::complex<float> restrict* model_data =
            done_buffer->GetData(direction_name);

        for (std::size_t i = 0; i < data_size; ++i) {
          main_data[i] -= model_data[i];
        }
      }
    }
    if (!settings_.keep_model_data) {
      for (const std::string& direction_name : direction_names_) {
        done_buffer->RemoveData(direction_name);
      }
    }
    getNextStep()->process(std::move(done_buffer));
  }
}

void BdaDdeCal::WriteSolutions() {
  timer_.start();
  write_timer_.start();
  // Create antenna info for H5Parm, used antennas only.
  std::vector<std::string> used_antenna_names;
  used_antenna_names.reserve(getInfoOut().antennaUsed().size());
  for (size_t used_antenna : getInfoOut().antennaUsed()) {
    used_antenna_names.emplace_back(getInfoOut().antennaNames()[used_antenna]);
  }

  const std::string history = "CREATE by " + DP3Version::AsString() + "\n" +
                              "step " + settings_.name + " in parset: \n" +
                              settings_.parset_string;

  solution_writer_->Write(
      solutions_, constraint_solutions_, getInfoOut().startTime(),
      getInfoOut().lastTime(), getInfoOut().timeInterval(),
      settings_.solution_interval, settings_.sub_solutions_per_direction,
      settings_.mode, used_antenna_names, source_directions_,
      patches_per_direction_, getInfoOut().chanFreqs(),
      GetChannelBlockFrequencies(), history);

  write_timer_.stop();
  timer_.stop();
}

void BdaDdeCal::show(std::ostream& stream) const {
  stream << "BdaDdeCal " << settings_.name << '\n'
         << "  mode (constraints):  " << ToString(settings_.mode) << '\n'
         << "  directions:          " << patches_per_direction_ << '\n';
  initial_solutions_.Show(stream);
  if (solver_) {
    const size_t nchan = settings_.n_channels == 0
                             ? size_t(getInfoOut().nchan())
                             : settings_.n_channels;
    stream << "  solver algorithm:    "
           << ddecal::ToString(settings_.solver_algorithm) << '\n'
           << "  H5Parm:              " << settings_.h5parm_name << '\n'
           << "  subtract model:      " << std::boolalpha << settings_.subtract
           << '\n'
           << "  solution interval:   " << solution_interval_duration_ << " s\n"
           << "  #solutions/direction:" << settings_.sub_solutions_per_direction
           << '\n'
           << "  #channels/block:     " << nchan << '\n'
           << "  #channel blocks:     " << chan_block_start_freqs_.size() - 1
           << '\n'
           << "  tolerance:           " << solver_->GetAccuracy() << '\n'
           << "  max iter:            " << solver_->GetMaxIterations() << '\n'
           << "  flag unconverged:    " << std::boolalpha
           << settings_.flag_unconverged << '\n'
           << "     diverged only:    " << std::boolalpha
           << settings_.flag_diverged_only << '\n'
           << "  propagate solutions: " << std::boolalpha
           << settings_.propagate_solutions << '\n'
           << "       converged only: " << std::boolalpha
           << settings_.propagate_converged_only << '\n'
           << "  detect stalling:     " << std::boolalpha
           << solver_->GetDetectStalling() << '\n'
           << "  step size:           " << solver_->GetStepSize() << '\n';
    ShowConstraintSettings(stream, settings_);
  }

  for (size_t dir = 0; dir < steps_.size(); ++dir) {
    stream << "Model steps for direction " << patches_per_direction_[dir]
           << '\n';
    for (std::shared_ptr<Step> step = steps_[dir]; step;
         step = step->getNextStep()) {
      step->show(stream);
    }
    stream << '\n';
  }

  uvw_flagger_step_->show(stream);
}

void BdaDdeCal::showTimings(std::ostream& os, double duration) const {
  os << "  ";
  base::FlagCounter::showPerc1(os, timer_.getElapsed(), duration);
  os << " BdaDdeCal \n";

  const double total_time = timer_.getElapsed();
  os << "          ";
  base::FlagCounter::showPerc1(os, predict_timer_.getElapsed(), total_time);
  os << " of it spent in predict\n";

  if (!settings_.only_predict) {
    os << "          ";
    base::FlagCounter::showPerc1(os, solve_timer_.getElapsed(), total_time);
    os << " of it spent in estimating gains and computing residuals\n";

    solver_->GetTimings(os, solve_timer_.getElapsed());

    os << "          ";
    base::FlagCounter::showPerc1(os, write_timer_.getElapsed(), total_time);
    os << " of it spent in writing gain solutions to disk\n";
  }

  os << "Iterations taken: [";
  for (size_t i = 0; i < iterations_.size(); ++i) {
    if (i > 0) os << ",";
    os << iterations_[i];
    if (approx_iterations_[i] != 0) os << '|' << approx_iterations_[i];
  }
  os << "]" << '\n';
}

size_t BdaDdeCal::GetChanBlockIndex(const size_t channel,
                                    const size_t n_channels,
                                    size_t n_channel_blocks) const {
  // Check that the channel averaging schema is compatible with the channel
  // block division. One channel should be mapped to one single channel block.
  if (n_channels < n_channel_blocks) {
    std::stringstream msg;
    msg << "Number of BDA channels (" << n_channels
        << ") smaller than number of channel blocks (" << n_channel_blocks
        << ")";
    throw std::runtime_error(msg.str());
  }

  return std::floor(static_cast<double>(channel) / n_channels *
                    n_channel_blocks);
}

}  // namespace dp3::steps
