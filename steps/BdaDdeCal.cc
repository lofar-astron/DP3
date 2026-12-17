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
    : DdeCalBase(parset, prefix), solution_interval_duration_(0.0) {
  uvw_flagger_step_ =
      std::make_unique<UVWFlagger>(parset, prefix, Step::MsType::kBda);
  uvw_flagger_result_step_ = std::make_shared<BDAResultStep>();
  uvw_flagger_step_->setNextStep(uvw_flagger_result_step_);

  InitializeColumnReaders(parset, prefix);
  InitializePredictSteps(parset, prefix);
}

void BdaDdeCal::InitializeColumnReaders(const common::ParameterSet& parset,
                                        const std::string& prefix) {
  std::vector<std::vector<std::string>>& patches_per_direction =
      GetPatchesPerDirection();
  std::vector<std::string>& direction_names = GetDirectionNames();
  std::vector<std::shared_ptr<ModelDataStep>>& steps = GetSteps();

  for (const std::string& col : GetSettings().model_data_columns) {
    patches_per_direction.emplace_back(1, col);
    direction_names.emplace_back(prefix + col);
    steps.push_back(
        std::make_shared<MsColumnReader>(parset, prefix, MsType::kBda, col));
    InitializeModelStepChain(*steps.back(), col, parset, prefix);

    result_steps_.push_back(std::make_shared<BDAResultStep>());
    steps.back()->setNextStep(result_steps_.back());
  }
}

void BdaDdeCal::InitializePredictSteps(const common::ParameterSet& parset,
                                       const std::string& prefix) {
  ddecal::Settings& settings = GetSettings();
  std::vector<std::shared_ptr<ModelDataStep>>& steps = GetSteps();
  std::vector<std::string>& direction_names = GetDirectionNames();
  std::vector<std::vector<std::string>>& patches_per_direction =
      GetPatchesPerDirection();
  std::vector<std::vector<std::string>> directions =
      sky_model::MakeDirectionList(settings.directions, settings.source_db);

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
      GetSteps().push_back(
          std::make_shared<BdaGroupPredict>(parset, prefix, direction));
    } else {
      auto predict = std::make_shared<Predict>(parset, prefix, direction,
                                               Step::MsType::kBda);
#if defined(USE_FAST_PREDICT) && defined(HAVE_GPU_SUPPORT)
      predict->SetFastPredictBatcher(multi_predict_);
#endif
      GetSteps().push_back(predict);
    }
    result_steps_.push_back(std::make_shared<BDAResultStep>());
    steps.back()->setNextStep(result_steps_.back());

    direction_names.push_back(prefix + direction.front());
  }

  // TODO: make some parameters configurable.
  const size_t n_threads =
      schaapcommon::ThreadPool::GetInstance().NThreads() * 2;

  if (steps.size() >= n_threads) {
    n_outer_threads = n_threads;
    n_inner_threads = 1;
  } else {
    n_outer_threads = std::max<size_t>(1, steps.size() / 2);
    n_inner_threads = std::max<size_t>(
        1, std::ceil(static_cast<double>(n_threads) / n_outer_threads));
  }

  use_serial_predict_loop = false;

  aocommon::Logger::Debug << "BdaDdeCal: Using " << n_outer_threads
                          << " outer threads and " << n_inner_threads
                          << " inner threads for " << steps.size()
                          << " predict steps.\n";

  for (const std::shared_ptr<ModelDataStep>& step : steps) {
    if (auto* predict = dynamic_cast<Predict*>(step.get());
        predict && predict->UsesFastPredict()) {
      predict->SetNumThreads(n_inner_threads);

      if (!use_serial_predict_loop) {
        use_serial_predict_loop = true;
      }
    }
  }

  patches_per_direction.insert(patches_per_direction.end(),
                               std::make_move_iterator(directions.begin()),
                               std::make_move_iterator(directions.end()));
}

common::Fields BdaDdeCal::getRequiredFields() const {
  common::Fields fields = uvw_flagger_step_->getRequiredFields();
  const std::vector<std::shared_ptr<ModelDataStep>>& steps = GetSteps();
  const ddecal::Settings& settings = GetSettings();

  for (const std::shared_ptr<ModelDataStep>& direction_first_step : steps) {
    fields |= base::GetChainRequiredFields(direction_first_step);
  }
  if (settings.subtract) fields |= kDataField;
  if (!settings.only_predict) {
    fields |= kDataField | kWeightsField | kFlagsField;
  }
  return fields;
}

void BdaDdeCal::updateInfo(const DPInfo& _info) {
  Step::updateInfo(_info);
  std::vector<std::shared_ptr<ModelDataStep>>& steps = GetSteps();

  // Update info for substeps.
  uvw_flagger_step_->updateInfo(_info);
  for (std::shared_ptr<ModelDataStep>& step : steps) step->setInfo(_info);

  // Add reused model data directions.
  InitializeModelReuse();

  // After InitializeModelReuse, GetDirectionNames() is complete.
  if (GetDirectionNames().empty()) {
    throw std::runtime_error(
        "Invalid DDECal configuration: no directions specified");
  }
  SetSourceDirections();

  if (!GetSettings().only_predict) {
    SetSolver(ddecal::CreateSolver(GetSettings(), _info.antennaNames()));
    SetSolutionWriter(
        std::make_unique<ddecal::SolutionWriter>(GetSettings().h5parm_name));
  }

  GetSettings().PrepareSubSolutionsPerDirection(GetDirectionNames().size());

  // The aggregation folds samples over a solution interval, which assumes the
  // fixed-size buffers of the regular DDECal path. BdaDdeCal builds its
  // BdaSolverBuffer differently, so reject it explicitly rather than silently
  // ignoring the setting.
  if (GetSettings().aggregate) {
    throw std::runtime_error(
        "Aggregation is not supported by the BDA DDECal variant. "
        "Disable aggregation or use regular data.");
  }

  // Convert antenna positions from Casacore to STL, if necessary.
  std::vector<std::array<double, 3>> antenna_pos;
  if (!GetSettings().only_predict || GetSolutionWriter()) {
    antenna_pos.resize(getInfoOut().antennaPos().size());
    for (size_t i = 0; i < getInfoOut().antennaPos().size(); ++i) {
      casacore::Quantum<casacore::Vector<double>> pos =
          getInfoOut().antennaPos()[i].get("m");
      antenna_pos[i][0] = pos.getValue()[0];
      antenna_pos[i][1] = pos.getValue()[1];
      antenna_pos[i][2] = pos.getValue()[2];
    }
  }

  if (!GetSettings().only_predict) {
    if (GetRequestedSolutionInterval() > 0) {
      solution_interval_duration_ =
          _info.timeInterval() * GetRequestedSolutionInterval();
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
        (GetSettings().n_channels == 0)
        ? getInfoOut().origNChan()
        : GetSettings().n_channels;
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

    DetermineChannelBlocks(chan_block_start_freqs_);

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
    for (ddecal::SolverBase* solver : GetSolver().ConstraintSolvers()) {
      InitializeSolverConstraints(
          *solver, GetSettings(), used_antenna_positions, used_antenna_names,
          GetSourceDirections(), channel_block_frequencies);
    }

    GetSolver().Initialize(getInfoOut().antennaUsed().size(),
                           GetSettings().sub_solutions_per_direction,
                           chan_block_start_freqs_.size() - 1);

    GetInitialSolutions().Initialize(GetPatchesPerDirection().size(),
                                     GetSolver().NSolutionPolarizations());

    // SolveCurrentInterval will add solution intervals to the solutions.
    const size_t n_solutions = GetSettings().GetNSolutions();
    GetSolutions().reserve(n_solutions);
    GetConstraintSolutions().reserve(n_solutions);
    iterations_.reserve(n_solutions);
    approx_iterations_.reserve(n_solutions);
  }

  if (GetSolutionWriter()) {
    GetSolutionWriter()->AddAntennas(getInfoOut().antennaNames(), antenna_pos);
  }
}

// Bda handles channel blocks using the start freq (edges) as boundary
void BdaDdeCal::DetermineChannelBlocks(
    std::vector<double>& channel_blocks_edges) const {
  // Combine channels into channel blocks. Since many baselines are not
  // averaged, use the same strategy as the regular DdeCal.
  size_t n_channel_blocks = 1;
  if (GetSettings().n_channels > 0) {
    n_channel_blocks =
        std::max(getInfoOut().nchan() / GetSettings().n_channels, size_t(1));
  }

  // Although getInfoOut().chanWidths(baseline) differs between baselines,
  // min_freq and max_freq should be equal for all baselines.
  const double min_freq = getInfoOut().chanFreqs(0).front() -
                          (getInfoOut().chanWidths(0).front() / 2);
  const double max_freq = getInfoOut().chanFreqs(0).back() +
                          (getInfoOut().chanWidths(0).back() / 2);
  const double chan_width = (max_freq - min_freq) / getInfoOut().nchan();

  channel_blocks_edges.clear();
  channel_blocks_edges.reserve(n_channel_blocks + 1);
  channel_blocks_edges.push_back(min_freq);
  for (size_t ch_block = 0; ch_block < n_channel_blocks; ++ch_block) {
    // Compute each boundary directly from the absolute channel index. Adding
    // the block size to the previous boundary would accumulate rounding
    // errors over the channel blocks.
    const size_t next_index =
        (ch_block + 1) * getInfoOut().nchan() / n_channel_blocks;
    channel_blocks_edges.push_back(min_freq + next_index * chan_width);
  }
}

void BdaDdeCal::SetSourceDirections() {
  assert(GetSourceDirections().empty());
  GetSourceDirections().reserve(GetDirectionNames().size());
  std::map<std::string, dp3::base::Direction>& directions =
      GetWritableInfoOut().GetDirections();

  // Process sub-steps by calling their GetFirstDirection() method.
  for (std::size_t i = 0; i < GetSteps().size(); ++i) {
    const base::Direction direction = GetSteps()[i]->GetFirstDirection();
    if (GetSettings().keep_model_data) {
      // Save the directions for next steps.
      directions[GetDirectionNames()[i]] = direction;
    }
    GetSourceDirections().push_back(direction);
  }

  // Process reused model data directions, for which there's no sub-step.
  for (std::size_t i = GetSteps().size(); i < GetDirectionNames().size(); ++i) {
    // Look up the direction in directions. Use the phase center as fall back.
    base::Direction direction = getInfoOut().phaseCenterDirection();
    const auto search_result = directions.find(GetDirectionNames()[i]);
    if (search_result != directions.end()) {
      direction = search_result->second;
      if (!GetSettings().keep_model_data) {
        // Remove the consumed directions from the output directions list.
        directions.erase(search_result);
      }
    }
    GetSourceDirections().push_back(direction);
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
  GetTimer().start();

  for (size_t i = GetSteps().size(); i < GetDirectionNames().size(); ++i) {
    // Reused model data must exist.
    if (!buffer->HasData(GetDirectionNames()[i])) {
      throw std::runtime_error("BdaDdeCal '" + GetSettings().name +
                               "' did not receive model data named '" +
                               GetDirectionNames()[i] + "'.");
    }
  }

  if (!uvw_flagger_step_->isDegenerate()) {
    uvw_flagger_step_->process(std::move(buffer));
    std::vector<std::unique_ptr<base::BdaBuffer>> uvw_flagged_buffer =
        uvw_flagger_result_step_->Extract();
    assert(1 == uvw_flagged_buffer.size());
    buffer = std::move(uvw_flagged_buffer.front());
  }

  GetPredictTimer().start();

  aocommon::Logger::Debug
      << "Acquiring one timestep of model data for DDECal.\n";

#if defined(USE_FAST_PREDICT) && defined(HAVE_GPU_SUPPORT)
  common::FastPredictBatcher::Scope prediction_batch(multi_predict_.get());
#endif
  if (use_serial_predict_loop) {
    schaapcommon::RecursiveFor recursive_for;
    std::atomic<size_t> next_direction{0};
    const size_t n_workers = std::min(n_outer_threads, GetSteps().size());
    recursive_for.Run(0, n_workers, [&](size_t) {
      while (true) {
        const size_t direction =
            next_direction.fetch_add(1, std::memory_order_relaxed);
        if (direction >= GetSteps().size()) break;

        GetSteps()[direction]->process(
            std::make_unique<BdaBuffer>(*buffer, common::Fields()));
      }
    });
  } else {
    for (std::shared_ptr<ModelDataStep>& step : GetSteps()) {
      // Feed metadata-only copies of the BDA buffer to the steps.
      // The steps will create and fill the data field in the copy.
      step->process(std::make_unique<BdaBuffer>(*buffer, common::Fields()));
    }
  }

#if defined(USE_FAST_PREDICT) && defined(HAVE_GPU_SUPPORT)
  prediction_batch.Flush();
#endif

  GetPredictTimer().stop();

  // Always store the input buffer, since BdaDdeCal should forward the
  // unmodified weights and flags to its next step.

  // When only_predict is false and all predict sub-steps have completed a model
  // buffer, solver_buffer_ will receive the input buffer and all model buffers.
  input_buffers_.push_back(std::move(buffer));

  ExtractResults();

  GetTimer().stop();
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
    const std::string& direction_name = GetDirectionNames()[direction];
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
  for (const std::string& name : GetDirectionNames()) {
    if (!buffer.HasData(name)) {
      return false;
    }
  }
  return true;
}

void BdaDdeCal::SumModels(BdaBuffer& buffer) const {
  // Move the data for the first direction to the main data buffer.
  buffer.MoveData(buffer, GetDirectionNames().front(), "");

  // Add the data for the other directions to the main data buffer.
  std::complex<float> restrict* main_data = buffer.GetData();
  const size_t data_size = buffer.GetNumberOfElements();
  for (std::size_t d = 1; d < GetDirectionNames().size(); ++d) {
    const std::complex<float> restrict* direction_data =
        buffer.GetData(GetDirectionNames()[d]);

    for (std::size_t j = 0; j < data_size; ++j) {
      main_data[j] += direction_data[j];
    }

    buffer.RemoveData(GetDirectionNames()[d]);
  }
}

void BdaDdeCal::ProcessCompleteDirections() {
  if (GetSettings().only_predict) {
    while (!input_buffers_.empty() &&
           HasAllDirections(*input_buffers_.front())) {
      std::unique_ptr<BdaBuffer> buffer = std::move(input_buffers_.front());
      input_buffers_.pop_front();
      if (!GetSettings().keep_model_data) SumModels(*buffer);
      getNextStep()->process(std::move(buffer));
    }
  } else {
    const bool keep_unweighted_model_data =
        GetSettings().keep_model_data || GetSettings().subtract;
    while (!input_buffers_.empty() &&
           HasAllDirections(*input_buffers_.front())) {
      // Send the input buffer to solver_buffer_.
      solver_buffer_->AppendAndWeight(std::move(input_buffers_.front()),
                                      GetDirectionNames(),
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
  GetSolveTimer().start();
  const size_t n_channel_blocks = chan_block_start_freqs_.size() - 1;
  const size_t n_antennas = getInfoOut().antennaUsed().size();

  const bool linear_mode =
      GetSettings().solver_algorithm == ddecal::SolverAlgorithm::kLowRank;
  using UniPtr = std::unique_ptr<dp3::ddecal::UniSolveData>;
  using DuoPtr = std::unique_ptr<dp3::ddecal::DuoSolveData>;
  using FullPtr = std::unique_ptr<dp3::ddecal::FullSolveData>;
  std::variant<UniPtr, DuoPtr, FullPtr> solve_data;
  switch (GetSettings().solver_data_use) {
    case ddecal::SolverDataUse::kSingle:
      solve_data = std::make_unique<dp3::ddecal::UniSolveData>(
          *solver_buffer_, n_channel_blocks, n_antennas,
          GetSettings().sub_solutions_per_direction, antennas1_, antennas2_,
          linear_mode);
      break;
    case ddecal::SolverDataUse::kDual:
      solve_data = std::make_unique<dp3::ddecal::DuoSolveData>(
          *solver_buffer_, n_channel_blocks, n_antennas,
          GetSettings().sub_solutions_per_direction, antennas1_, antennas2_,
          linear_mode);
      break;
    case ddecal::SolverDataUse::kFull:
      solve_data = std::make_unique<dp3::ddecal::FullSolveData>(
          *solver_buffer_, n_channel_blocks, n_antennas,
          GetSettings().sub_solutions_per_direction, antennas1_, antennas2_,
          linear_mode);
      break;
  }

  const int current_interval = GetSolutions().size();
  assert(current_interval == solver_buffer_->GetCurrentInterval());
  const double current_center_time =
      getInfoOut().startTime() +
      (current_interval + 0.5) * solution_interval_duration_;

  GetSolutions().emplace_back(n_channel_blocks);
  const size_t block_solution_size = GetSettings().GetNSolutions() *
                                     n_antennas *
                                     GetSolver().NSolutionPolarizations();
  for (std::vector<std::complex<double>>& block_solution :
       GetSolutions().back()) {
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

  std::vector<ddecal::SolverBase*> solvers = GetSolver().ConstraintSolvers();
  for (ddecal::SolverBase* solver : solvers) {
    for (const std::unique_ptr<ddecal::Constraint>& constraint :
         solver->GetConstraints()) {
      constraint->SetWeights(weights_per_antenna);
    }
  }

  InitializeCurrentSolutions(current_center_time);

  ddecal::SolverBase::SolveResult result;
  switch (GetSettings().solver_data_use) {
    case ddecal::SolverDataUse::kSingle:
      if (GetSettings().model_weighted_constraints) {
        GetSolver().SetDdConstraintWeights(
            std::get<UniPtr>(solve_data)->GetSolutionWeights());
      }
      result = GetSolver().Solve(*std::get<UniPtr>(solve_data),
                                 GetSolutions().back(), current_center_time);
      break;
    case ddecal::SolverDataUse::kDual:
      if (GetSettings().model_weighted_constraints) {
        GetSolver().SetDdConstraintWeights(
            std::get<DuoPtr>(solve_data)->GetSolutionWeights());
      }
      result = GetSolver().Solve(*std::get<DuoPtr>(solve_data),
                                 GetSolutions().back(), current_center_time);
      break;
    case ddecal::SolverDataUse::kFull:
      if (GetSettings().model_weighted_constraints) {
        GetSolver().SetDdConstraintWeights(
            std::get<FullPtr>(solve_data)->GetSolutionWeights());
      }
      result = GetSolver().Solve(*std::get<FullPtr>(solve_data),
                                 GetSolutions().back(), current_center_time);
      break;
  }

  assert(iterations_.size() == GetSolutions().size() - 1);
  assert(approx_iterations_.size() == GetSolutions().size() - 1);
  iterations_.push_back(result.iterations);
  approx_iterations_.push_back(result.constraint_iterations);

  if (GetSettings().subtract || GetSettings().keep_model_data) {
    solver_buffer_->ApplySolutions(
        GetSolutions().back(), chan_block_start_freqs_,
        GetSolver().NSolutionPolarizations(), antennas1_, antennas2_,
        getInfoOut().BdaChanFreqs());
  }

  // Check for nonconvergence and flag if desired. Unconverged solutions are
  // identified by the number of iterations being one more than the max
  // allowed number.
  if (GetSettings().flag_unconverged &&
      result.iterations > GetSolver().GetMaxIterations()) {
    if (GetSettings().flag_diverged_only) {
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
    GetConstraintSolutions().push_back(std::move(result.results));
  } else {  // Add an empty constraint solution for the solution interval.
    GetConstraintSolutions().emplace_back();
  }
  assert(GetSolutions().size() == GetConstraintSolutions().size());

  GetSolveTimer().stop();
}

void BdaDdeCal::InitializeCurrentSolutions(double interval_center_time) {
  std::vector<std::vector<std::complex<double>>>& current_solution =
      GetSolutions().back();

  bool propagate =
      GetSolutions().size() > 1 && GetSettings().propagate_solutions;
  if (propagate && GetSettings().propagate_converged_only &&
      iterations_[GetSolutions().size() - 2] > GetSolver().GetMaxIterations()) {
    propagate = false;
  }

  if (propagate) {
    // Copy the data from the previous solution, without reallocating
    // data structures.
    const std::vector<std::vector<std::complex<double>>>& prev_solution =
        *(GetSolutions().end() - 2);
    assert(current_solution.size() == prev_solution.size());

    for (size_t block = 0; block < current_solution.size(); ++block) {
      auto& current_block = current_solution[block];
      const auto& prev_block = prev_solution[block];
      assert(current_block.size() == prev_block.size());
      std::copy(prev_block.begin(), prev_block.end(), current_block.begin());
    }
  } else if (!GetInitialSolutions().Empty()) {
    GetInitialSolutions().Read(GetSettings(), current_solution,
                               getInfoOut().GetUsedAntennaNames(),
                               GetChannelBlockFrequencies(),
                               GetSourceDirections(), interval_center_time);
  } else if (GetSolver().NSolutionPolarizations() == 4) {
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
  GetTimer().start();
  GetPredictTimer().start();
  for (std::shared_ptr<ModelDataStep>& step : GetSteps()) {
    step->finish();
  }
  GetPredictTimer().stop();

  ExtractResults();
  ProcessCompleteDirections();
  assert(input_buffers_.empty());

  if (!GetSettings().only_predict) {
    while (solver_buffer_->BufferCount() > 0) {
      SolveCurrentInterval();
      solver_buffer_->AdvanceInterval();
    }
    ProcessDone();
    if (GetSolutionWriter()) WriteSolutions();
  }
  GetTimer().stop();

  getNextStep()->finish();
}

void BdaDdeCal::ProcessDone() {
  for (std::unique_ptr<BdaBuffer>& done_buffer : solver_buffer_->GetDone()) {
    if (GetSettings().subtract) {
      // Subtract model data for all directions from the main data.
      // SolveCurrentInterval() already applied the solutions to the model data.
      std::complex<float> restrict* main_data = done_buffer->GetData();
      const std::size_t data_size = done_buffer->GetNumberOfElements();

      for (const std::string& direction_name : GetDirectionNames()) {
        const std::complex<float> restrict* model_data =
            done_buffer->GetData(direction_name);

        for (std::size_t i = 0; i < data_size; ++i) {
          main_data[i] -= model_data[i];
        }
      }
    }
    if (!GetSettings().keep_model_data) {
      for (const std::string& direction_name : GetDirectionNames()) {
        done_buffer->RemoveData(direction_name);
      }
    }
    getNextStep()->process(std::move(done_buffer));
  }
}

void BdaDdeCal::show(std::ostream& stream) const {
  stream << getStepName() << " " << GetSettings().name << '\n'
         << "  mode (constraints):  " << ToString(GetSettings().mode) << '\n'
         << "  directions:          " << GetPatchesPerDirection() << '\n';
  auto const& initial_solutions = GetInitialSolutions();
  initial_solutions.Show(stream);
  if (GetSolver()) {
    const size_t nchan = GetSettings().n_channels == 0
                             ? size_t(getInfoOut().nchan())
                             : GetSettings().n_channels;
    stream << "  solver algorithm:    "
           << ddecal::ToString(GetSettings().solver_algorithm) << '\n'
           << "  H5Parm:              " << GetSettings().h5parm_name << '\n'
           << "  subtract model:      " << std::boolalpha
           << GetSettings().subtract << '\n'
           << "  solution interval:   " << solution_interval_duration_ << " s\n"
           << "  #solutions/direction:"
           << GetSettings().sub_solutions_per_direction << '\n'
           << "  #channels/block:     " << nchan << '\n'
           << "  #channel blocks:     " << chan_block_start_freqs_.size() - 1
           << '\n'
           << "  tolerance:           " << GetSolver()->GetAccuracy() << '\n'
           << "  max iter:            " << GetSolver()->GetMaxIterations()
           << '\n'
           << "  flag unconverged:    " << std::boolalpha
           << GetSettings().flag_unconverged << '\n'
           << "     diverged only:    " << std::boolalpha
           << GetSettings().flag_diverged_only << '\n'
           << "  propagate solutions: " << std::boolalpha
           << GetSettings().propagate_solutions << '\n'
           << "       converged only: " << std::boolalpha
           << GetSettings().propagate_converged_only << '\n'
           << "  detect stalling:     " << std::boolalpha
           << GetSolver()->GetDetectStalling() << '\n'
           << "  step size:           " << GetSolver()->GetStepSize() << '\n';
    ShowConstraintSettings(stream, GetSettings());
  }

  for (size_t dir = 0; dir < GetSteps().size(); ++dir) {
    stream << "Model steps for direction " << GetPatchesPerDirection()[dir]
           << '\n';
    for (std::shared_ptr<Step> step = GetSteps()[dir]; step;
         step = step->getNextStep()) {
      step->show(stream);
    }
    stream << '\n';
  }

  uvw_flagger_step_->show(stream);
}

void BdaDdeCal::showTimings(std::ostream& os, double duration) const {
  DdeCalBase::showTimings(os, duration);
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