// DDECal.cc: DP3 step class to do a direction dependent gain calibration
// Copyright (C) 2023 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later
//
// @author Tammo Jan Dijkema & André Offringa

#include "DdeCal.h"

#include <algorithm>
#include <array>
#include <iomanip>
#include <iostream>
#include <utility>
#include <atomic>

#include <casacore/casa/Quanta/Quantum.h>

#include <xtensor/views/xview.hpp>

#include <aocommon/logger.h>
#include <aocommon/matrix2x2.h>
#include <aocommon/matrix2x2diag.h>

#include <schaapcommon/facets/facet.h>

#include "base/DP3.h"
#include "base/Version.h"

#include "sky_model/SkyModelFunctions.h"

#include "common/StreamUtil.h"

#include "ddecal/SolverFactory.h"
#include "ddecal/constraints/SmoothnessConstraint.h"
#ifdef HAVE_CALIBRATION_AGGREGATION
#include "ddecal/gain_solvers/AggregateSolveData.h"
#endif
#include "ddecal/gain_solvers/SolveData.h"
#include "ddecal/gain_solvers/SolverTools.h"
#include "ddecal/linear_solvers/LLSSolver.h"

#include "IDGPredict.h"
#include "MSUpdater.h"
#include "MSWriter.h"
#include "MsColumnReader.h"
#include "Predict.h"
#include "PredictionGpuResources.h"
#if defined(HAVE_GPU_SUPPORT)
#include "common/FastPredictBatcher.h"
#endif
#if defined(HAVE_LIBDIRAC) || defined(HAVE_LIBDIRAC_CUDA)
#include "SagecalPredict.h"
#endif

using aocommon::FitsReader;

using schaapcommon::facets::Facet;
using schaapcommon::h5parm::GainType;
using schaapcommon::h5parm::JonesParameters;

using dp3::base::DPBuffer;
using dp3::base::DPInfo;
using dp3::base::FlagCounter;
using dp3::ddecal::LLSSolver;
using dp3::ddecal::LLSSolverType;
using dp3::common::operator<<;

namespace dp3::steps {

DdeCal::DdeCal(const common::ParameterSet& parset, const std::string& prefix)
    : DdeCalBase(parset, prefix),
      solutions_(),
      n_solution_intervals_(1),
      first_solution_index_(0),
      n_channels_(GetSettings().n_channels),
      uvw_flag_step_(parset, prefix, Step::MsType::kRegular),
      store_solution_in_buffer_(parset.getBool(prefix + "storebuffer", false)) {
  if (!GetSettings().stat_filename.empty()) {
    statistics_stream_ =
        std::make_unique<std::ofstream>(GetSettings().stat_filename);
  }

  if (!GetSettings().h5parm_name.empty()) {
    SetSolutionWriter(
        std::make_unique<ddecal::SolutionWriter>(GetSettings().h5parm_name));
  }

  // Initialize steps
  InitializeColumnReaders(parset, prefix);
  InitializeIDG(parset, prefix);
  InitializePredictSteps(parset, prefix);
}

void DdeCal::InitializeColumnReaders(const common::ParameterSet& parset,
                                     const std::string& prefix) {
  for (const std::string& col : GetSettings().model_data_columns) {
    GetPatchesPerDirection().emplace_back(1, col);
    GetDirectionNames().emplace_back(prefix + col);
    GetSteps().push_back(std::make_shared<MsColumnReader>(
        parset, prefix, MsType::kRegular, col));
    SetModelNextSteps(*GetSteps().back(), col, parset, prefix);
  }
}

void DdeCal::InitializeModelReuse() {
  DdeCalBase::InitializeModelReuse();
  const std::vector<std::pair<std::string, std::string>> reused_directions =
      GetSettings().GetReusedDirections(getInfoIn().GetDirections());

  for (const auto& [name, name_without_prefix] : reused_directions) {
    // Add original direction names to model_direction_names for bufin model
    // data verification.
    model_direction_names_.emplace_back(name);

    // Add a nullptr step for this direction, so there is still an entry in
    // itsSteps for each direction.
    GetSteps().emplace_back();
  }
}

void DdeCal::InitializeIDG(const common::ParameterSet& parset,
                           const std::string& prefix) {
  // TODO it would be nicer to get a new method in the DS9 reader to first get
  // names of directions and pass that to idgpredict. It will then read it
  // itself instead of DDECal having to do everything. It is better to do it all
  // in IDGPredict, so we can also make it
  if (GetSettings().idg_region_filename.empty() &&
      GetSettings().idg_image_filenames.empty()) {
    return;
  }

  const std::vector<FitsReader> readers =
      IDGPredict::GetReaders(GetSettings().idg_image_filenames);
  std::vector<Facet> facets =
      IDGPredict::GetFacets(GetSettings().idg_region_filename, readers.front());

  for (size_t i = 0; i < facets.size(); ++i) {
    std::string facet_dir_label = facets[i].DirectionLabel();
    std::string dir_name =
        facet_dir_label.empty() ? ("dir" + std::to_string(i)) : facet_dir_label;

    GetPatchesPerDirection().emplace_back(1, dir_name);
    GetDirectionNames().emplace_back(prefix + dir_name);

    GetSteps().push_back(std::make_shared<IDGPredict>(
        parset, prefix, readers, std::vector<Facet>{facets[i]}));
    SetModelNextSteps(*GetSteps().back(), facet_dir_label, parset, prefix);
  }
}

void DdeCal::InitializePredictSteps(const common::ParameterSet& parset,
                                    const std::string& prefix) {
  std::vector<std::vector<std::string>> directions =
      sky_model::MakeDirectionList(GetSettings().directions,
                                   GetSettings().source_db);

#if !defined(HAVE_GPU_SUPPORT)
  if (parset.getBool(prefix + "usegpuprediction", false)) {
    aocommon::Logger::Warn
        << "Setting '" << prefix
        << "usegpuprediction' is ignored because DP3 was built without GPU "
           "support (BUILD_WITH_CUDA=OFF).\n";
  }
#endif

#if defined(USE_FAST_PREDICT) && defined(HAVE_GPU_SUPPORT)
  std::shared_ptr<cu::Device> device;
  std::shared_ptr<cu::Context> context;
  if (!directions.empty() && !GetSettings().use_sagecal_predict &&
      parset.getBool(prefix + "usefastpredict", true) &&
      parset.getBool(prefix + "usegpuprediction", false)) {
    const auto resources = GetPredictionGpuResources();
    device = resources.first;
    context = resources.second;
    multi_predict_ =
        std::make_shared<common::FastPredictBatcher>(device, context);
  }
#endif

  for (std::vector<std::string>& direction : directions) {
    if (GetSettings().use_sagecal_predict) {
#if defined(HAVE_LIBDIRAC) || defined(HAVE_LIBDIRAC_CUDA)
      GetSteps().push_back(
          std::make_shared<SagecalPredict>(parset, prefix, direction));
#else
      throw std::runtime_error(
          "use_sagecal_predict setting is not supported since DP3 was built "
          "without "
          "SAGECal support.");
#endif
    } else {
      auto predict = std::make_shared<Predict>(parset, prefix, direction);
#if defined(USE_FAST_PREDICT) && defined(HAVE_GPU_SUPPORT)
      if (device) {
        predict->SetFastPredictBatcher(multi_predict_);
      }
#endif
      GetSteps().push_back(std::move(predict));
    }
    SetModelNextSteps(*GetSteps().back(), direction.front(), parset, prefix);
    GetDirectionNames().push_back(prefix + direction.front());
    GetPatchesPerDirection().push_back(std::move(direction));
  }
}

void DdeCal::SetModelNextSteps(Step& step, const std::string& direction,
                               const common::ParameterSet& parset,
                               const std::string& prefix) const {
  std::string step_names_key = prefix + "modelnextsteps." + direction;
  if (!parset.isDefined(step_names_key)) {
    step_names_key = prefix + "modelnextsteps";  // Fall back setting.
  }

  if (parset.isDefined(step_names_key)) {
    Step::ShPtr first_step = base::MakeStepsFromParset(
        parset, "", step_names_key, "", false, steps::Step::MsType::kRegular);

    if (first_step) {
      step.setNextStep(first_step);
    }
  }
}

void DdeCal::updateInfo(const DPInfo& infoIn) {
  Step::updateInfo(infoIn);

  SetSolver(ddecal::CreateSolver(GetSettings(), infoIn.antennaNames()));

  InitializeModelReuse();

  if (GetPatchesPerDirection().empty()) {
    throw std::runtime_error(
        "DDECal initialized with 0 directions: something is wrong with your "
        "parset or your sourcedb");
  }

  GetSettings().PrepareSubSolutionsPerDirection(
      GetPatchesPerDirection().size());

  if (GetSettings().aggregate) {
#ifndef HAVE_CALIBRATION_AGGREGATION
    throw std::runtime_error(
        "ddecal.aggregate=true was requested, but this DP3 binary was built "
        "without calibration aggregation support. Reconfigure with "
        "-DUSE_CALIBRATION_AGGREGATION=ON, or set "
        "ddecal.aggregate=false.");
#endif
    GetSettings().CheckAggregationSupported();
  }

  uvw_flag_step_.updateInfo(infoIn);

  if (GetRequestedSolutionInterval() == 0) {
    SetRequestedSolutionInterval(getInfoOut().ntime());
  }

  // Update info for substeps and set other required parameters
  for (std::shared_ptr<ModelDataStep>& step : GetSteps()) {
    if (!step) continue;

    step->setInfo(infoIn);

    if (auto s = std::dynamic_pointer_cast<Predict>(step)) {
      s->SetThreadData(&measures_mutex_);
    } else if (auto s = std::dynamic_pointer_cast<IDGPredict>(step)) {
      n_solution_intervals_ = std::max(n_solution_intervals_,
                                       s->GetBufferSize() / GetSteps().size() /
                                           GetRequestedSolutionInterval());
      // We increment by one so the IDGPredict will not flush in its process
      s->SetBufferSize(GetRequestedSolutionInterval() * n_solution_intervals_ +
                       1);
    } else if (std::dynamic_pointer_cast<MsColumnReader>(step)) {
      // Step is valid. There's nothing to set.
#if defined(HAVE_LIBDIRAC) || defined(HAVE_LIBDIRAC_CUDA)
    } else if (std::dynamic_pointer_cast<SagecalPredict>(step)) {
      // Step is valid. There's nothing to set.
#endif
    } else {
      throw std::runtime_error("DDECal received an invalid first model step");
    }
  }

  if (!uvw_flag_step_.isDegenerate()) {
    data_result_step_ = std::make_shared<ResultStep>();
    uvw_flag_step_.setNextStep(data_result_step_);
  }
  if (!uvw_flag_step_.isDegenerate() || GetSettings().min_vis_ratio > 0.0) {
    // The UVWFlagger and/or flagChannelBlock() may modify the flags.
    // Create a buffer for storing the original flags.
    original_flags_.resize({n_solution_intervals_,
                            GetRequestedSolutionInterval(), infoIn.nbaselines(),
                            infoIn.nchan(), infoIn.ncorr()});
  }

  // For each sub step chain, add a resultstep and get required fields.
  required_fields_.resize(GetSteps().size());
  result_steps_.resize(GetSteps().size());
  for (size_t dir = 0; dir < GetSteps().size(); ++dir) {
    if (!GetSteps()[dir]) continue;

    required_fields_[dir] = base::GetChainRequiredFields(GetSteps()[dir]);

    result_steps_[dir] = std::make_shared<MultiResultStep>(
        GetRequestedSolutionInterval() * n_solution_intervals_);

    // Add the resultstep to the end of the model next steps
    std::shared_ptr<Step> step = GetSteps()[dir];
    while (step->getNextStep()) {
      step = step->getNextStep();
    }
    step->setNextStep(result_steps_[dir]);
  }

  if (n_channels_ == 0 || n_channels_ > getInfoOut().nchan()) {
    n_channels_ = getInfoOut().nchan();
  }

  // Create lists with used antenna indices, similarly to
  // DPInfo::RemoveUnusedAntennas.
  antennas1_.resize(getInfoOut().getAnt1().size());
  antennas2_.resize(getInfoOut().getAnt2().size());
  for (size_t i = 0; i < antennas1_.size(); ++i) {
    antennas1_[i] = getInfoOut().antennaMap()[getInfoOut().getAnt1()[i]];
    antennas2_[i] = getInfoOut().antennaMap()[getInfoOut().getAnt2()[i]];
  }

  // Convert antenna positions from casacore types to std types.
  std::vector<std::array<double, 3>> antennaPos(
      getInfoOut().antennaPos().size());
  for (unsigned int i = 0; i < getInfoOut().antennaPos().size(); ++i) {
    const casacore::Quantum<casacore::Vector<double>> pos =
        getInfoOut().antennaPos()[i].get("m");
    antennaPos[i][0] = pos.getValue()[0];
    antennaPos[i][1] = pos.getValue()[1];
    antennaPos[i][2] = pos.getValue()[2];
  }

  if (GetSolutionWriter()) {
    // Fill antenna info in H5Parm.
    // Fill in metadata for all antennas, also those that may be filtered out.
    GetSolutionWriter()->AddAntennas(getInfoOut().antennaNames(), antennaPos);
  }

  size_t nSolTimes =
      (getInfoOut().ntime() + GetRequestedSolutionInterval() - 1) /
      GetRequestedSolutionInterval();
  const size_t n_channel_blocks = getInfoOut().nchan() / n_channels_;
  GetSolutions().resize(nSolTimes);
  n_iterations_.resize(nSolTimes);
  n_approximating_iterations_.resize(nSolTimes);
  GetConstraintSolutions().resize(nSolTimes);
  visibilities_in_interval_.assign(n_channel_blocks,
                                   std::pair<size_t, size_t>(0, 0));

  DetermineChannelBlocks(channel_block_start_);
  channel_block_frequencies_ = GetChannelBlockFrequencies();

  weights_per_antenna_.assign(
      channel_block_frequencies_.size() * getInfoOut().antennaUsed().size(),
      0.0);

  GetSourceDirections().reserve(GetSteps().size());
  std::map<std::string, dp3::base::Direction>& directions =
      GetWritableInfoOut().GetDirections();
  for (unsigned int i = 0; i < GetSteps().size(); ++i) {
    const std::shared_ptr<ModelDataStep>& step = GetSteps()[i];
    base::Direction direction = getInfoOut().phaseCenterDirection();

    if (step) {
      direction = step->GetFirstDirection();
    } else {
      auto search_result = directions.find(GetDirectionNames()[i]);
      if (search_result != directions.end()) {
        direction = search_result->second;
        if (!GetSettings().keep_model_data) {
          // Remove the consumed directions from the output directions list.
          directions.erase(search_result);
        }
      }
    }

    GetSourceDirections().push_back(direction);
  }

  // Save directions of model data for next steps.
  if (GetSettings().keep_model_data) {
    assert(GetSourceDirections().size() == GetDirectionNames().size());

    for (size_t i = 0; i < GetDirectionNames().size(); ++i) {
      GetWritableInfoOut().GetDirections()[GetDirectionNames()[i]] =
          GetSourceDirections()[i];
    }
  }

  // Prepare positions and names for the used antennas only.
  const std::vector<std::string> used_antenna_names =
      getInfoOut().GetUsedAntennaNames();
  std::vector<std::array<double, 3>> used_antenna_positions;
  used_antenna_positions.reserve(getInfoOut().antennaUsed().size());
  for (const int& ant : getInfoOut().antennaUsed()) {
    used_antenna_positions.push_back(antennaPos[ant]);
  }

  for (ddecal::SolverBase* solver : GetSolver().ConstraintSolvers()) {
    InitializeSolverConstraints(*solver, GetSettings(), used_antenna_positions,
                                used_antenna_names, GetSourceDirections(),
                                channel_block_frequencies_);
  }

  size_t n_st = getInfoOut().antennaUsed().size();
  // Give renumbered antennas to solver
  GetSolver().Initialize(n_st, GetSettings().sub_solutions_per_direction,
                         n_channel_blocks);

  for (size_t i = 0; i < nSolTimes; ++i) {
    GetSolutions()[i].resize(n_channel_blocks);
  }

  GetInitialSolutions().Initialize(GetPatchesPerDirection().size(),
                                   GetSolver().NSolutionPolarizations());
}

void DdeCal::DetermineChannelBlocks(std::vector<size_t>& channel_blocks) const {
  const size_t n_channel_blocks = getInfoOut().nchan() / n_channels_;
  channel_blocks.resize(n_channel_blocks + 1);
  channel_blocks.front() = 0;
  for (size_t ch_block = 0; ch_block != n_channel_blocks; ++ch_block) {
    channel_blocks[ch_block + 1] =
        (ch_block + 1) * getInfoOut().nchan() / n_channel_blocks;
  }
}

std::vector<double> DdeCal::GetChannelBlockFrequencies() const {
  size_t n_channel_blocks = getInfoOut().nchan() / n_channels_;
  std::vector<double> channel_block_frequencies;

  channel_block_frequencies.resize(n_channel_blocks);
  for (size_t ch_block = 0; ch_block != n_channel_blocks; ++ch_block) {
    const size_t block_size =
        channel_block_start_[ch_block + 1] - channel_block_start_[ch_block];
    const double* freq_start =
        getInfoOut().chanFreqs().data() + channel_block_start_[ch_block];
    const double meanFreq =
        std::accumulate(freq_start, freq_start + block_size, 0.0) / block_size;
    channel_block_frequencies[ch_block] = meanFreq;
  }
  return channel_block_frequencies;
}

void DdeCal::show(std::ostream& os) const {
  os << getStepName() << " " << GetSettings().name << '\n'
     << "  mode (constraints):  " << ToString(GetSettings().mode) << '\n'
     << "  algorithm:           "
     << ddecal::ToString(GetSettings().solver_algorithm) << '\n'
     << "  H5Parm:              " << GetSettings().h5parm_name << '\n'
     << "  write sol to buffer: " << std::boolalpha << store_solution_in_buffer_
     << '\n'
     << "  solution interval:   " << GetRequestedSolutionInterval() << '\n'
     << "  nchan:               " << n_channels_ << '\n'
     << "  direction count:     " << GetPatchesPerDirection().size() << '\n'
     << "  directions:          " << GetPatchesPerDirection() << '\n'
     << "  sols per direction:  " << GetSettings().sub_solutions_per_direction
     << '\n'
     << "  aggregate:           " << std::boolalpha << GetSettings().aggregate
     << '\n';
  GetInitialSolutions().Show(os);
  if (GetSettings().min_vis_ratio != 0.0) {
    os << "  min visib. ratio:    " << GetSettings().min_vis_ratio << '\n';
  }
  os << "  tolerance:           " << GetSolver()->GetAccuracy() << '\n'
     << "  max iter:            " << GetSolver()->GetMaxIterations() << '\n'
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
  ShowConstraintSettings(os, GetSettings());
  os << "  approximate fitter:  " << GetSettings().approximate_tec << '\n'
     << "  only predict:        " << GetSettings().only_predict << '\n'
     << "  subtract model:      " << GetSettings().subtract << '\n'
     << "  keep model:          " << GetSettings().keep_model_data << '\n';
  for (size_t i = 0; i < GetSteps().size(); ++i) {
    std::shared_ptr<Step> step = GetSteps()[i];
    if (step) {
      os << "Model steps for direction " << GetPatchesPerDirection()[i][0]
         << '\n';
      do {
        step->show(os);
        step = step->getNextStep();
      } while (step);
    } else {
      os << "Direction " << GetPatchesPerDirection()[i][0]
         << " reuses data from " << GetDirectionNames()[i];
    }
    os << '\n';
  }
  uvw_flag_step_.show(os);
}

void DdeCal::showTimings(std::ostream& os, double duration) const {
  const double totaltime = GetTimer().getElapsed();
  os << "  ";
  FlagCounter::showPerc1(os, GetTimer().getElapsed(), duration);
  os << getStepName() << " " << GetSettings().name << '\n';

  os << "          ";
  FlagCounter::showPerc1(os, GetPredictTimer().getElapsed(), totaltime);
  os << " of it spent in predict" << '\n';

#ifdef HAVE_CALIBRATION_AGGREGATION
  ShowAggregateTimings(os, totaltime);
#endif

  os << "          ";
  FlagCounter::showPerc1(os, GetSolveTimer().getElapsed(), totaltime);
  os << " of it spent in estimating gains and computing residuals" << '\n';

  GetSolver()->GetTimings(os, GetSolveTimer().getElapsed());

  os << "          ";
  FlagCounter::showPerc1(os, GetWriteTimer().getElapsed(), totaltime);
  os << " of it spent in writing gain solutions to disk" << '\n';

  os << "          ";
  os << "Substeps taken:" << '\n';
  for (const std::shared_ptr<ModelDataStep>& step : GetSteps()) {
    if (!step) continue;

    std::ostringstream step_stream;
    step->showTimings(step_stream, duration);
    const std::string step_string = std::move(step_stream).str();
    if (!step_string.empty()) os << "          " << step_string;
  }

  os << "Iterations taken: [";
  for (size_t i = 0; i < n_iterations_.size(); ++i) {
    if (i > 0) os << ",";
    os << n_iterations_[i];
    if (n_approximating_iterations_[i] != 0)
      os << '|' << n_approximating_iterations_[i];
  }
  os << "]" << '\n';
}

#ifdef HAVE_CALIBRATION_AGGREGATION
void DdeCal::ShowAggregateTimings(std::ostream& os, double total_time) const {
  if (GetSettings().aggregate) {
    // The accumulation runs inside the predict timer, so it is indented under
    // it. Finalization is a separate part of the step and sits at the same
    // level as the other entries.
    os << "              ";
    FlagCounter::showPerc1(os, aggregation_accumulation_timer_.getElapsed(),
                           total_time);
    os << " of it spent in calibration aggregation accumulation" << '\n';
    os << "                  ";
    FlagCounter::showPerc1(os, aggregation_weighting_timer_.getElapsed(),
                           total_time);
    os << " of it spent in weighting (AssignAndWeight)" << '\n';

    os << "          ";
    FlagCounter::showPerc1(os, aggregation_finalization_timer_.getElapsed(),
                           total_time);
    os << " of it spent in calibration aggregation finalization" << '\n';
    os << "              ";
    FlagCounter::showPerc1(os, aggregation_square_root_seconds_, total_time);
    os << " of it spent in aggregation square root (eigendecomposition)"
       << '\n';
    os << "              ";
    FlagCounter::showPerc1(os, aggregation_apply_seconds_, total_time);
    os << " of it spent in aggregation apply" << '\n';
    os << "              ";
    FlagCounter::showPerc1(
        os, aggregation_identity_seconds_ + aggregation_check_seconds_,
        total_time);
    os << " of it spent in aggregation masking and finite check" << '\n';
    os << "              ";
    FlagCounter::showPerc1(os, aggregation_copy_seconds_, total_time);
    os << " of it spent in aggregation reduced-system copy" << '\n';
    if (aggregation_n_batches_ != 0) {
      os << "              aggregation reduced " << aggregation_n_batches_
         << " system(s) of size " << aggregation_linear_size_ << "x"
         << aggregation_linear_size_ << '\n';
    }
  }
}
#endif

void DdeCal::InitializeSolutions(size_t buffer_index, double time) {
  const size_t solution_index = first_solution_index_ + buffer_index;
  assert(solution_index < GetSolutions().size());

  bool propagate_solutions =
      solution_index > 0 && GetSettings().propagate_solutions;
  if (propagate_solutions &&
      n_iterations_[solution_index - 1] > GetSolver().GetMaxIterations() &&
      GetSettings().propagate_converged_only) {
    propagate_solutions = false;
  }

  const bool use_initial_solutions = !GetInitialSolutions().Empty();

  if (propagate_solutions) {
    // Initialize solutions with those of the previous step.
    GetSolutions()[solution_index] = GetSolutions()[solution_index - 1];
  } else if (use_initial_solutions) {
    GetInitialSolutions().Read(GetSettings(), GetSolutions()[solution_index],
                               getInfoOut().GetUsedAntennaNames(),
                               channel_block_frequencies_,
                               GetSourceDirections(), time);
  } else {
    const size_t n_solutions = GetSettings().GetNSolutions();
    const size_t n_solution_values = n_solutions *
                                     getInfoOut().antennaUsed().size() *
                                     GetSolver().NSolutionPolarizations();

    if (GetSolver().NSolutionPolarizations() == 4) {
      // Initialize solutions with unity matrix [1 0 ; 0 1].
      for (std::vector<casacore::DComplex>& solution_vector :
           GetSolutions()[solution_index]) {
        solution_vector.resize(n_solution_values);
        for (size_t i = 0; i < n_solution_values; i += 4) {
          solution_vector[i + 0] = 1.0;
          solution_vector[i + 1] = 0.0;
          solution_vector[i + 2] = 0.0;
          solution_vector[i + 3] = 1.0;
        }
      }
    } else {
      // Initialize solutions with 1.
      for (std::vector<casacore::DComplex>& solution_vector :
           GetSolutions()[solution_index]) {
        solution_vector.assign(n_solution_values, 1.0);
      }
    }
  }
}

void DdeCal::FlagChannelBlock(size_t cbIndex, size_t bufferIndex) {
  const size_t nBl = getInfoOut().nbaselines();
  const size_t nChanBlocks = channel_block_frequencies_.size();
  const size_t channel_begin = channel_block_start_[cbIndex];
  const size_t channel_end = channel_block_start_[cbIndex + 1];
  // Set the antenna-based weights to zero
  for (size_t bl = 0; bl < nBl; ++bl) {
    size_t ant1 = getInfoOut().antennaMap()[getInfoOut().getAnt1()[bl]];
    size_t ant2 = getInfoOut().antennaMap()[getInfoOut().getAnt2()[bl]];
    weights_per_antenna_[ant1 * nChanBlocks + cbIndex] = 0.0;
    weights_per_antenna_[ant2 * nChanBlocks + cbIndex] = 0.0;
  }
  // Set the visibility flags to true for buffered weighting; the streaming
  // aggregation also masks these channels when finalizing.
  for (std::unique_ptr<DPBuffer>& buffer : input_buffers_[bufferIndex]) {
    xt::view(buffer->GetFlags(), xt::all(),
             xt::range(channel_begin, channel_end), xt::all()) = true;
  }
}

std::vector<bool> DdeCal::CheckMinimumVisibilities(size_t bufferIndex) {
  std::vector<bool> rejected_channels(getInfoOut().nchan(), false);
  for (size_t cb = 0; cb != channel_block_frequencies_.size(); ++cb) {
    double fraction = double(visibilities_in_interval_[cb].first) /
                      visibilities_in_interval_[cb].second;
    if (fraction < GetSettings().min_vis_ratio) {
      FlagChannelBlock(cb, bufferIndex);
      for (size_t channel = channel_block_start_[cb];
           channel < channel_block_start_[cb + 1]; ++channel) {
        rejected_channels[channel] = true;
      }
    }
  }
  return rejected_channels;
}

void DdeCal::DoSolve() {
  if (!GetSettings().aggregate) {
    // Without aggregation nothing consumed the model results while the
    // buffers flowed through, so they are still sitting in the result
    // steps here. With aggregation, FoldInputBuffers() in doPrepare()
    // already moved them into the input buffers and released them.
    for (size_t dir = 0; dir < GetPatchesPerDirection().size(); ++dir) {
      // For directions that reuse model data, the model data of the various
      // time steps should already be in the input buffers.
      if (!GetSteps()[dir]) continue;
      // For directions that do not, the model data has been computed in the
      // substeps now and is waiting in the tailing MultiResultStep of each
      // substep chain. Move the model data from there to the input buffers.
      if (auto s = dynamic_cast<IDGPredict*>(GetSteps()[dir].get())) {
        GetPredictTimer().start();
        s->flush();
        GetPredictTimer().stop();
      }
      for (size_t i = 0; i < result_steps_[dir]->size(); ++i) {
        // In the MultiResultStep, DPBuffers are stored flattened (1D vector) as
        // compared to the target shape of the input buffers (vector of
        // vectors):
        const size_t sol_int = i / GetRequestedSolutionInterval();
        const size_t timestep = i % GetRequestedSolutionInterval();
        input_buffers_[sol_int][timestep]->MoveData(
            *result_steps_[dir]->get()[i], "", GetDirectionNames()[dir]);
      }
    }
  }

  std::vector<ddecal::SolverBase*> solvers = GetSolver().ConstraintSolvers();
  const size_t n_channel_blocks = channel_block_frequencies_.size();
  const size_t n_antennas = getInfoOut().antennaUsed().size();

  // DDECal requires the unweighted model model when the model is subtracted
  // after calibration. Since the model data can be large, memory allocation
  // for this optional feature is done conditionally.
  const bool keep_model_data = GetSettings().only_predict ||
                               GetSettings().subtract ||
                               GetSettings().keep_model_data;

  for (size_t i = 0; i < input_buffers_.size(); ++i) {
    const size_t solution_index = first_solution_index_ + i;

    // Keep the original size of itsInputBuffers[i] in case it is temporaryly
    // padded with empty buffers.
    const size_t original_size = input_buffers_[i].size();

    // To learn how this condition could be met see AST-1589.
    if (solution_index >= GetSolutions().size()) {
      throw std::runtime_error(
          "The number of computed time slots is smaller than "
          "the actual number of time intervals. Most likely, "
          "this is a consequence of irregular time intervals.");
    }

    ddecal::SolverBase::SolveResult solveResult;
    if (!GetSettings().only_predict) {
#ifdef HAVE_CALIBRATION_AGGREGATION
      std::vector<bool> rejected_channels;
#endif
      if (GetSettings().min_vis_ratio > 0.0) {
#ifdef HAVE_CALIBRATION_AGGREGATION
        rejected_channels = CheckMinimumVisibilities(i);
#else
        CheckMinimumVisibilities(i);
#endif
      }

      for (ddecal::SolverBase* solver : solvers) {
        for (const std::unique_ptr<ddecal::Constraint>& constraint :
             solver->GetConstraints()) {
          constraint->SetWeights(weights_per_antenna_);
        }
      }

      aocommon::Logger::Debug
          << "Initializing DDECal solver for current calibration interval.\n";

      // The mean time of the solution interval, before any padding below
      double interval_time = 0.0;
      for (const std::unique_ptr<DPBuffer>& buffer : input_buffers_[i]) {
        interval_time += buffer->GetTime();
      }
      interval_time /= input_buffers_[i].size();

      // If the input buffers are not filled up to the requested solution
      // interval, fill them with padding buffers. This padding is used by the
      // solver algorithms, and they are removed once the solver execution in
      // completed, so they are not passed to the next steps.
      // The padding buffers are filled with the data of the first buffer, but
      // they have all the data invalidated by setting all the flags to true.
      while (input_buffers_[i].size() < GetRequestedSolutionInterval()) {
        std::unique_ptr<DPBuffer> padding_buffer = std::make_unique<DPBuffer>();
        const common::Fields fields =
            kDataField | kFlagsField | kWeightsField | kUvwField;
        padding_buffer->Copy(*input_buffers_[i][0], fields, true);
        padding_buffer->GetFlags().fill(true);
        input_buffers_[i].push_back(std::move(padding_buffer));
      }

      const bool linear_mode =
          GetSettings().solver_algorithm == ddecal::SolverAlgorithm::kLowRank;

      // With aggregation enabled, the weighted model data of the whole interval
      // is folded into one reduced system per (baseline, frequency) before the
      // solve. DDECal's per-antenna accumulation of the reduced data reproduces
      // the unreduced normal equations, so the solver still returns the usual
      // per-antenna solutions, but the row extent no longer scales with the
      // solution interval.
      const bool aggregated = GetSettings().aggregate;
      std::vector<base::DPBuffer> weighted_buffers;
#ifdef HAVE_CALIBRATION_AGGREGATION
      std::vector<base::DPBuffer> reduced_buffers;
      if (aggregated) {
        reduced_buffers = FinalizeAggregation(i, rejected_channels);
      } else
#endif
      {
        weighted_buffers.resize(input_buffers_[i].size());
        ddecal::AssignAndWeight(input_buffers_[i], GetDirectionNames(),
                                weighted_buffers, keep_model_data, linear_mode);
      }

      // Exactly one of the two vectors above was filled, so the solve data can
      // be built from whichever applies. Settling that here leaves the three
      // solver_data_use branches below differing only in their type.
#ifdef HAVE_CALIBRATION_AGGREGATION
      std::vector<base::DPBuffer>& solve_buffers =
          aggregated ? reduced_buffers : weighted_buffers;
#else
      std::vector<base::DPBuffer>& solve_buffers = weighted_buffers;
#endif

      InitializeSolutions(i, interval_time);

      GetSolveTimer().start();

      switch (GetSettings().solver_data_use) {
        case ddecal::SolverDataUse::kSingle: {
          const ddecal::UniSolveData solve_data(
              std::move(solve_buffers), GetDirectionNames(), n_channel_blocks,
              n_antennas, GetSettings().sub_solutions_per_direction, antennas1_,
              antennas2_);
          if (GetSettings().model_weighted_constraints) {
            GetSolver().SetDdConstraintWeights(solve_data.GetSolutionWeights());
          }
          aocommon::Logger::Debug
              << "Running DDECal " << (aggregated ? "aggregated " : "")
              << "single-visibility solver for current calibration "
                 "interval.\n";
          solveResult = GetSolver().Solve(
              solve_data, GetSolutions()[solution_index], interval_time);
        } break;
        case ddecal::SolverDataUse::kDual: {
          const ddecal::DuoSolveData solve_data(
              std::move(solve_buffers), GetDirectionNames(), n_channel_blocks,
              n_antennas, GetSettings().sub_solutions_per_direction, antennas1_,
              antennas2_);
          if (GetSettings().model_weighted_constraints) {
            GetSolver().SetDdConstraintWeights(solve_data.GetSolutionWeights());
          }
          aocommon::Logger::Debug
              << "Running DDECal " << (aggregated ? "aggregated " : "")
              << "dual-visibility solver for current calibration "
                 "interval.\n";
          solveResult = GetSolver().Solve(
              solve_data, GetSolutions()[solution_index], interval_time);
        } break;
        case ddecal::SolverDataUse::kFull: {
          const ddecal::FullSolveData solve_data(
              std::move(solve_buffers), GetDirectionNames(), n_channel_blocks,
              n_antennas, GetSettings().sub_solutions_per_direction, antennas1_,
              antennas2_);
          if (GetSettings().model_weighted_constraints) {
            GetSolver().SetDdConstraintWeights(solve_data.GetSolutionWeights());
          }
          aocommon::Logger::Debug << "Running DDECal "
                                  << (aggregated ? "aggregated " : "")
                                  << "solver for current calibration "
                                     "interval.\n";
          solveResult = GetSolver().Solve(
              solve_data, GetSolutions()[solution_index], interval_time);
        } break;
      }

      GetSolveTimer().stop();

      n_iterations_[solution_index] = solveResult.iterations;
      n_approximating_iterations_[solution_index] =
          solveResult.constraint_iterations;
    }

    // Restoring itsInputBuffers[i] to its original size to remove any padding
    // that may have been added.
    input_buffers_[i].resize(original_size);

    if (GetSettings().only_predict) {
      if (!GetSettings().keep_model_data) SumModels(i);
    } else if (GetSettings().subtract || GetSettings().keep_model_data) {
      CorrectAndSubtractModels(i);
    }

    // Check for nonconvergence and flag if desired. Unconverged solutions are
    // identified by the number of iterations being one more than the max
    // allowed number
    if (solveResult.iterations > GetSolver().GetMaxIterations() &&
        GetSettings().flag_unconverged) {
      for (auto& constraint_results : solveResult.results) {
        for (auto& result : constraint_results) {
          if (GetSettings().flag_diverged_only) {
            // Set weights with negative values (indicating unconverged
            // solutions that diverged) to zero (all other unconverged
            // solutions remain unflagged)
            for (double& weight : result.weights) {
              if (weight < 0.) weight = 0.;
            }
          } else {
            // Set all weights to zero
            result.weights.assign(result.weights.size(), 0.);
          }
        }
      }
    } else {
      // Set any negative weights (indicating unconverged solutions that
      // diverged) to one (all other unconverged solutions are unflagged
      // already)
      for (auto& constraint_results : solveResult.results) {
        for (auto& result : constraint_results) {
          for (double& weight : result.weights) {
            if (weight < 0.0) weight = 1.0;
          }
        }
      }
    }

    // Store constraint solutions if any constraint has a non-empty result
    bool someConstraintHasResult = false;
    for (const auto& constraint_results : solveResult.results) {
      if (!constraint_results.empty()) {
        someConstraintHasResult = true;
        break;
      }
    }
    if (someConstraintHasResult) {
      GetConstraintSolutions()[solution_index] = solveResult.results;
    }

    // Store calibration solution for later calibration application steps.
    if (store_solution_in_buffer_) {
      const size_t n_antennas = getInfoOut().antennaUsed().size();
      const size_t n_polarizations = GetSolver().NSolutionPolarizations();
      input_buffers_[i].front()->SetSolution(GetSolutions()[solution_index],
                                             n_antennas, n_polarizations,
                                             GetDirectionNames());
    }
  }

  GetTimer().stop();

  {
    for (size_t sol_int = 0; sol_int < input_buffers_.size(); ++sol_int) {
      for (size_t timestep = 0; timestep < input_buffers_[sol_int].size();
           ++timestep) {
        if (original_flags_.size() > 0) {
          // Restore original flags, if the UVWFlagger or flagChannelBlock ran.
          input_buffers_[sol_int][timestep]->GetFlags() =
              xt::view(original_flags_, sol_int, timestep, xt::all(), xt::all(),
                       xt::all());
        }
        // Push data (possibly changed) to next step
        getNextStep()->process(std::move(input_buffers_[sol_int][timestep]));
      }
    }
  }

  // Close the section that was opened by StepProcessingStart() in process().
  // This must happen exactly once per input buffer, i.e. after all buffers have
  // been handed to the next step.
  StepProcessingEnd();

  GetTimer().start();
}

#ifdef HAVE_CALIBRATION_AGGREGATION
std::vector<base::DPBuffer> DdeCal::FinalizeAggregation(
    size_t interval, const std::vector<bool>& rejected_channels) {
  aggregation_finalization_timer_.start();
  std::vector<base::DPBuffer> reduced_buffers =
      aggregators_[interval]->Finish(rejected_channels);
  aggregation_finalization_timer_.stop();

  const ddecal::SolveDataAggregator::FinishTimings& finish_timings =
      aggregators_[interval]->last_finish_timings();
  aggregation_identity_seconds_ += finish_timings.identity;
  aggregation_square_root_seconds_ += finish_timings.square_root;
  aggregation_apply_seconds_ += finish_timings.apply;
  aggregation_check_seconds_ += finish_timings.check;
  aggregation_copy_seconds_ += finish_timings.copy;
  // The aggregators are cleared before timings are shown, so capture the
  // reduced-system shape here.
  aggregation_n_batches_ = aggregators_[interval]->n_batches();
  aggregation_linear_size_ = aggregators_[interval]->linear_size();

  aggregators_[interval].reset();

  return reduced_buffers;
}

void DdeCal::FoldInputBuffers() {
  size_t n_inputs = 0;
  // Counts how many time steps have to be folded. This assumes that
  // interval could be more then one timestep which is currently not the case
  for (const auto& interval : input_buffers_) n_inputs += interval.size();
  while (next_aggregate_result_ < n_inputs) {
    const size_t index = next_aggregate_result_;

    for (size_t direction = 0; direction < GetSteps().size(); ++direction) {
      if (GetSteps()[direction] && result_steps_[direction]->size() <= index)
        return;
    }
    const size_t interval =
        index / GetRequestedSolutionInterval();  // only one currently
    const size_t timestep = index % GetRequestedSolutionInterval();
    base::DPBuffer& input = *input_buffers_[interval][timestep];
    for (size_t direction = 0; direction < GetSteps().size(); ++direction) {
      if (!GetSteps()[direction]) continue;
      std::unique_ptr<DPBuffer>& result =
          result_steps_[direction]->get()[index];
      if (!result || result->GetTime() != input.GetTime()) {
        throw std::runtime_error("DDECal received out-of-order model results.");
      }
      input.MoveData(*result, "", GetDirectionNames()[direction]);
      result.reset();
    }
    if (aggregators_.size() <= interval) {
      aggregators_.push_back(std::make_unique<ddecal::SolveDataAggregator>(
          GetDirectionNames(), antennas1_.size(),
          GetSettings().sub_solutions_per_direction,
          GetSettings().solver_data_use, getInfoOut().nchan()));
    }

    // Weight and add to the aggregation buffer. The weighting is timed on its
    // own; the accumulation timer in doPrepare() covers the whole fold.
    aggregation_weighting_timer_.start();
    ddecal::AssignAndWeight(input, GetDirectionNames(),
                            weighted_aggregate_buffer_,
                            GetSettings().keep_model_data, false);
    aggregation_weighting_timer_.stop();
    aggregators_[interval]->AddTimeSample(weighted_aggregate_buffer_);
    ++next_aggregate_result_;
  }
}
#endif

bool DdeCal::process(std::unique_ptr<DPBuffer> bufin) {
  StepProcessingStart();
  GetTimer().start();

  // TODO(AST-1241): Handle these dependencies using Fields.
  // Check bufin that input data for expected directions are there.
  // Additional directions might be added by processes such as IDG (not in
  // bufin)
  for (const std::string& name : model_direction_names_) {
    if (!bufin->HasData(name)) {
      throw std::runtime_error("DDECal '" + GetSettings().name +
                               "' did not receive model data named '" + name +
                               "'.");
    }
    assert(bufin->GetData(name).shape() == bufin->GetData().shape());
  }

  // Create a new solution interval if needed
  if (input_buffers_.empty() ||
      input_buffers_.back().size() == GetRequestedSolutionInterval()) {
    input_buffers_.emplace_back();
  }

  input_buffers_.back().push_back(std::move(bufin));
  DoPrepare();

  if (input_buffers_.size() == n_solution_intervals_ &&
      input_buffers_.back().size() == GetRequestedSolutionInterval()) {
    DoSolve();

    // Clean up, prepare for next iteration
    first_solution_index_ += input_buffers_.size();
    visibilities_in_interval_.assign(visibilities_in_interval_.size(),
                                     std::pair<size_t, size_t>(0, 0));
    weights_per_antenna_.assign(weights_per_antenna_.size(), 0.0);

    for (std::shared_ptr<MultiResultStep>& result_step : result_steps_) {
      if (result_step) result_step->clear();
    }
#ifdef HAVE_CALIBRATION_AGGREGATION
    aggregators_.clear();
    next_aggregate_result_ = 0;
#endif
    input_buffers_.clear();
  } else {
    StepProcessingEnd();
  }

  GetTimer().stop();

  return false;
}

void DdeCal::DoPrepare() {
  // When UVW flagging is enabled, this input buffer is passed through the
  // UVWFlagger by moving it to itsUVWFlagStep and then extracting it again
  // from itsDataResultStep. itsInputBuffers then holds the updated buffer.
  std::unique_ptr<DPBuffer>& input_buffer = input_buffers_.back().back();

  if (original_flags_.size() > 0) {
    // Save the original flags, so DDECal can restore any flags changed by the
    // UVWFlagger/flagChannelBlock before passing the buffer to the next step.
    const size_t solution_interval_index = input_buffers_.size() - 1;
    const size_t step_in_solution_interval = input_buffers_.back().size() - 1;
    xt::view(original_flags_, solution_interval_index,
             step_in_solution_interval, xt::all(), xt::all(), xt::all()) =
        input_buffer->GetFlags();
  }

  if (!uvw_flag_step_.isDegenerate()) {
    uvw_flag_step_.process(std::move(input_buffer));
    input_buffer = data_result_step_->take();
  }

  GetPredictTimer().start();
  aocommon::Logger::Debug
      << "Acquiring one timestep of model data for DDECal.\n";

  // TODO: make some parameters configurable.
  const size_t n_threads =
      schaapcommon::ThreadPool::GetInstance().NThreads() * 2;

  if (GetSteps().size() >= n_threads) {
    n_outer_threads = n_threads;
    n_inner_threads = 1;
  } else {
    n_outer_threads = std::max<size_t>(1, GetSteps().size() / 2);
    n_inner_threads = std::max<size_t>(
        1, std::ceil(static_cast<double>(n_threads) / n_outer_threads));
  }

  for (const std::shared_ptr<ModelDataStep>& step : GetSteps()) {
    if (auto* predict = dynamic_cast<Predict*>(step.get());
        predict && predict->UsesFastPredict()) {
      predict->SetNumThreads(n_inner_threads);

      if (!use_serial_predict_loop) {
        use_serial_predict_loop = true;
      }
    }
  }
  schaapcommon::RecursiveFor recursive_for;
#if defined(USE_FAST_PREDICT) && defined(HAVE_GPU_SUPPORT)
  common::FastPredictBatcher::Scope prediction_batch(multi_predict_.get());
#endif
  if (use_serial_predict_loop) {
    std::atomic<size_t> next_direction{0};
    const size_t n_workers = std::min(n_outer_threads, GetSteps().size());
    recursive_for.Run(0, n_workers, [&](size_t) {
      while (true) {
        const size_t direction =
            next_direction.fetch_add(1, std::memory_order_relaxed);
        if (direction >= GetSteps().size()) break;

        if (GetSteps()[direction]) {
          const bool is_column_reader =
              dynamic_cast<MsColumnReader*>(GetSteps()[direction].get());

          if (!is_column_reader)
            GetSteps()[direction]->process(std::make_unique<DPBuffer>(
                *input_buffer, required_fields_[direction]));
        }
      }
    });
  } else {
    recursive_for.Run(0, GetSteps().size(), [&](size_t direction) {
      if (GetSteps()[direction]) {  // When reusing model data, there is no
                                    // step.
        // Don't process column readers yet; they need to be run serially (see
        // further below)
        const bool is_column_reader =
            dynamic_cast<MsColumnReader*>(GetSteps()[direction].get());
        if (!is_column_reader)
          GetSteps()[direction]->process(std::make_unique<DPBuffer>(
              *input_buffer, required_fields_[direction]));
      }
    });
  }
  // Call column readers serially, since CasaCore does not support reading
  // multiple columns in parallel.
  for (size_t direction = 0; direction != GetSteps().size(); ++direction) {
    if (GetSteps()[direction] &&
        dynamic_cast<MsColumnReader*>(GetSteps()[direction].get())) {
      GetSteps()[direction]->process(std::make_unique<DPBuffer>(
          *input_buffer, required_fields_[direction]));
    }
  }

#if defined(USE_FAST_PREDICT) && defined(HAVE_GPU_SUPPORT)
  prediction_batch.Flush();
#endif

#ifdef HAVE_CALIBRATION_AGGREGATION
  if (GetSettings().aggregate) {
    aggregation_accumulation_timer_.start();
    FoldInputBuffers();
    aggregation_accumulation_timer_.stop();
  }
#endif

  // Handle weights and flags
  const size_t nBl = getInfoOut().nbaselines();
  const size_t nCh = getInfoOut().nchan();
  const size_t nCr = 4;

  size_t nchanblocks = channel_block_frequencies_.size();

  for (size_t bl = 0; bl < nBl; ++bl) {
    size_t chanblock = 0;
    size_t ant1 = getInfoOut().antennaMap()[getInfoOut().getAnt1()[bl]];
    size_t ant2 = getInfoOut().antennaMap()[getInfoOut().getAnt2()[bl]];
    for (size_t ch = 0; ch < nCh; ++ch) {
      if (ch == channel_block_start_[chanblock + 1]) {
        chanblock++;
      }
      for (size_t cr = 0; cr < nCr; ++cr) {
        // Add this weight to both involved antennas
        const double weight = input_buffer->GetWeights()(bl, ch, cr) *
                              !input_buffer->GetFlags()(bl, ch, cr);
        weights_per_antenna_[ant1 * nchanblocks + chanblock] += weight;
        weights_per_antenna_[ant2 * nchanblocks + chanblock] += weight;

        visibilities_in_interval_[chanblock].first +=
            (weight > 0);                               // unflagged nr of vis
        visibilities_in_interval_[chanblock].second++;  // total nr of vis
      }
    }
  }

  const double weightFactor =
      1. / (nCh * (getInfoOut().antennaUsed().size() - 1) * nCr *
            GetRequestedSolutionInterval());
  for (double& weight : weights_per_antenna_) {
    weight *= weightFactor;
  }

  GetPredictTimer().stop();
}

void DdeCal::finish() {
  GetTimer().start();

  if (!input_buffers_.empty()) {
    DoSolve();
  }

  if (!GetSettings().only_predict && GetSolutionWriter()) WriteSolutions();

  input_buffers_.clear();
  GetTimer().stop();

  // Let the next steps finish.
  getNextStep()->finish();
}

namespace {
aocommon::MC2x2 ApplyFullJonesSolution(
    const std::vector<std::complex<double>>& solutions, size_t solution_index1,
    size_t solution_index2, const std::complex<float>* model_data) {
  const aocommon::MC2x2 solution1(&solutions[solution_index1 * 4]);
  const aocommon::MC2x2 solution2(&solutions[solution_index2 * 4]);
  return solution1.Multiply(aocommon::MC2x2(model_data))
      .MultiplyHerm(solution2);
}

aocommon::MC2x2 ApplyDiagonalSolution(
    const std::vector<std::complex<double>>& solutions, size_t solution_index1,
    size_t solution_index2, const std::complex<float>* model_data) {
  const aocommon::MC2x2Diag solution1(&solutions[solution_index1 * 2]);
  const aocommon::MC2x2Diag solution2(&solutions[solution_index2 * 2]);
  return solution1 * aocommon::MC2x2(model_data) * solution2.HermTranspose();
}

aocommon::MC2x2 ApplyScalarSolution(
    const std::vector<std::complex<double>>& solutions, size_t solution_index1,
    size_t solution_index2, const std::complex<float>* model_data) {
  const std::complex<double> solution_factor =
      solutions[solution_index1] * std::conj(solutions[solution_index2]);
  return aocommon::MC2x2(model_data) * solution_factor;
}
}  // namespace

void DdeCal::ApplySolutionAndSubtract(
    DPBuffer& buffer, size_t baseline, size_t channel,
    const std::vector<std::complex<double>>& solutions) const {
  const size_t antenna1 = getInfoOut().getAnt1()[baseline];
  const size_t antenna2 = getInfoOut().getAnt2()[baseline];
  const size_t n_directions = GetDirectionNames().size();

  aocommon::MC2x2 sum_over_directions = aocommon::MC2x2::Zero();

  for (size_t direction = 0; direction != n_directions; ++direction) {
    const size_t solution_index1 = antenna1 * n_directions + direction;
    const size_t solution_index2 = antenna2 * n_directions + direction;

    std::complex<float>* model_data =
        &buffer.GetData(GetDirectionNames()[direction])(baseline, channel, 0);

    aocommon::MC2x2 corrected_model_data;
    if (GetSolver()->NSolutionPolarizations() == 4) {
      corrected_model_data = ApplyFullJonesSolution(
          solutions, solution_index1, solution_index2, model_data);
    } else if (GetSolver()->NSolutionPolarizations() == 2) {
      corrected_model_data = ApplyDiagonalSolution(solutions, solution_index1,
                                                   solution_index2, model_data);
    } else {
      assert(GetSolver()->NSolutionPolarizations() == 1);
      corrected_model_data = ApplyScalarSolution(solutions, solution_index1,
                                                 solution_index2, model_data);
    }

    // Always update sum_over_directions since 'if (itsSettings.subtract)'
    // is probably more expensive than adding 8 aligned doubles.
    sum_over_directions += corrected_model_data;

    if (GetSettings().keep_model_data) {
      corrected_model_data.AssignTo(model_data);
    }
  }

  if (GetSettings().subtract) {
    for (size_t correlation = 0; correlation < 4; ++correlation) {
      buffer.GetData()(baseline, channel, correlation) -=
          sum_over_directions.Get(correlation);
    }
  }
}

void DdeCal::CorrectAndSubtractModels(size_t buffer_index) {
  // The original unweighted data and model data are still in the solution
  // interval. Here we apply the solutions to all the model data directions and
  // subtract them from the data if the "subtract" setting is true.

  const size_t n_solutions = GetSettings().GetNSolutions();
  if (n_solutions != GetSettings().sub_solutions_per_direction.size()) {
    throw std::runtime_error(
        "Model correction is not implemented for DDECal with direction "
        "dependent solution intervals");
  }

  const size_t solution_index = first_solution_index_ + buffer_index;
  assert(solution_index < GetSolutions().size());
  std::vector<std::vector<std::complex<double>>>& solutions =
      GetSolutions()[solution_index];

  assert(buffer_index < input_buffers_.size());
  const std::vector<std::unique_ptr<DPBuffer>>& solution_interval =
      input_buffers_[buffer_index];

  schaapcommon::StaticFor<size_t> loop;
  loop.Run(0, solution_interval.size(),
           [&](size_t time_start, size_t time_end) {
             for (size_t time = time_start; time < time_end; ++time) {
               DPBuffer& data_buffer = *solution_interval[time];
               for (size_t baseline = 0; baseline < getInfoOut().nbaselines();
                    ++baseline) {
                 size_t chanblock = 0;

                 for (size_t channel = 0; channel < getInfoOut().nchan();
                      ++channel) {
                   if (channel == channel_block_start_[chanblock + 1]) {
                     ++chanblock;
                   }

                   ApplySolutionAndSubtract(data_buffer, baseline, channel,
                                            solutions[chanblock]);
                 }
               }
               if (!GetSettings().keep_model_data) {
                 for (const std::string& name : GetDirectionNames()) {
                   data_buffer.RemoveData(name);
                 }
               }
             }
           });
}

void DdeCal::SumModels(size_t buffer_index) {
  assert(buffer_index < input_buffers_.size());

  std::vector<std::unique_ptr<DPBuffer>>& solution_interval =
      input_buffers_[buffer_index];

  for (std::unique_ptr<DPBuffer>& data_buffer : solution_interval) {
    for (auto name_iterator = GetDirectionNames().begin();
         name_iterator != GetDirectionNames().end(); ++name_iterator) {
      if (GetDirectionNames().begin() == name_iterator) {
        data_buffer->GetData().assign(data_buffer->GetData(*name_iterator));
      } else {
        data_buffer->GetData() += data_buffer->GetData(*name_iterator);
      }
      data_buffer->RemoveData(*name_iterator);
    }
  }
}

}  // namespace dp3::steps
