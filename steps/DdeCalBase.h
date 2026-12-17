// Copyright (C) 2026 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef DP3_STEPS_DDECALBASE_H_
#define DP3_STEPS_DDECALBASE_H_

#include "common/Timer.h"
#include "ddecal/InitialSolutions.h"
#include "ddecal/Settings.h"
#include "ddecal/SolutionWriter.h"
#include "ddecal/gain_solvers/SolverBase.h"
#include "steps/Step.h"

namespace dp3::steps {

/** @brief baseclass for Direction Dependent gain calibrations */
class DdeCalBase : public Step {
 public:
  DdeCalBase(const common::ParameterSet &parset, const std::string &prefix);
  common::Fields getProvidedFields() const override {
    return (settings_.subtract ||
            (settings_.only_predict && !settings_.keep_model_data))
               ? kDataField
               : common::Fields();
  }
  void showTimings(std::ostream &os, double duration) const override;

 protected:
  virtual void InitializeModelReuse();
  virtual void WriteSolutions();

  virtual std::vector<double> GetChannelBlockFrequencies() const = 0;

  ddecal::Settings &GetSettings();
  const ddecal::Settings &GetSettings() const;
  size_t GetRequestedSolutionInterval() const;
  void SetRequestedSolutionInterval(size_t requested_solution_interval);
  std::vector<std::vector<std::vector<std::complex<double>>>> &GetSolutions();
  const std::vector<std::vector<std::vector<std::complex<double>>>>
      &GetSolutions() const;
  ddecal::InitialSolutions &GetInitialSolutions() const;
  ddecal::InitialSolutions &GetInitialSolutions();
  std::vector<std::vector<std::vector<ddecal::ConstraintResult>>>
      &GetConstraintSolutions();
  const std::vector<std::vector<std::vector<ddecal::ConstraintResult>>>
      &GetConstraintSolutions() const;
  std::unique_ptr<ddecal::SolutionWriter> &GetSolutionWriter();
  void SetSolutionWriter(
      std::unique_ptr<ddecal::SolutionWriter> solution_writer);
  ddecal::SolutionWriter *GetSolutionWriter() const;
  std::vector<std::string> &GetDirectionNames();
  const std::vector<std::string> &GetDirectionNames() const;
  std::vector<std::vector<std::string>> &GetPatchesPerDirection();
  const std::vector<std::vector<std::string>> &GetPatchesPerDirection() const;
  std::vector<base::Direction> &GetSourceDirections();
  const std::vector<base::Direction> &GetSourceDirections() const;
  std::vector<std::shared_ptr<ModelDataStep>> &GetSteps();
  const std::vector<std::shared_ptr<ModelDataStep>> &GetSteps() const;
  void SetSolver(std::unique_ptr<ddecal::SolverBase> solver) {
    solver_ = std::move(solver);
  }
  ddecal::SolverBase &GetSolver() { return *solver_; }
  ddecal::SolverBase *GetSolver() const { return solver_.get(); }
  common::NSTimer &GetTimer();
  const common::NSTimer &GetTimer() const;
  common::NSTimer &GetSolveTimer();
  const common::NSTimer &GetSolveTimer() const;
  common::NSTimer &GetPredictTimer();
  const common::NSTimer &GetPredictTimer() const;
  common::NSTimer &GetWriteTimer();
  const common::NSTimer &GetWriteTimer() const;

 private:
  ddecal::Settings settings_;

  /**
   * Number of timeslots to store per solution interval as requested
   * by the user in the parset.
   */
  size_t requested_solution_interval_;

  ddecal::InitialSolutions initial_solutions_;

  /**
   * For each time, for each channel block, a vector of size nAntennas *
   * SolverBase::NSolutions() * nPolarizations, with nPolarizations changing
   * fastest.
   */
  std::vector<std::vector<std::vector<std::complex<double>>>> solutions_;
  /**
   * For each time, for each constraint, a vector of results (e.g. tec and
   * phase)
   */
  std::vector<std::vector<std::vector<ddecal::ConstraintResult>>>
      constraint_solutions_;
  std::unique_ptr<ddecal::SolutionWriter> solution_writer_;

  /**
   * DDECal:
   * For each direction, the name for the model data in DPBuffer.
   *
   * BdaDDECal:
   * For each direction, the name for the model data in BdaBuffer.
   * First, there's an element for each sub-step chain.
   * Then, there's an element for each reused model data buffer.
   */
  std::vector<std::string> direction_names_;
  /** For each direction, a list of patch names. */
  std::vector<std::vector<std::string>> patches_per_direction_;
  /** Maps direction indices to the cluster central direction. */
  std::vector<base::Direction> source_directions_;
  /**
   * DDECal:
   * For each direction, the first step in the chain that computes the model.
   * When reusing model data, the step for that direction is empty/null.
   *
   * BdaDDECal:
   * The first step of each sub-step chain.
   * There's a sub-step chain for each direction that does not reuse model data.
   */
  std::vector<std::shared_ptr<ModelDataStep>> steps_;

  std::unique_ptr<ddecal::SolverBase> solver_;

  common::NSTimer timer_;
  common::NSTimer predict_timer_;
  common::NSTimer solve_timer_;
  common::NSTimer write_timer_;
};

}  // namespace dp3::steps

#endif  // DP3_STEPS_DDECALBASE_H_