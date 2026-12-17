#include "DdeCalBase.h"

#include "base/FlagCounter.h"

#include <base/Version.h>

namespace dp3::steps {

DdeCalBase::DdeCalBase(const common::ParameterSet& parset,
                       const std::string& prefix)
    : settings_(parset, prefix),
      requested_solution_interval_(settings_.solution_interval),
      initial_solutions_(parset, prefix) {}

void DdeCalBase::showTimings(std::ostream& os, double duration) const {
  const double total_time = timer_.getElapsed();
  os << "  ";
  base::FlagCounter::showPerc1(os, timer_.getElapsed(), duration);
  os << getStepName() << "\n";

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
}

void DdeCalBase::InitializeModelReuse() {
  const std::vector<std::pair<std::string, std::string>> reused_directions =
      settings_.GetReusedDirections(getInfoIn().GetDirections());

  for (const auto& [name, name_without_prefix] : reused_directions) {
    // Keep using the original name with prefix in BdaBuffers.
    direction_names_.emplace_back(name);

    // For the patches, use the name without prefix
    patches_per_direction_.emplace_back(1, name_without_prefix);
  }
}

void DdeCalBase::WriteSolutions() {
  write_timer_.start();

  // Create antenna info for H5Parm, used antennas only.
  std::vector<std::string> used_antenna_names;
  used_antenna_names.reserve(getInfoOut().antennaUsed().size());
  for (size_t used_antenna : getInfoOut().antennaUsed()) {
    used_antenna_names.emplace_back(getInfoOut().antennaNames()[used_antenna]);
  }

  auto t = getInfoOut().GetUsedAntennaNames();

  const std::string history = "CREATE by " + DP3Version::AsString() + "\n" +
                              "step " + settings_.name + " in parset: \n" +
                              settings_.parset_string;

  solution_writer_->Write(
      solutions_, constraint_solutions_, getInfoOut().startTime(),
      getInfoOut().lastTime(), getInfoOut().timeInterval(),
      requested_solution_interval_, settings_.sub_solutions_per_direction,
      settings_.mode, used_antenna_names, source_directions_,
      patches_per_direction_, getInfoOut().chanFreqs(),
      GetChannelBlockFrequencies(), history);

  write_timer_.stop();
}

ddecal::Settings& DdeCalBase::GetSettings() { return settings_; }
const ddecal::Settings& DdeCalBase::GetSettings() const { return settings_; }

size_t DdeCalBase::GetRequestedSolutionInterval() const {
  return requested_solution_interval_;
}
void DdeCalBase::SetRequestedSolutionInterval(
    const size_t requested_solution_interval) {
  requested_solution_interval_ = requested_solution_interval;
}

std::vector<std::vector<std::vector<std::complex<double>>>>&
DdeCalBase::GetSolutions() {
  return solutions_;
}
const std::vector<std::vector<std::vector<std::complex<double>>>>&
DdeCalBase::GetSolutions() const {
  return solutions_;
}

ddecal::InitialSolutions& DdeCalBase::GetInitialSolutions() const {
  return const_cast<ddecal::InitialSolutions&>(initial_solutions_);
}

ddecal::InitialSolutions& DdeCalBase::GetInitialSolutions() {
  return initial_solutions_;
}

std::vector<std::vector<std::vector<ddecal::ConstraintResult>>>&
DdeCalBase::GetConstraintSolutions() {
  return constraint_solutions_;
}
const std::vector<std::vector<std::vector<ddecal::ConstraintResult>>>&
DdeCalBase::GetConstraintSolutions() const {
  return constraint_solutions_;
}

void DdeCalBase::SetSolutionWriter(
    std::unique_ptr<ddecal::SolutionWriter> solution_writer) {
  solution_writer_ = std::move(solution_writer);
}

std::unique_ptr<ddecal::SolutionWriter>& DdeCalBase::GetSolutionWriter() {
  return solution_writer_;
}
ddecal::SolutionWriter* DdeCalBase::GetSolutionWriter() const {
  return solution_writer_.get();
}

std::vector<std::string>& DdeCalBase::GetDirectionNames() {
  return direction_names_;
}
const std::vector<std::string>& DdeCalBase::GetDirectionNames() const {
  return direction_names_;
}

std::vector<std::vector<std::string>>& DdeCalBase::GetPatchesPerDirection() {
  return patches_per_direction_;
}
const std::vector<std::vector<std::string>>&
DdeCalBase::GetPatchesPerDirection() const {
  return patches_per_direction_;
}

std::vector<base::Direction>& DdeCalBase::GetSourceDirections() {
  return source_directions_;
}
const std::vector<base::Direction>& DdeCalBase::GetSourceDirections() const {
  return source_directions_;
}

std::vector<std::shared_ptr<ModelDataStep>>& DdeCalBase::GetSteps() {
  return steps_;
}
const std::vector<std::shared_ptr<ModelDataStep>>& DdeCalBase::GetSteps()
    const {
  return steps_;
}

common::NSTimer& DdeCalBase::GetTimer() { return timer_; }
const common::NSTimer& DdeCalBase::GetTimer() const { return timer_; }

common::NSTimer& DdeCalBase::GetSolveTimer() { return solve_timer_; }
const common::NSTimer& DdeCalBase::GetSolveTimer() const {
  return solve_timer_;
}

common::NSTimer& DdeCalBase::GetPredictTimer() { return predict_timer_; }
const common::NSTimer& DdeCalBase::GetPredictTimer() const {
  return predict_timer_;
}

common::NSTimer& DdeCalBase::GetWriteTimer() { return write_timer_; }
const common::NSTimer& DdeCalBase::GetWriteTimer() const {
  return write_timer_;
}

}  // namespace dp3::steps