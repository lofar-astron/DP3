// OneApplyCal.h: DP3 step class to apply a calibration correction to the data
// Copyright (C) 2020 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

/// @file
/// @brief DP3 step class to apply a calibration correction to the data
/// @author Tammo Jan Dijkema

#ifndef DP3_STEPS_ONEAPPLYCAL_H_
#define DP3_STEPS_ONEAPPLYCAL_H_

#include <cstdint>
#include <memory>
#include <mutex>
#include <string>
#include <vector>

#include <casacore/casa/Arrays/Cube.h>
#include <casacore/casa/Arrays/ArrayMath.h>
#include <schaapcommon/h5parm/h5parm.h>
#include <schaapcommon/h5parm/jonesparameters.h>

#include "Step.h"
#include "base/DPBuffer.h"
#include "base/FlagCounter.h"
#include "common/SolutionTableCache.h"
#include "common/Timer.h"
#include "parmdb/ParmFacade.h"
#include "parmdb/ParmSet.h"
#include "parmdb/Parm.h"

namespace dp3::steps {

/// @brief DP3 step class to apply a calibration correction to the data

/// This class is a Step class applying calibration parameters to the data.
/// It only applies one correction.

class OneApplyCal : public Step {
 public:
  /// Construct the object.
  /// Parameters are obtained from the parset using the given prefix.
  /// @param input_type Type of the input data (regular or BDA). The step
  /// outputs the same type as it receives.
  OneApplyCal(const common::ParameterSet&, const std::string& prefix,
              const std::string& defaultPrefix, bool substep = false,
              std::string predictDirection = "",
              MsType input_type = MsType::kRegular);

  ~OneApplyCal() override;

  common::Fields getRequiredFields() const override {
    return kDataField | kWeightsField | kFlagsField;
  }

  common::Fields getProvidedFields() const override {
    common::Fields fields = kDataField | kFlagsField;
    if (itsUpdateWeights) fields |= kWeightsField;
    return fields;
  }

  /// Process the data.
  /// It keeps the data.
  /// When processed, it invokes the process function of the next step.
  bool process(std::unique_ptr<base::DPBuffer> buffer) override;

  /// Process the BDA data.
  /// It keeps the data.
  /// When processed, it invokes the process function of the next step.
  bool process(std::unique_ptr<base::BdaBuffer>) override;

  /// Finish the processing of this step and subsequent steps.
  void finish() override;

  /// Update the general info.
  void updateInfo(const base::DPInfo&) override;

  /// Show the step parameters.
  void show(std::ostream&) const override;

  /// Show the timings.
  void showTimings(std::ostream&, double duration) const override;

  std::string_view getStepName() const override { return "OneApplyCal"; }

  bool accepts(MsType dt) const override { return dt == ms_type_; }

  MsType outputs() const override { return ms_type_; }

  bool invert() { return itsInvert; }

  static std::mutex& GetHdf5Mutex() { return theirHDF5Mutex; }

  /// Replaces the solution tables of this step by the in-memory tables of
  /// @p cache, when the axes of the tables allow it. This does nothing when the
  /// step does not read solutions from an h5parm on disk.
  void UseSolutionTableCache(common::SolutionTableCache& cache);

 private:
  /// Read parameters from the associated parmdb and store them in
  /// itsJonesParameters
  void updateParmsParmDB(const double bufStartTime);

  /// Read the parmdb parameters on the time grid with cells of 'time_step'
  /// seconds between 'domain_start' and 'domain_end'. 'times' holds the
  /// centres of these cells.
  std::unique_ptr<schaapcommon::h5parm::JonesParameters>
  MakeJonesParametersParmDB(double domain_start, double domain_end,
                            double time_step, const std::vector<double>& times);

  /// Read and grid the H5Parm solutions for the given channel frequencies and
  /// times.
  std::unique_ptr<schaapcommon::h5parm::JonesParameters> MakeJonesParametersH5(
      const std::vector<double>& frequencies, const std::vector<double>& times,
      hsize_t direction_index);

  /// Determine the distinct channel layouts of the BDA input (see
  /// itsBdaLayoutFrequencies).
  void InitBdaChannelLayouts(const base::DPInfo& info);

  /// Read parameters from the associated h5 and store them in
  /// itsJonesParameters
  void updateParmsH5(const double bufStartTime, hsize_t direction_index,
                     const std::string& direction_name,
                     const std::vector<double>& times);

  /// If needed, show the flag counts.
  void showCounts(std::ostream&) const override;

  void initDataArrays();

  /// Check the number of polarizations in the h5parm
  unsigned int nPol(const schaapcommon::h5parm::SolTab& solution_table);

  // Check the number of polarizations in the parmdb
  unsigned int nPol(const std::string& parmName);

  std::vector<double> CalculateBufferTimes(double buffer_start_time,
                                           bool use_end);

  /// in the case of full Jones, amp and phase table need to be open
  void MakeSolutionTables(schaapcommon::h5parm::H5Parm& h5parm);

  std::string getDirectionPatch(const std::string& direction_name);

  void CorrectionLoop(dp3::base::DPBuffer& buffer,
                      const std::string& direction_name);

  /// Read and grid the solutions for window 'window' of
  /// itsTimeSlotsPerParmUpdate time slots (BDA path). Window w starts at time
  /// slot w * itsTimeSlotsPerParmUpdate, counted from the start of the data.
  /// The solutions are gridded on BdaWindowTimes(window).
  void UpdateParmsBda(std::size_t window);

  /// @return The start time (edge) of BDA window 'window'.
  double BdaWindowStart(std::size_t window) const;

  /// @return The times at which the solutions for BDA window 'window' are
  /// gridded. A BDA row that averages whole time slots is centred on either
  /// the edge or the middle of a time slot, so the grid has a step of half a
  /// time slot, starting at the window start. Element k is at
  /// BdaWindowStart(window) + k * 0.5 * timeInterval().
  std::vector<double> BdaWindowTimes(std::size_t window) const;

  void CheckParmDB();

  std::string itsName;
  std::string itsParmDBName;
  // itsParmDBOnDisk specifies the existence of a parmdb on disk. If this is
  // false, it means the solutions are instead stored in the DPBuffer, which can
  // be fetched with DPBuffer::GetSolutions.
  bool itsParmDBOnDisk;
  bool itsUseH5Parm;
  std::string itsSolSetName;
  std::shared_ptr<parmdb::ParmFacade> itsParmDB;
  std::string specified_correction_;
  size_t n_polarizations_in_sol_tab_ = 0;
  schaapcommon::h5parm::JonesParameters::MissingAntennaBehavior
      itsMissingAntennaBehavior;
  schaapcommon::h5parm::GainType itsCorrectType;
  bool itsInvert;
  schaapcommon::h5parm::JonesParameters::InterpolationType itsInterpolationType;
  unsigned int itsTimeSlotsPerParmUpdate;
  bool itsUpdateWeights;
  bool itsUseModelData;

  unsigned int itsCount;  ///< number of steps

  /// Expressions to search for in itsParmDB
  std::vector<casacore::String> itsParmExprs;

  /// itsJonesParameters contains the gridded parameters, first for all
  /// parameters (e.g. Gain:0:0 and Gain:1:1), next all antennas, next over freq
  /// * time as returned by ParmDB numparms, antennas, time x frequency
  std::map<std::string, std::unique_ptr<schaapcommon::h5parm::JonesParameters>>
      itsJonesParametersPerDirection;

  unsigned int itsTimeStep;  ///< time step within current chunk
  unsigned int itsNCorr;
  double itsLastTime;           ///< last time of current chunk
  ptrdiff_t itsBdaWindow = -1;  ///< Window the BDA Jones parameters are for.
  /// BDA: channel frequencies of each distinct channel layout. Baselines can
  /// have different numbers of channels, so gains are gridded per layout.
  std::vector<std::vector<double>> itsBdaLayoutFrequencies;
  /// BDA: index into itsBdaLayoutFrequencies for each baseline.
  std::vector<std::size_t> itsBdaBaselineLayout;
  /// BDA: gridded parameters per direction, then per channel layout.
  std::map<std::string,
           std::vector<std::unique_ptr<schaapcommon::h5parm::JonesParameters>>>
      itsBdaJonesParameters;
  base::FlagCounter itsFlagCounter;
  bool itsUseAP;  ///< use ampl/phase or real/imag
  hsize_t itsDirection;
  common::NSTimer itsTimer;
  std::vector<std::string> solution_table_names_;
  std::string direction_name_;

  // The solution tables that are applied. These are used in the constructor,
  // process(..) and methods called from process(..). They read from the h5parm
  // on disk, unless UseSolutionTableCache() replaced them by tables that are
  // kept in memory.
  std::vector<std::shared_ptr<schaapcommon::h5parm::SolTab>> solution_tables_;
  // Names of the tables in solution_tables_, in the same order.
  std::vector<std::string> opened_solution_table_names_;

  /// Prevents parallel access to HDF5, which is not thread-safe. Other steps
  /// that read H5Parm files use this mutex too.
  static std::mutex theirHDF5Mutex;

  /// Type of the input (and output) data.
  MsType ms_type_;
};

}  // namespace dp3::steps

#endif
