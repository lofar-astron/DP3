// OneApplyCal.cc: DP3 step class to apply a calibration correction to the data
// Copyright (C) 2020 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later
//
// @author Tammo Jan Dijkema

#include "OneApplyCal.h"

#include "ApplyCal.h"
#include "MsReader.h"

#include "base/DPBuffer.h"
#include "base/DPInfo.h"
#include "base/BdaBuffer.h"

#include "common/Epsilon.h"
#include "common/ParameterSet.h"
#include "common/StringTools.h"

#include <aocommon/logger.h>
#include <aocommon/matrix2x2.h>
#include <aocommon/matrix2x2diag.h>

#include <schaapcommon/threading/staticfor.h>

#include <casacore/casa/Arrays/ArrayMath.h>

#include <iostream>
#include <limits>
#include <algorithm>
#include <iomanip>
#include <cmath>
#include <mutex>
#include <numeric>

#include <boost/algorithm/string/case_conv.hpp>

using dp3::base::DPBuffer;
using dp3::base::DPInfo;
using schaapcommon::h5parm::GainType;
using schaapcommon::h5parm::JonesParameters;
using schaapcommon::h5parm::SolTab;

namespace dp3::steps {

// Initialize private static
std::mutex OneApplyCal::theirHDF5Mutex;

OneApplyCal::OneApplyCal(const common::ParameterSet& parset,
                         const std::string& prefix,
                         const std::string& defaultPrefix, bool substep,
                         std::string predictDirection, MsType input_type)
    : itsName(prefix),
      itsParmDBName(parset.isDefined(prefix + "parmdb")
                        ? parset.getString(prefix + "parmdb")
                        : parset.getString(defaultPrefix + "parmdb", "")),
      itsParmDBOnDisk(!itsParmDBName.empty()),
      itsUseH5Parm(itsParmDBName.find(".h5") != std::string::npos),
      itsSolSetName(parset.isDefined(prefix + "solset")
                        ? parset.getString(prefix + "solset")
                        : parset.getString(defaultPrefix + "solset", "")),
      itsTimeSlotsPerParmUpdate(
          parset.isDefined(prefix + "timeslotsperparmupdate")
              ? parset.getInt(prefix + "timeslotsperparmupdate")
              : parset.getInt(defaultPrefix + "timeslotsperparmupdate", 200)),
      itsUpdateWeights(
          parset.isDefined(prefix + "updateweights")
              ? parset.getBool(prefix + "updateweights")
              : parset.getBool(defaultPrefix + "updateweights", false)),
      itsUseModelData(parset.getBool(prefix + "usemodeldata", false)),
      itsCount(0),
      itsTimeStep(0),
      itsNCorr(0),
      itsLastTime(-1),
      itsUseAP(false),
      ms_type_(input_type) {
  if (itsTimeSlotsPerParmUpdate == 0) {
    throw std::runtime_error("timeslotsperparmupdate must be > 0");
  }

  direction_name_ =
      (parset.isDefined(prefix + "direction")
           ? parset.getString(prefix + "direction")
           : parset.getString(defaultPrefix + "direction", predictDirection));

  if (itsUseModelData) {
    if (itsParmDBName.empty()) {
      throw std::runtime_error(
          "When using applycal with modeldata, applycal.parmdb "
          "must have path to an H5 file.");
    }
    CheckParmDB();

    if (!direction_name_.empty()) {
      throw std::runtime_error(
          "When using applycal with modeldata, applycal.direction "
          "must be empty because the directions are read from "
          "the step buffers.");
    }
  }

  if (substep) {
    itsInvert = false;
  } else {
    itsInvert = (parset.isDefined(prefix + "invert")
                     ? parset.getBool(prefix + "invert")
                     : parset.getBool(defaultPrefix + "invert", true));
  }

  if (itsUseH5Parm) {
    const std::string interpolationStr =
        (parset.isDefined(prefix + "interpolation")
             ? parset.getString(prefix + "interpolation")
             : parset.getString(defaultPrefix + "interpolation", "nearest"));
    if (interpolationStr == "nearest") {
      itsInterpolationType = JonesParameters::InterpolationType::NEAREST;
    } else if (interpolationStr == "linear") {
      itsInterpolationType = JonesParameters::InterpolationType::LINEAR;
    } else {
      throw std::runtime_error("Unsupported interpolation mode: " +
                               interpolationStr);
    }

    const std::string missingAntennaBehaviorStr =
        (parset.isDefined(prefix + "missingantennabehavior")
             ? parset.getString(prefix + "missingantennabehavior")
             : parset.getString(defaultPrefix + "missingantennabehavior",
                                "error"));
    itsMissingAntennaBehavior = JonesParameters::StringToMissingAntennaBehavior(
        missingAntennaBehaviorStr);

    if (itsParmDBOnDisk) {
      // The correction is only relevant when the h5/parmdb is being read from
      // disk.
      specified_correction_ =
          (parset.isDefined(prefix + "correction")
               ? parset.getString(prefix + "correction")
               : parset.getString(defaultPrefix + "correction"));
      const std::vector<std::string> default_tables =
          (specified_correction_ == "fulljones")
              ? std::vector<std::string>{"amplitude000", "phase000"}
              : std::vector<std::string>{"amplitude000"};
      solution_table_names_ =
          parset.getStringVector(prefix + "soltab", default_tables);

      schaapcommon::h5parm::H5Parm h5parm(itsParmDBName, false, false,
                                          itsSolSetName);
      MakeSolutionTables(h5parm);

      if (specified_correction_ == "fulljones") {
        if (solution_table_names_.size() != 2)
          throw std::runtime_error(
              "The soltab parameter requires two soltabs for fulljones "
              "correction (amplitude and phase)");
        itsCorrectType = GainType::kFullJones;
        specified_correction_ =
            solution_table_names_[0] + ", " +
            solution_table_names_[1];  // this is only so that show()
                                       // shows these tables
      } else {
        if (solution_table_names_.size() != 1)
          throw std::runtime_error("The soltab parameter requires one soltab");
        itsCorrectType = JonesParameters::H5ParmTypeStringToGainType(
            solution_tables_[0]->GetType());
        if (itsCorrectType == GainType::kDiagonalPhase &&
            nPol(*solution_tables_[0]) == 1) {
          itsCorrectType = GainType::kScalarPhase;
        }
        if (itsCorrectType == GainType::kDiagonalAmplitude &&
            nPol(*solution_tables_[0]) == 1) {
          itsCorrectType = GainType::kScalarAmplitude;
        }
      }
      n_polarizations_in_sol_tab_ = nPol(*solution_tables_[0]);

      itsDirection = 0;
      if (!itsUseModelData && direction_name_.empty()) {
        if (solution_tables_[0]->HasAxis("dir") &&
            solution_tables_[0]->GetAxis("dir").size != 1)
          throw std::runtime_error(
              "If the soltab contains multiple directions, the direction to "
              "be applied in applycal should be specified");
        // If there is only one direction, silently assume it is the right one
      } else if (!direction_name_.empty() &&
                 solution_tables_[0]->HasAxis("dir") &&
                 solution_tables_[0]->GetAxis("dir").size > 1) {
        const std::optional<size_t> direction_index =
            common::GetH5DirectionIndex(
                solution_tables_[0]->GetStringAxis("dir"), direction_name_);
        if (!direction_index) {
          throw std::runtime_error("Can't find direction with name " +
                                   direction_name_ + " in h5 file");
        }
        itsDirection = *direction_index;
      }
    }
  } else {
    itsMissingAntennaBehavior = JonesParameters::MissingAntennaBehavior::kError;
    const std::string correctTypeStr = boost::to_lower_copy(
        parset.isDefined(prefix + "correction")
            ? parset.getString(prefix + "correction")
            : parset.getString(defaultPrefix + "correction", "gain"));
    // TODO this shouldn't be dependent on the H5 parm type, but use
    // more logical names (e.g. "diagonal" instead of "gain").
    itsCorrectType =
        JonesParameters::H5ParmTypeStringToGainType(correctTypeStr);
  }

  if (itsCorrectType == GainType::kFullJones && itsUpdateWeights) {
    if (!itsInvert)
      throw std::runtime_error(
          "Updating weights has not been implemented for invert=false and "
          "fulljones");
  }
}

void OneApplyCal::MakeSolutionTables(schaapcommon::h5parm::H5Parm& h5parm) {
  // This method must be called only once from the constructor
  // of this class. Accordingly, solution_tables_ must be empty.
  assert(solution_tables_.empty());
  if (solution_table_names_.size() == 2) {
    opened_solution_table_names_ = solution_table_names_;
  } else {
    opened_solution_table_names_ = {specified_correction_};
  }
  for (const std::string& name : opened_solution_table_names_) {
    solution_tables_.push_back(
        std::make_shared<SolTab>(h5parm.GetSolTab(name)));
  }

  // Figure out whether time or frequency is first axis.
  if (solution_tables_[0]->HasAxis("freq") &&
      solution_tables_[0]->HasAxis("time") &&
      solution_tables_[0]->GetAxisIndex("freq") <
          solution_tables_[0]->GetAxisIndex("time")) {
    throw std::runtime_error("Fastest varying axis should be freq");
  }
}

OneApplyCal::~OneApplyCal() = default;

void OneApplyCal::UseSolutionTableCache(common::SolutionTableCache& cache) {
  if (!itsUseH5Parm || !itsParmDBOnDisk) return;
  assert(solution_tables_.size() == opened_solution_table_names_.size());
  for (size_t i = 0; i < solution_tables_.size(); ++i) {
    std::shared_ptr<SolTab> cached_table =
        cache.Get(itsParmDBName, itsSolSetName, opened_solution_table_names_[i],
                  theirHDF5Mutex);
    if (cached_table) solution_tables_[i] = std::move(cached_table);
  }
}

void OneApplyCal::updateInfo(const DPInfo& infoIn) {
  Step::updateInfo(infoIn);
  itsNCorr = infoIn.ncorr();

  if (itsNCorr != 4)
    throw std::runtime_error("Applycal only works with 4 correlations");

  if (itsParmDBOnDisk) {
    if (!itsUseH5Parm) {
      // Use ParmDB
      itsParmDB = std::make_shared<parmdb::ParmFacade>(itsParmDBName);
    }

    // Detect if full jones solutions are present
    if (!itsUseH5Parm &&
        (itsCorrectType == GainType::kDiagonalComplex ||
         itsCorrectType == GainType::kFullJones) &&
        (itsParmDB->getNames("Gain:0:1:*").size() +
             itsParmDB->getDefNames("Gain:0:1:*").size() >
         0)) {
      itsCorrectType = GainType::kFullJones;
    }

    // Detect if solutions are saved as Real/Imag or Ampl/Phase
    if (itsCorrectType == GainType::kDiagonalComplex ||
        itsCorrectType == GainType::kFullJones) {
      if (itsUseH5Parm) {
        // H5Parm uses amplitude / phase by definition
        itsUseAP = true;
      } else {
        // Determine from values present in parmdb what to use
        if (!itsParmDB->getNames("Gain:0:0:Real*").empty()) {
          // Values with :Real present
          itsUseAP = false;
        } else if (!itsParmDB->getNames("Gain:0:0:Ampl*").empty() ||
                   !itsParmDB->getNames("Phase:0:0:Ampl*").empty()) {
          // Values with :Ampl present
          itsUseAP = true;
        } else if (!itsParmDB->getDefNames("Gain:0:0:Real*").empty()) {
          // Defvalues with :Real present
          itsUseAP = false;
        } else if (!itsParmDB->getDefNames("Gain:0:0:Ampl*").empty() ||
                   !itsParmDB->getDefNames("Gain:0:0:Phase*").empty()) {
          // Defvalues with :Ampl present
          itsUseAP = true;
        } else {
          throw std::runtime_error("No gains found in parmdb " + itsParmDBName);
        }
      }
    }

    if (itsCorrectType == GainType::kDiagonalComplex) {
      if (itsUseAP) {
        itsParmExprs.push_back("Gain:0:0:Ampl");
        itsParmExprs.push_back("Gain:0:0:Phase");
        itsParmExprs.push_back("Gain:1:1:Ampl");
        itsParmExprs.push_back("Gain:1:1:Phase");
      } else {
        itsParmExprs.push_back("Gain:0:0:Real");
        itsParmExprs.push_back("Gain:0:0:Imag");
        itsParmExprs.push_back("Gain:1:1:Real");
        itsParmExprs.push_back("Gain:1:1:Imag");
      }
    } else if (itsCorrectType == GainType::kFullJones) {
      if (itsUseAP) {
        itsParmExprs.push_back("Gain:0:0:Ampl");
        itsParmExprs.push_back("Gain:0:0:Phase");
        itsParmExprs.push_back("Gain:0:1:Ampl");
        itsParmExprs.push_back("Gain:0:1:Phase");
        itsParmExprs.push_back("Gain:1:0:Ampl");
        itsParmExprs.push_back("Gain:1:0:Phase");
        itsParmExprs.push_back("Gain:1:1:Ampl");
        itsParmExprs.push_back("Gain:1:1:Phase");
      } else {
        itsParmExprs.push_back("Gain:0:0:Real");
        itsParmExprs.push_back("Gain:0:0:Imag");
        itsParmExprs.push_back("Gain:0:1:Real");
        itsParmExprs.push_back("Gain:0:1:Imag");
        itsParmExprs.push_back("Gain:1:0:Real");
        itsParmExprs.push_back("Gain:1:0:Imag");
        itsParmExprs.push_back("Gain:1:1:Real");
        itsParmExprs.push_back("Gain:1:1:Imag");
      }
    } else if (itsCorrectType == GainType::kTec) {
      if (nPol("TEC") == 1) {
        itsParmExprs.push_back("TEC");
      } else {
        itsParmExprs.push_back("TEC:0");
        itsParmExprs.push_back("TEC:1");
      }
    } else if (itsCorrectType == GainType::kDelay) {
      if (nPol("Clock") == 1) {
        itsParmExprs.push_back("Clock");
      } else {
        itsParmExprs.push_back("Clock:0");
        itsParmExprs.push_back("Clock:1");
      }
    } else if (itsCorrectType == GainType::kRotationAngle) {
      itsParmExprs.push_back("{Common,}RotationAngle");
    } else if (itsCorrectType == GainType::kScalarPhase) {
      itsParmExprs.push_back("{Common,}ScalarPhase");
    } else if (itsCorrectType == GainType::kRotationMeasure) {
      itsParmExprs.push_back("RotationMeasure");
    } else if (itsCorrectType == GainType::kScalarAmplitude) {
      itsParmExprs.push_back("{Common,}ScalarAmplitude");
    } else if (itsCorrectType == GainType::kDiagonalPhase) {
      if (!itsUseH5Parm)
        throw std::runtime_error("A H5Parm is required for phase correction");
      itsParmExprs.push_back("Phase:0");
      itsParmExprs.push_back("Phase:1");
    } else if (itsCorrectType == GainType::kDiagonalAmplitude) {
      if (!itsUseH5Parm)
        throw std::runtime_error(
            "A H5Parm is required for amplitude correction");
      itsParmExprs.push_back("Amplitude:0");
      itsParmExprs.push_back("Amplitude:1");
    } else {
      throw std::runtime_error(
          "Correction type " +
          JonesParameters::GainTypeToHumanReadableString(itsCorrectType) +
          " is unknown");
    }
  }

  itsFlagCounter.init(getInfoOut());

  // Check that channels are evenly spaced. For BDA data, this also requires
  // that all baselines have the same channel layout.
  if (!itsUseH5Parm && !getInfoOut().channelsAreRegular()) {
    throw std::runtime_error(
        "ApplyCal with parmdb requires evenly spaced channels.");
  }

  InitBdaChannelLayouts(getInfoOut());
}

void OneApplyCal::InitBdaChannelLayouts(const DPInfo& info) {
  itsBdaLayoutFrequencies.clear();
  itsBdaBaselineLayout.assign(info.nbaselines(), 0);
  itsBdaJonesParameters.clear();
  itsBdaWindow = -1;

  if (info.BdaChanFreqs().empty()) {
    // No channel info (yet).
    itsBdaLayoutFrequencies.emplace_back();
    return;
  }

  // Without BDA channels, all baselines share the same channels. A parmdb
  // requires that too: updateInfo() verified with DPInfo::channelsAreRegular()
  // that all baselines match baseline 0 within its tolerance, so use one
  // shared layout for them.
  if (!info.hasBDAChannels() || !itsUseH5Parm) {
    itsBdaLayoutFrequencies.push_back(info.chanFreqs());
    return;
  }

  // BdaAverager gives baselines with the same averaging factor equal
  // frequencies, so the number of distinct layouts is small. Use the same
  // tolerance as DPInfo::channelsAreRegular().
  constexpr double kToleranceHz = 1.0;
  for (std::size_t bl = 0; bl < info.nbaselines(); ++bl) {
    const std::vector<double>& freqs = info.chanFreqs(bl);
    const auto found = std::find_if(
        itsBdaLayoutFrequencies.begin(), itsBdaLayoutFrequencies.end(),
        [&freqs, &kToleranceHz](const std::vector<double>& layout) {
          return common::EpsilonEqual(layout, freqs, kToleranceHz);
        });
    itsBdaBaselineLayout[bl] = found - itsBdaLayoutFrequencies.begin();
    if (found == itsBdaLayoutFrequencies.end()) {
      itsBdaLayoutFrequencies.push_back(freqs);
    }
  }
}

void OneApplyCal::show(std::ostream& os) const {
  os << "ApplyCal " << itsName << '\n';
  if (itsUseH5Parm) {
    os << "  H5Parm:         " << itsParmDBName << '\n';
    os << "    SolSet:       " << itsSolSetName << '\n';
    os << "    SolTab:       " << specified_correction_ << '\n';
    os << "  Direction:      " << itsDirection << '\n';
    os << "  Interpolation:  "
       << (itsInterpolationType == JonesParameters::InterpolationType::NEAREST
               ? "nearest"
               : "linear")
       << '\n';
    os << "  Missing antennas: "
       << JonesParameters::MissingAntennaBehaviorToString(
              itsMissingAntennaBehavior)
       << '\n';
  } else if (itsParmDBOnDisk) {
    os << "  Parmdb:         " << itsParmDBName << '\n';
  } else {
    os << "  Parm solutions read from buffer"
       << "\n";
  }
  os << "  Correction:       "
     << JonesParameters::GainTypeToHumanReadableString(itsCorrectType) << '\n';
  if (itsCorrectType == GainType::kDiagonalComplex ||
      itsCorrectType == GainType::kFullJones) {
    os << "    Ampl/Phase:   " << std::boolalpha << itsUseAP << '\n';
  }
  os << "  Update weights:   " << std::boolalpha << itsUpdateWeights << '\n';
  os << "  Invert:           " << std::boolalpha << itsInvert << '\n';
  os << "  TimeSlotsPerParmUpdate: " << itsTimeSlotsPerParmUpdate << '\n';
}

void OneApplyCal::showTimings(std::ostream& os, double duration) const {
  os << "  ";
  base::FlagCounter::showPerc1(os, itsTimer.getElapsed(), duration);
  os << " OneApplyCal " << itsName << '\n';
}

double OneApplyCal::BdaWindowStart(std::size_t window) const {
  return getInfoOut().startTime() +
         window * itsTimeSlotsPerParmUpdate * getInfoOut().timeInterval();
}

std::vector<double> OneApplyCal::BdaWindowTimes(std::size_t window) const {
  const double interval = getInfoOut().timeInterval();
  const double window_start = BdaWindowStart(window);
  // Limit the last window to the end of the data.
  const double data_end = getInfoOut().lastTime() + 0.5 * interval;
  const size_t n_slots = std::clamp<size_t>(
      static_cast<size_t>(
          std::llround(std::max(0.0, (data_end - window_start) / interval))),
      1, itsTimeSlotsPerParmUpdate);

  std::vector<double> times(2 * n_slots);
  for (size_t k = 0; k < times.size(); ++k) {
    times[k] = window_start + k * 0.5 * interval;
  }
  return times;
}

void OneApplyCal::UpdateParmsBda(std::size_t window) {
  const double half_interval = 0.5 * getInfoOut().timeInterval();
  const std::vector<double> times = BdaWindowTimes(window);

  itsBdaJonesParameters.clear();
  if (!itsUseModelData) {
    std::vector<std::unique_ptr<JonesParameters>>& per_layout =
        itsBdaJonesParameters[""];
    if (itsUseH5Parm) {
      for (const std::vector<double>& freqs : itsBdaLayoutFrequencies) {
        per_layout.push_back(MakeJonesParametersH5(freqs, times, itsDirection));
      }
    } else {
      // InitBdaChannelLayouts() maps all baselines to one shared layout when
      // using a parmdb.
      if (itsBdaLayoutFrequencies.size() != 1) {
        throw std::runtime_error(
            "OneApplyCal: a parmdb requires that all baselines have the same "
            "channels.");
      }
      // Cells of half a time slot, centred on 'times'.
      const double domain_start = times.front() - 0.5 * half_interval;
      const double domain_end = domain_start + times.size() * half_interval;
      per_layout.push_back(MakeJonesParametersParmDB(domain_start, domain_end,
                                                     half_interval, times));
    }
  } else {
    const auto& direction_list = solution_tables_[0]->GetStringAxis("dir");
    for (const auto& [direction_name, direction] :
         getInfoOut().GetDirections()) {
      const std::optional<hsize_t> direction_index =
          common::GetH5DirectionIndex(direction_list,
                                      getDirectionPatch(direction_name));
      if (!direction_index) {
        throw std::runtime_error("Can't find direction with name " +
                                 direction_name + " in h5 file");
      }

      std::vector<std::unique_ptr<JonesParameters>>& per_layout =
          itsBdaJonesParameters[direction_name];
      for (const std::vector<double>& freqs : itsBdaLayoutFrequencies) {
        per_layout.push_back(
            MakeJonesParametersH5(freqs, times, *direction_index));
      }
    }
  }
}

bool OneApplyCal::process(std::unique_ptr<base::BdaBuffer> buffer) {
  itsTimer.start();

  if (!itsUseModelData && !itsParmDBOnDisk) {
    throw std::runtime_error(
        "OneApplyCal: reading solutions from the buffer is not supported for "
        "BDA data. Specify a parmdb/h5parm file in the applycal step.");
  }

  const std::vector<base::BdaBuffer::Row>& rows = buffer->GetRows();
  const double interval = getInfoOut().timeInterval();
  const double start_time = getInfoOut().startTime();

  if (!rows.empty() &&
      (buffer->GetFlags() == nullptr || buffer->GetWeights() == nullptr)) {
    throw std::runtime_error(
        "OneApplyCal needs flags and weights in the buffer");
  }

  // Determine the time slot (of the unaveraged data) of each row's centroid.
  // The slot only selects the window of itsTimeSlotsPerParmUpdate slots; the
  // gains are taken at the row's own centre time (see BdaWindowTimes()).
  // Rows of different baselines are not time ordered, so process the rows
  // ordered by slot. This regrids the Jones parameters once per window.
  std::vector<size_t> slots(rows.size());
  for (size_t i = 0; i < rows.size(); ++i) {
    const base::BdaBuffer::Row& row = rows[i];
    if (row.n_correlations != 4) {
      throw std::runtime_error("Applycal only works with 4 correlations");
    }
    if (row.baseline_nr >= itsBdaBaselineLayout.size() ||
        row.n_channels !=
            itsBdaLayoutFrequencies[itsBdaBaselineLayout[row.baseline_nr]]
                .size()) {
      throw std::runtime_error(
          "OneApplyCal: the channels of a BDA row do not match the channel "
          "frequencies of its baseline.");
    }
    const double slot = std::floor(
        (row.time - start_time + base::BdaBuffer::kTimeTolerance) / interval);
    slots[i] = static_cast<size_t>(std::max(0.0, slot));
  }
  std::vector<size_t> order(rows.size());
  std::iota(order.begin(), order.end(), 0);
  std::stable_sort(order.begin(), order.end(), [&slots](size_t a, size_t b) {
    return slots[a] < slots[b];
  });

  // Applies the gains of 'direction_name' to the rows order[begin, end).
  auto apply_rows = [&](const std::string& direction_name, size_t begin,
                        size_t end, double window_start) {
    const double half_interval = 0.5 * interval;
    const std::vector<std::unique_ptr<JonesParameters>>& per_layout =
        itsBdaJonesParameters.at(direction_name);

    // Workers can process rows of the same baseline and channel at the same
    // time, so each one counts flags in its own counter.
    std::mutex flag_counter_mutex;
    schaapcommon::StaticFor<size_t> loop;
    loop.Run(begin, end, [&](size_t start_index, size_t end_index) {
      base::FlagCounter flag_counter;
      flag_counter.init(getInfoOut());
      for (size_t i = start_index; i < end_index; ++i) {
        const size_t row_index = order[i];
        const base::BdaBuffer::Row& row = rows[row_index];
        std::complex<float>* data = buffer->GetData(row_index, direction_name);
        bool* flags = buffer->GetFlags(row_index);
        float* weights = buffer->GetWeights(row_index);

        const unsigned int ant_a = getInfoOut().getAnt1()[row.baseline_nr];
        const unsigned int ant_b = getInfoOut().getAnt2()[row.baseline_nr];

        // The gains of this row's channel layout are gridded on the row's own
        // channel frequencies, with layout (time, channel). The time axis
        // has a step of half a time slot from the window start, so the row's
        // centre time is (up to rounding) on the grid.
        const casacore::Cube<casacore::Complex>& gains =
            per_layout[itsBdaBaselineLayout[row.baseline_nr]]->GetParms();
        const size_t n_solution_corr = gains.shape()[0];
        const size_t n_chan = row.n_channels;
        const size_t n_times = gains.shape()[2] / n_chan;
        const double time_index =
            std::round((row.time - window_start) / half_interval);
        const size_t time_step = std::min<size_t>(
            static_cast<size_t>(std::max(0.0, time_index)), n_times - 1);

        for (size_t chan = 0; chan < n_chan; ++chan) {
          const size_t time_freq_offset = time_step * n_chan + chan;
          const std::complex<float>* gain_a =
              &gains(0, ant_a, time_freq_offset);
          const std::complex<float>* gain_b =
              &gains(0, ant_b, time_freq_offset);
          const size_t element = chan * 4;
          if (n_solution_corr > 2) {
            ApplyCal::ApplyFullBda(
                aocommon::MC2x2F(gain_a), aocommon::MC2x2F(gain_b),
                data + element, flags + element, weights + element,
                row.baseline_nr, chan, itsUpdateWeights, flag_counter);
          } else {
            ApplyCal::ApplyDiagBda(
                aocommon::MC2x2FDiag(gain_a), aocommon::MC2x2FDiag(gain_b),
                data + element, flags + element, weights + element,
                row.baseline_nr, chan, itsUpdateWeights, flag_counter);
          }
        }
      }
      std::lock_guard<std::mutex> lock(flag_counter_mutex);
      itsFlagCounter.add(flag_counter);
    });
  };

  size_t begin = 0;
  while (begin < order.size()) {
    const size_t window = slots[order[begin]] / itsTimeSlotsPerParmUpdate;
    size_t end = begin + 1;
    while (end < order.size() &&
           slots[order[end]] / itsTimeSlotsPerParmUpdate == window) {
      ++end;
    }

    if (window != static_cast<size_t>(itsBdaWindow)) {
      UpdateParmsBda(window);
      itsBdaWindow = window;
    }
    const double window_start = BdaWindowStart(window);

    if (!itsUseModelData) {
      apply_rows("", begin, end, window_start);
    } else {
      for (const auto& [direction_name, direction] :
           getInfoOut().GetDirections()) {
        apply_rows(direction_name, begin, end, window_start);
      }
    }
    begin = end;
  }

  itsTimer.stop();
  getNextStep()->process(std::move(buffer));

  itsCount++;
  return true;
}

bool OneApplyCal::process(std::unique_ptr<DPBuffer> buffer) {
  itsTimer.start();

  /*
   * If this correction does not use model data, i.e. itsUseModelData
   * is false, then the correction is applied to the main buffer,
   * which does not have a name.
   * Buffer data is accessed like this: buffer->GetData()
   *
   * If this correction uses model data the correction is applied
   * to the named buffers which have the model data. Each buffer is
   * named with one of the directions.
   * Buffer data is accessed like this: buffer->GetData(direction_name)
   */
  if (!itsUseModelData) {
    if (buffer->GetTime() > itsLastTime) {
      if (itsParmDBOnDisk && itsUseH5Parm) {
        const std::string direction_name;
        const std::vector<double> times =
            CalculateBufferTimes(buffer->GetTime(), false);
        updateParmsH5(buffer->GetTime(), itsDirection, direction_name, times);
      } else if (itsParmDBOnDisk) {
        updateParmsParmDB(buffer->GetTime());
      } else {
        if (buffer->GetSolution().size() == 0) {
          throw std::runtime_error(
              "No buffer stored before OneApplyCal step. Ensure a solution is "
              "computed before this step, or specify a parmdb/h5parm file in "
              "the applycal step.");
        }
        /*
         * Read solutions from buffer instead.
         */
        // Make parameters complex
        GainType gain_type = itsCorrectType;
        if (itsCorrectType == GainType::kDiagonalComplex && !itsUseAP) {
          gain_type = GainType::kDiagonalRealImaginary;
        } else if (itsCorrectType == GainType::kFullJones && !itsUseAP) {
          gain_type = GainType::kFullJonesRealImaginary;
        }

        std::vector<double> times(getInfoOut().ntime());
        for (size_t t = 0; t < times.size(); ++t) {
          // time centroids
          times[t] = getInfoOut().startTime() +
                     (t + 0.5) * getInfoOut().timeInterval();
        }

        const bool is_direction_present =
            buffer->GetSolution().find(direction_name_) !=
            buffer->GetSolution().end();

        std::string solution_name;
        if (is_direction_present) {
          solution_name = direction_name_;
        } else if (!is_direction_present && buffer->GetSolution().size() == 1) {
          solution_name = buffer->GetSolutionDirectionNames().front();
        } else {
          throw std::runtime_error(
              "OneApplyCal only supports applying the solutions from one"
              " direction when using the buffer");
        }

        const std::vector<std::vector<std::complex<double>>>& solutions =
            buffer->GetSolution(solution_name);
        // Validate that the data is in the correct shape
        const size_t n_chan = buffer->GetData().shape(1);
        const size_t n_corrs =
            solutions.front().size() / getInfoOut().antennaNames().size();
        if (solutions.size() != n_chan || (n_corrs != 2 && n_corrs != 4)) {
          throw std::runtime_error(
              "The solution is not in the correct shape. Was the solution "
              "computed on different data than it is being applied on?");
        }

        itsJonesParametersPerDirection[""] = std::make_unique<JonesParameters>(
            getInfoOut().chanFreqs(), times, getInfoOut().antennaNames(),
            gain_type, solutions, itsInvert);
      }
      itsTimeStep = 0;
    } else {
      itsTimeStep++;
    }
    CorrectionLoop(*buffer, "");
  } else {
    /* Using model data. */
    const std::map<std::string, dp3::base::Direction>& directions =
        getInfoOut().GetDirections();

    std::vector<double> times;
    if (buffer->GetTime() > itsLastTime) {
      times = CalculateBufferTimes(buffer->GetTime(), false);
      itsJonesParametersPerDirection.clear();
      itsTimeStep = 0;

      /*
       * Within the method updateParmsH5(..) the values of Jones
       * parameters for each one of the directions is computed
       * and kept in the map itsJonesParametersPerDirection.
       * The Jones parameters are used several times and
       * itsJonesParametersPerDirection avoids recomputing them.
       */
      const std::vector<std::string> h5directions =
          solution_tables_[0]->GetStringAxis("dir");
      for (const auto& [direction_name, direction] : directions) {
        const std::string direction_patch = getDirectionPatch(direction_name);
        const std::optional<size_t> direction_index =
            common::GetH5DirectionIndex(h5directions, direction_patch);
        if (!direction_index) {
          throw std::runtime_error("Can't find direction with name " +
                                   direction_patch + " in h5 file");
        }
        updateParmsH5(buffer->GetTime(), *direction_index, direction_name,
                      times);
      }
    } else {
      itsTimeStep++;
    }

    for (const auto& [direction_name, direction] : directions) {
      CorrectionLoop(*buffer, direction_name);
    }
  }

  itsTimer.stop();
  getNextStep()->process(std::move(buffer));

  itsCount++;
  return true;
}

void OneApplyCal::finish() {
  // Let the next steps finish.
  getNextStep()->finish();
}

void OneApplyCal::CorrectionLoop(DPBuffer& buffer,
                                 const std::string& direction_name) {
  const casacore::Cube<casacore::Complex>& gains =
      itsJonesParametersPerDirection.at(direction_name)->GetParms();

  // Loop through all baselines and channels in the buffer.
  const size_t n_bl = buffer.GetData(direction_name).shape(0);
  const size_t n_chan = buffer.GetData(direction_name).shape(1);
  const size_t n_solution_corr = gains.shape()[0];

  // Workers process different baselines, but share the channel counts, so
  // each one counts flags in its own counter.
  std::mutex flag_counter_mutex;
  schaapcommon::StaticFor<size_t> loop;
  loop.Run(0, n_bl, [&](size_t start_baseline, size_t end_baseline) {
    base::FlagCounter flag_counter;
    flag_counter.init(getInfoOut());
    for (size_t bl = start_baseline; bl < end_baseline; ++bl) {
      const unsigned int ant_a = getInfoOut().getAnt1()[bl];
      const unsigned int ant_b = getInfoOut().getAnt2()[bl];

      for (size_t chan = 0; chan < n_chan; chan++) {
        const unsigned int time_freq_offset =
            (itsTimeStep * getInfoOut().nchan()) + chan;
        const std::complex<float>* gain_a = &gains(0, ant_a, time_freq_offset);
        const std::complex<float>* gain_b = &gains(0, ant_b, time_freq_offset);
        if (n_solution_corr > 2) {
          ApplyCal::ApplyFull(aocommon::MC2x2F(gain_a),
                              aocommon::MC2x2F(gain_b), buffer, bl, chan,
                              itsUpdateWeights, flag_counter, direction_name);
        } else {
          ApplyCal::ApplyDiag(aocommon::MC2x2FDiag(gain_a),
                              aocommon::MC2x2FDiag(gain_b), buffer, bl, chan,
                              itsUpdateWeights, flag_counter, direction_name);
        }
      }
    }
    std::lock_guard<std::mutex> lock(flag_counter_mutex);
    itsFlagCounter.add(flag_counter);
  });
}

std::vector<double> OneApplyCal::CalculateBufferTimes(double buffer_start_time,
                                                      bool use_end) {
  const double interval = getInfoOut().timeInterval();

  const double first_time = buffer_start_time - 0.5 * interval;
  itsLastTime = first_time + itsTimeSlotsPerParmUpdate * interval;
  size_t n_times = itsTimeSlotsPerParmUpdate;
  // If calculated time is past the last timestep in the ms,
  // move it back.
  const double last_ms_time = getInfoOut().lastTime() + 0.5 * interval;
  if (itsLastTime > last_ms_time) {
    itsLastTime = last_ms_time;

    const size_t n_remaining_time_slots =
        std::round((itsLastTime - first_time) / interval);
    n_times = std::clamp<size_t>(n_times, 1, n_remaining_time_slots);
  }
  std::vector<double> times;
  times.reserve(n_times);
  for (size_t t = 0; t < n_times; ++t) {
    // TODO(AST-1078) for investigating the 0.5 offset.
    const double time = use_end ? t + 0.5 : t;
    // buffer_start_time is the mid point of the first timestep in the buffer
    times.emplace_back(buffer_start_time + time * interval);
  }
  return times;
}

void OneApplyCal::updateParmsH5(const double bufStartTime,
                                hsize_t direction_index,
                                const std::string& direction_name,
                                const std::vector<double>& times) {
  itsJonesParametersPerDirection[direction_name] =
      MakeJonesParametersH5(getInfoOut().chanFreqs(), times, direction_index);
}

std::unique_ptr<JonesParameters> OneApplyCal::MakeJonesParametersH5(
    const std::vector<double>& frequencies, const std::vector<double>& times,
    hsize_t direction_index) {
  aocommon::Logger::Debug << "Reading and gridding H5Parm for direction "
                          << direction_index << ".\n";

  std::lock_guard<std::mutex> lock(theirHDF5Mutex);

  schaapcommon::h5parm::SolTab* second_table =
      solution_tables_.size() > 1 ? solution_tables_[1].get() : nullptr;
  return std::make_unique<JonesParameters>(
      frequencies, times, getInfoOut().antennaNames(), itsCorrectType,
      itsInterpolationType, direction_index, solution_tables_[0].get(),
      second_table, itsInvert, itsParmExprs.size(), itsMissingAntennaBehavior);
}

void OneApplyCal::updateParmsParmDB(const double bufStartTime) {
  const std::vector<double> times = CalculateBufferTimes(bufStartTime, true);
  itsJonesParametersPerDirection[""] = MakeJonesParametersParmDB(
      bufStartTime - 0.5 * getInfoOut().timeInterval(), itsLastTime,
      getInfoOut().timeInterval(), times);
}

std::unique_ptr<JonesParameters> OneApplyCal::MakeJonesParametersParmDB(
    double domain_start, double domain_end, double time_step,
    const std::vector<double>& times) {
  unsigned int numAnts = getInfoOut().antennaNames().size();

  std::vector<std::vector<std::vector<double>>> parmvalues;
  parmvalues.resize(itsParmExprs.size());
  for (size_t i = 0; i < parmvalues.size(); ++i) {
    parmvalues[i].resize(numAnts);
  }

  unsigned int numFreqs(getInfoOut().chanFreqs().size());
  double freqInterval(getInfoOut().chanWidths()[0]);
  if (numFreqs > 1) {  // Handle data with evenly spaced gaps between channels
    freqInterval = getInfoOut().chanFreqs()[1] - getInfoOut().chanFreqs()[0];
  }
  double minFreq(getInfoOut().chanFreqs()[0] - 0.5 * freqInterval);
  double maxFreq(getInfoOut().chanFreqs()[numFreqs - 1] + 0.5 * freqInterval);

  std::map<std::string, std::vector<double>> parmMap;
  std::map<std::string, std::vector<double>>::iterator parmIt;

  const unsigned int tfDomainSize = times.size() * numFreqs;

  for (unsigned int parmExprNum = 0; parmExprNum < itsParmExprs.size();
       ++parmExprNum) {
    // parmMap contains parameter values for all antennas
    parmMap = itsParmDB->getValuesMap(
        itsParmExprs[parmExprNum] + "{:phase_center,}*", minFreq, maxFreq,
        freqInterval, domain_start, domain_end, time_step, true);

    std::string parmExpr = itsParmExprs[parmExprNum];

    // Resolve {Common,}Bla to CommonBla or Bla
    if (!parmMap.empty() && parmExpr.find("{Common,}") != std::string::npos) {
      // Take the name of the first parm, e.g. Bla:CS001, and remove the
      // antenna name
      unsigned int colonPos = (parmMap.begin()->first).find(":");
      parmExpr = (parmMap.begin()->first).substr(0, colonPos);
    }

    std::string name_postfix = "";
    // Remove :phase_center postfix
    if (!parmMap.empty()) {
      // Take the name of the first parm, e.g. Bla:CS001, and remove the
      // antenna name If necessary, append :phase_center
      if ((parmMap.begin()->first).find(":phase_center") != std::string::npos) {
        name_postfix = ":phase_center";
      }
    }

    for (unsigned int ant = 0; ant < numAnts; ++ant) {
      parmIt = parmMap.find(parmExpr + ":" +
                            std::string(getInfoOut().antennaNames()[ant]) +
                            name_postfix);

      if (parmIt != parmMap.end()) {
        parmvalues[parmExprNum][ant].swap(parmIt->second);
        if (parmvalues[parmExprNum][ant].size() != tfDomainSize)
          throw std::runtime_error("Size of parmvalue != tfDomainSize");
      } else {  // No value found, try default
        casacore::Array<double> defValues;
        double defValue;

        std::string defParmNameAntenna =
            parmExpr + ":" + std::string(getInfoOut().antennaNames()[ant]) +
            name_postfix;
        if (itsParmDB->getDefValues(defParmNameAntenna).size() ==
            1) {  // Default for antenna
          itsParmDB->getDefValues(defParmNameAntenna).get(0, defValues);
          if (defValues.size() != 1)
            throw std::runtime_error(
                "Multiple default values found in parmdb for " +
                defParmNameAntenna + ". " +
                "Did you unintentially overwrite an existing parmdb?");
          defValue = defValues.data()[0];
        } else if (itsParmDB->getDefValues(parmExpr).size() ==
                   1) {  // Default value
          itsParmDB->getDefValues(parmExpr).get(0, defValues);
          if (defValues.size() != 1)
            throw std::runtime_error("Size of defValues != 1");
          defValue = defValues.data()[0];
        } else if (parmExpr.substr(0, 5) == "Gain:") {
          defValue = 0.;
        } else {
          throw std::runtime_error(
              "No parameter value found for " + parmExpr + ":" +
              std::string(getInfoOut().antennaNames()[ant]) + name_postfix);
        }

        parmvalues[parmExprNum][ant].resize(tfDomainSize);
        for (unsigned int tf = 0; tf < tfDomainSize; ++tf) {
          parmvalues[parmExprNum][ant][tf] = defValue;
        }
      }
    }
  }

  if (parmvalues[0][0].size() > tfDomainSize)
    throw std::runtime_error("Parameter was found multiple times in ParmDB");

  // Make parameters complex
  GainType gain_type = itsCorrectType;
  if (itsCorrectType == GainType::kDiagonalComplex && !itsUseAP) {
    gain_type = GainType::kDiagonalRealImaginary;
  } else if (itsCorrectType == GainType::kFullJones && !itsUseAP) {
    gain_type = GainType::kFullJonesRealImaginary;
  }

  return std::make_unique<JonesParameters>(
      getInfoOut().chanFreqs(), times, getInfoOut().antennaNames(), gain_type,
      itsInterpolationType, itsDirection, std::move(parmvalues), itsInvert);
}

unsigned int OneApplyCal::nPol(
    const schaapcommon::h5parm::SolTab& solution_table) {
  assert(itsUseH5Parm);
  if (!solution_table.HasAxis("pol")) {
    return 1;
  } else {
    return solution_table.GetAxis("pol").size;
  }
}

unsigned int OneApplyCal::nPol(const std::string& parmName) {
  if (itsUseH5Parm)
    return n_polarizations_in_sol_tab_;
  else {
    if (itsParmDB->getNames(parmName + ":0:*").empty() &&
        itsParmDB->getDefNames(parmName + ":0:*").empty()) {
      return 1;
    } else {
      return 2;
    }
  }
}

void OneApplyCal::showCounts(std::ostream& os) const {
  os << "\nFlags set by OneApplyCal " << itsName;
  os << "\n=======================\n";
  itsFlagCounter.showBaseline(os, itsCount);
  itsFlagCounter.showChannel(os, itsCount);
}

std::string OneApplyCal::getDirectionPatch(const std::string& direction_name) {
  // An example of what this method does:
  // if direction_name, the argument, is 'wgridderpredict.Patch106',
  // then direction_patch, the returned value, is 'Patch106'.
  // else return original name (dot free names are also valid)
  const size_t dot_location = direction_name.find('.');
  if (dot_location == std::string::npos) {
    return direction_name;
  }
  return direction_name.substr(dot_location + 1);
}

void OneApplyCal::CheckParmDB() {
  try {
    schaapcommon::h5parm::H5Parm h5_test(itsParmDBName, false, false,
                                         itsSolSetName);
  } catch (const H5::Exception& err) {
    throw std::runtime_error("Failure trying to open file:'" + itsParmDBName +
                             "' reported error:'" + err.getDetailMsg() + "'");
  } catch (const std::exception& err) {
    throw std::runtime_error("Failure trying to open file:'" + itsParmDBName +
                             "' reported error:'" + err.what() + "'");
  } catch (...) {
    throw std::runtime_error("Failure trying to open file:'" + itsParmDBName +
                             "'.");
  }
}

}  // namespace dp3::steps
