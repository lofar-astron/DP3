// Copyright (C) 2026 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#include "steps/CrossHandPhaseCal.h"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <iomanip>
#include <limits>
#include <numeric>
#include <ostream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <utility>

#include <aocommon/logger.h>
#include <boost/algorithm/string.hpp>
#include <casacore/casa/Arrays/Cube.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/Quanta/Quantum.h>
#include <casacore/measures/Measures/Stokes.h>
#include <casacore/tables/Tables/ScalarColumn.h>
#include <casacore/tables/Tables/TableRecord.h>
#include <schaapcommon/h5parm/h5parm.h>

#include "base/DPInfo.h"
#include "base/FlagCounter.h"
#include "common/NpzWriter.h"

namespace {

template <typename NumType>
bool IsFinite(const std::complex<NumType>& value) {
  return std::isfinite(value.real()) && std::isfinite(value.imag());
}

}  // namespace

namespace dp3 {
namespace steps {

CrossHandPhaseCal::CrossHandPhaseCal(const common::ParameterSet& parset,
                                     const std::string& prefix)
    : name_(prefix),
      h5parm_name_(parset.getString(prefix + "h5parm", "")),
      numpy_filename_(parset.getString(prefix + "numpyfilename", "")),
      mode_(boost::to_lower_copy(parset.getString(prefix + "mode", "model"))),
      model_column_name_(
          parset.getString(prefix + "modelcolumn", "MODEL_DATA")),
      solint_(parset.getInt(prefix + "solint", 0)),
      channels_per_solution_(std::max(1, parset.getInt(prefix + "nchan", 1))) {
  if (h5parm_name_.empty()) {
    throw std::invalid_argument("CrossHandPhaseCal: h5parm is required");
  }
  if (mode_ != "model" && mode_ != "nullv") {
    throw std::invalid_argument(
        "CrossHandPhaseCal: mode should be model or nullv, not " + mode_);
  }
  has_model_ = mode_ == "model";
}

void CrossHandPhaseCal::updateInfo(const base::DPInfo& info) {
  Step::updateInfo(info);
  if (info.ncorr() != 4) {
    throw std::runtime_error("CrossHandPhaseCal: needs 4 correlations, got " +
                             std::to_string(info.ncorr()));
  }
  if (info.nchan() == 0) {
    throw std::runtime_error("CrossHandPhaseCal: input has no channels");
  }
  if (info.ntime() == 0) {
    throw std::runtime_error("CrossHandPhaseCal: input has no time slots");
  }

  n_correlations_ = info.ncorr();
  n_antennas_ = info.nantenna();
  antenna_names_ = info.antennaNames();
  start_channel_ = info.startchan();
  frequencies_ = info.chanFreqs();
  if (frequencies_.size() != info.nchan()) {
    throw std::runtime_error(
        "CrossHandPhaseCal: channel metadata does not match data");
  }

  const std::string& ms_name = info.msName();
  if (ms_name.empty()) {
    throw std::runtime_error(
        "CrossHandPhaseCal: an input MeasurementSet is required");
  }
  ms_table_ = std::make_unique<casacore::Table>(ms_name, casacore::Table::Old);

  // MsReader uses the selected band as the DATA_DESCRIPTION row index.
  const casacore::Table data_description =
      ms_table_->keywordSet().asTable("DATA_DESCRIPTION");
  const casacore::ScalarColumn<int> polarization_ids(data_description,
                                                     "POLARIZATION_ID");
  const int polarization_id = polarization_ids(info.spectralWindow());
  const casacore::Table polarization_table =
      ms_table_->keywordSet().asTable("POLARIZATION");
  const casacore::ArrayColumn<int> corr_type_column(polarization_table,
                                                    "CORR_TYPE");
  const std::vector<int> corr_types =
      corr_type_column(polarization_id).tovector();
  if (corr_types.size() != 4) {
    throw std::runtime_error(
        "CrossHandPhaseCal: POLARIZATION.CORR_TYPE must contain 4 "
        "correlations");
  }

  const std::array<int, 4> linear_types{
      casacore::Stokes::XX, casacore::Stokes::XY, casacore::Stokes::YX,
      casacore::Stokes::YY};
  const std::array<int, 4> circular_types{
      casacore::Stokes::RR, casacore::Stokes::RL, casacore::Stokes::LR,
      casacore::Stokes::LL};
  const auto find_types = [&corr_types](const std::array<int, 4>& types,
                                        std::array<size_t, 4>& indices) {
    for (size_t corr = 0; corr < types.size(); ++corr) {
      auto iter = std::find(corr_types.begin(), corr_types.end(), types[corr]);
      if (iter == corr_types.end()) return false;
      indices[corr] = static_cast<size_t>(iter - corr_types.begin());
    }
    return std::set<size_t>(indices.begin(), indices.end()).size() == 4;
  };
  std::array<size_t, 4> corr_indices{};
  if (find_types(linear_types, corr_indices)) {
    is_linear_ = true;
  } else if (find_types(circular_types, corr_indices)) {
    is_linear_ = false;
  } else {
    std::ostringstream message;
    message << "CrossHandPhaseCal: unsupported correlation types";
    for (int corr : corr_types) message << ' ' << corr;
    throw std::runtime_error(message.str());
  }
  xx_index_ = corr_indices[0];
  xy_index_ = corr_indices[1];
  yx_index_ = corr_indices[2];
  yy_index_ = corr_indices[3];
  if (mode_ == "nullv" && is_linear_ == false) {
    throw std::runtime_error(
        "CrossHandPhaseCal: mode=nullv needs linear feeds, for circular feeds "
        "Stokes V "
        "is not in the cross-hands");
  }

  cross_correlations_.resize(info.nbaselines());
  for (size_t baseline = 0; baseline < info.nbaselines(); ++baseline) {
    cross_correlations_[baseline] =
        info.getAnt1()[baseline] != info.getAnt2()[baseline];
  }

  n_time_blocks_ = solint_ <= 0
                       ? 1
                       : (info.ntime() + static_cast<size_t>(solint_) - 1) /
                             static_cast<size_t>(solint_);
  n_time_blocks_ = std::max<size_t>(1, n_time_blocks_);
  n_freq_blocks_ =
      (info.nchan() + channels_per_solution_ - 1) / channels_per_solution_;
  frequency_blocks_.resize(info.nchan());
  for (size_t channel = 0; channel < info.nchan(); ++channel) {
    frequency_blocks_[channel] = channel / channels_per_solution_;
  }

  const size_t n_cells = n_time_blocks_ * n_freq_blocks_;
  sums_.assign(n_cells, std::complex<double>(0.0, 0.0));
  weights_.assign(n_cells, 0.0);
  model_crosshand_power_.assign(n_cells, 0.0);
  model_polarized_power_.assign(n_cells, 0.0);
  time_sums_.assign(n_time_blocks_, 0.0);
  time_counts_.assign(n_time_blocks_, 0);

  antenna_positions_.resize(n_antennas_);
  for (size_t antenna = 0; antenna < n_antennas_; ++antenna) {
    const casacore::Quantum<casacore::Vector<double>> position =
        info.antennaPos()[antenna].get("m");
    for (size_t coordinate = 0; coordinate < 3; ++coordinate) {
      antenna_positions_[antenna][coordinate] = position.getValue()[coordinate];
    }
  }

  if (!has_model_) return;

  if (info.nchanAvg() != 1) {
    throw std::runtime_error(
        "CrossHandPhaseCal: modelcolumn requires unaveraged channels before "
        "this step");
  }
  for (size_t baseline = 0; baseline < info.ntimeAvgs().size(); ++baseline) {
    if (info.ntimeAvg(baseline) != 1) {
      throw std::runtime_error(
          "CrossHandPhaseCal: modelcolumn requires unaveraged time slots "
          "before this step");
    }
  }
  if (info.GetDirections().contains(model_column_name_)) {
    // The input buffer already carries the model, including combined bands.
    model_column_.reset();
    return;
  }
  if (!ms_table_->tableDesc().isColumn(model_column_name_)) {
    throw std::runtime_error("CrossHandPhaseCal: model column " +
                             model_column_name_ + " not in " + ms_name);
  }
  model_column_ = std::make_unique<casacore::ArrayColumn<casacore::Complex>>(
      *ms_table_, model_column_name_);
}

bool CrossHandPhaseCal::process(std::unique_ptr<base::DPBuffer> buffer) {
  StepProcessingStart();
  timer_.start();
  const auto& data = buffer->GetData();
  const auto& flags = buffer->GetFlags();
  const auto& data_weights = buffer->GetWeights();
  const size_t n_baselines = data.shape(0);
  const size_t n_channels = data.shape(1);
  const size_t n_correlations = data.shape(2);
  if (n_correlations != n_correlations_ ||
      n_channels != frequency_blocks_.size() ||
      n_baselines != cross_correlations_.size()) {
    throw std::runtime_error(
        "CrossHandPhaseCal: buffer shape changed unexpectedly");
  }

  const size_t time_block =
      solint_ <= 0 ? 0
                   : std::min(slot_count_ / static_cast<size_t>(solint_),
                              n_time_blocks_ - 1);
  ++slot_count_;
  const double time = buffer->GetTime();
  if (n_time_blocks_ > 1 && time_block == n_time_blocks_ - 1 &&
      time_counts_[time_block] == 0) {
    final_time_block_boundary_ = std::midpoint(previous_slot_time_, time);
  }
  previous_slot_time_ = time;
  time_sums_[time_block] += time;
  ++time_counts_[time_block];

  bool has_unflagged_crosshand = false;
  for (size_t baseline = 0; baseline < n_baselines && !has_unflagged_crosshand;
       ++baseline) {
    if (!cross_correlations_[baseline]) continue;
    for (size_t channel = 0; channel < n_channels && !has_unflagged_crosshand;
         ++channel) {
      for (size_t correlation = 0; correlation < n_correlations;
           ++correlation) {
        if (!flags(baseline, channel, correlation)) {
          has_unflagged_crosshand = true;
          break;
        }
      }
    }
  }
  if (!has_unflagged_crosshand) {
    timer_.stop();
    StepProcessingEnd();
    return getNextStep()->process(std::move(buffer));
  }

  const base::DPBuffer::DataType* buffered_model = nullptr;
  casacore::Cube<casacore::Complex> ms_model;
  if (model_column_) {
    // Row numbers follow the band selection and sort order used by MsReader.
    const auto& row_numbers = buffer->GetRowNumbers();
    if (row_numbers.size() != n_baselines) {
      throw std::runtime_error(
          "CrossHandPhaseCal: modelcolumn requires an input MS row for each "
          "baseline");
    }
    model_column_->getColumnCells(row_numbers, ms_model, true);
    // The selected channels are every channel_step_-th channel from
    // start_channel_ in the MS.
    if (ms_model.nrow() != n_correlations ||
        ms_model.ncolumn() <=
            start_channel_ + (n_channels - 1) * getInfoOut().ChannelStep()) {
      throw std::runtime_error(
          "CrossHandPhaseCal: model column shape does not match the selected "
          "data channels. For multiple input MeasurementSets, add " +
          model_column_name_ + " to msin.extradatacolumns");
    }
  } else if (has_model_) {
    if (!buffer->HasData(model_column_name_)) {
      throw std::runtime_error("CrossHandPhaseCal: input buffer is missing " +
                               model_column_name_);
    }
    buffered_model = &buffer->GetData(model_column_name_);
    if (buffered_model->shape() != data.shape()) {
      throw std::runtime_error(
          "CrossHandPhaseCal: input model buffer shape does not match the "
          "visibility data");
    }
  }
  for (size_t baseline = 0; baseline < n_baselines; ++baseline) {
    if (!cross_correlations_[baseline]) continue;
    for (size_t channel = 0; channel < n_channels; ++channel) {
      const std::complex<float> d_xy = data(baseline, channel, xy_index_);
      const std::complex<float> d_yx = data(baseline, channel, yx_index_);
      double w_xy = flags(baseline, channel, xy_index_)
                        ? 0.0
                        : data_weights(baseline, channel, xy_index_);
      double w_yx = flags(baseline, channel, yx_index_)
                        ? 0.0
                        : data_weights(baseline, channel, yx_index_);

      std::complex<double> term;
      double weight_sum;
      double crosshand_power = 0.0;
      double polarized_power = 0.0;
      if (has_model_) {
        const auto model_at = [&](size_t correlation) {
          return buffered_model
                     ? (*buffered_model)(baseline, channel, correlation)
                     : ms_model(correlation,
                                start_channel_ +
                                    channel * getInfoOut().ChannelStep(),
                                baseline);
        };
        const std::complex<float> m_xy = model_at(xy_index_);
        const std::complex<float> m_yx = model_at(yx_index_);
        if (!IsFinite(d_xy) || !IsFinite(m_xy)) w_xy = 0.0;
        if (!IsFinite(d_yx) || !IsFinite(m_yx)) w_yx = 0.0;
        const std::complex<double> xy_product =
            IsFinite(d_xy) && IsFinite(m_xy)
                ? std::complex<double>(d_xy * std::conj(m_xy))
                : std::complex<double>(0.0, 0.0);
        const std::complex<double> yx_product =
            IsFinite(d_yx) && IsFinite(m_yx)
                ? std::complex<double>(std::conj(d_yx) * m_yx)
                : std::complex<double>(0.0, 0.0);
        term = w_xy * xy_product + w_yx * yx_product;
        weight_sum = w_xy + w_yx;
        crosshand_power = w_xy * (IsFinite(m_xy) ? std::norm(m_xy) : 0.0) +
                          w_yx * (IsFinite(m_yx) ? std::norm(m_yx) : 0.0);
        if (is_linear_) {
          const std::complex<float> q =
              model_at(xx_index_) - model_at(yy_index_);
          polarized_power =
              crosshand_power +
              0.5 * weight_sum * (IsFinite(q) ? std::norm(q) : 0.0);
        } else {
          polarized_power = crosshand_power;
        }
      } else {
        const double weight =
            IsFinite(d_xy) && IsFinite(d_yx) ? std::min(w_xy, w_yx) : 0.0;
        const std::complex<double> product =
            IsFinite(d_xy) && IsFinite(d_yx)
                ? std::complex<double>(d_xy * std::conj(d_yx))
                : std::complex<double>(0.0, 0.0);
        term = weight * product;
        weight_sum = weight;
      }

      const size_t cell =
          time_block * n_freq_blocks_ + frequency_blocks_[channel];
      sums_[cell] += term;
      weights_[cell] += weight_sum;
      if (has_model_) {
        model_crosshand_power_[cell] += crosshand_power;
        model_polarized_power_[cell] += polarized_power;
      }
    }
  }

  timer_.stop();
  StepProcessingEnd();
  return getNextStep()->process(std::move(buffer));
}

void CrossHandPhaseCal::WriteSolutions() {
  std::vector<double> solution_times(n_time_blocks_, 0.0);
  for (size_t time = 0; time < n_time_blocks_; ++time) {
    if (time_counts_[time] != 0) {
      solution_times[time] = time_sums_[time] / time_counts_[time];
    }
  }
  std::vector<double> solution_frequencies(n_freq_blocks_, 0.0);
  std::vector<size_t> frequency_counts(n_freq_blocks_, 0);
  for (size_t channel = 0; channel < frequencies_.size(); ++channel) {
    solution_frequencies[frequency_blocks_[channel]] += frequencies_[channel];
    ++frequency_counts[frequency_blocks_[channel]];
  }
  for (size_t frequency = 0; frequency < n_freq_blocks_; ++frequency) {
    solution_frequencies[frequency] /= frequency_counts[frequency];
  }

  // Nearest lookup switches solutions halfway between their coordinates.
  // Reflect the preceding center across the block boundary so the last
  // partial block switches at the same place as a full block would.
  if (n_time_blocks_ > 1 && time_counts_.back() != 0 &&
      time_counts_.back() < static_cast<size_t>(solint_)) {
    solution_times.back() =
        2.0 * final_time_block_boundary_ - solution_times[n_time_blocks_ - 2];
  }
  if (n_freq_blocks_ > 1 && frequency_counts.back() < channels_per_solution_) {
    const size_t first_channel = (n_freq_blocks_ - 1) * channels_per_solution_;
    const double boundary = std::midpoint(frequencies_[first_channel - 1],
                                          frequencies_[first_channel]);
    solution_frequencies.back() =
        2.0 * boundary - solution_frequencies[n_freq_blocks_ - 2];
  }

  std::vector<double> theta(n_time_blocks_ * n_freq_blocks_,
                            std::numeric_limits<double>::quiet_NaN());
  std::vector<bool> valid(theta.size(), false);
  for (size_t cell = 0; cell < theta.size(); ++cell) {
    if (!(weights_[cell] > 0.0) || !IsFinite(sums_[cell]) ||
        std::abs(sums_[cell]) == 0.0) {
      continue;
    }
    theta[cell] = std::arg(sums_[cell]) * (mode_ == "nullv" ? 0.5 : 1.0);
    valid[cell] = std::isfinite(theta[cell]);
  }

  std::vector<schaapcommon::h5parm::AxisInfo> axes{{"time", n_time_blocks_},
                                                   {"freq", n_freq_blocks_},
                                                   {"ant", n_antennas_},
                                                   {"dir", 1},
                                                   {"pol", 2}};
  schaapcommon::h5parm::H5Parm h5parm(h5parm_name_, true, false, "sol000");
  h5parm.AddAntennas(antenna_names_, antenna_positions_);
  const casacore::MDirection phase_center = getInfoOut().phaseCenter();
  const casacore::Vector<double> direction = phase_center.getValue().get();
  h5parm.AddSources({"pointing"}, {{direction[0], direction[1]}});
  schaapcommon::h5parm::SolTab& soltab =
      h5parm.CreateSolTab("phase000", "phase", axes);
  soltab.SetTimes(solution_times);
  soltab.SetFreqs(solution_frequencies);
  soltab.SetAntennas(antenna_names_);
  soltab.SetSources({"pointing"});
  soltab.SetPolarizations(is_linear_ ? std::vector<std::string>{"XX", "YY"}
                                     : std::vector<std::string>{"RR", "LL"});

  const size_t value_count = n_time_blocks_ * n_freq_blocks_ * n_antennas_ * 2;
  std::vector<double> values(value_count,
                             std::numeric_limits<double>::quiet_NaN());
  std::vector<double> solution_weights(value_count, 0.0);
  size_t n_valid = 0;
  double min_theta = std::numeric_limits<double>::infinity();
  double max_theta = -std::numeric_limits<double>::infinity();
  for (size_t time = 0; time < n_time_blocks_; ++time) {
    for (size_t frequency = 0; frequency < n_freq_blocks_; ++frequency) {
      const size_t cell = time * n_freq_blocks_ + frequency;
      if (valid[cell]) {
        ++n_valid;
        min_theta = std::min(min_theta, theta[cell]);
        max_theta = std::max(max_theta, theta[cell]);
      }
      for (size_t antenna = 0; antenna < n_antennas_; ++antenna) {
        const size_t index =
            ((time * n_freq_blocks_ + frequency) * n_antennas_ + antenna) * 2;
        if (!valid[cell]) continue;
        values[index] = theta[cell];
        values[index + 1] = 0.0;
        solution_weights[index] = 1.0;
        solution_weights[index + 1] = 1.0;
      }
    }
  }
  soltab.SetValues(values, solution_weights, "CREATE by DP3 CrossHandPhaseCal");

  if (!numpy_filename_.empty()) {
    const std::array cell_shape{n_time_blocks_, n_freq_blocks_};
    common::NpzWriter archive;
    archive.AddArray("sum", cell_shape, sums_);
    archive.AddArray("weight", cell_shape, weights_);
    archive.AddArray("upow", cell_shape, model_crosshand_power_);
    archive.AddArray("ppow", cell_shape, model_polarized_power_);
    archive.AddString("mode", mode_, 5);
    archive.AddArray("freqs", std::array{n_freq_blocks_}, solution_frequencies);
    archive.Write(numpy_filename_);
  }

  const double degrees = 180.0 / std::acos(-1.0);
  aocommon::Logger::Info << "CrossHandPhaseCal: cross-hand phase (" << mode_
                         << ", " << (is_linear_ ? "linear" : "circular")
                         << " feeds) solved for " << n_valid << " of "
                         << valid.size() << " solution cells, range "
                         << std::fixed << std::setprecision(2)
                         << (n_valid == 0
                                 ? std::numeric_limits<double>::quiet_NaN()
                                 : min_theta * degrees)
                         << " to "
                         << (n_valid == 0
                                 ? std::numeric_limits<double>::quiet_NaN()
                                 : max_theta * degrees)
                         << " deg, written to " << h5parm_name_ << '\n';
}

void CrossHandPhaseCal::finish() {
  model_column_.reset();
  ms_table_.reset();
  WriteSolutions();
  getNextStep()->finish();
}

void CrossHandPhaseCal::show(std::ostream& os) const {
  os << "CrossHandPhaseCal " << name_ << '\n'
     << "  mode:          " << mode_ << '\n';
  if (has_model_) os << "  modelcolumn:   " << model_column_name_ << '\n';
  os << "  solint:        " << solint_
     << " (time slots, 0 is the whole observation)\n"
     << "  nchan:         " << channels_per_solution_ << '\n'
     << "  h5parm:        " << h5parm_name_ << '\n';
  if (!numpy_filename_.empty()) {
    os << "  numpyfilename: " << numpy_filename_ << '\n';
  }
}

void CrossHandPhaseCal::showTimings(std::ostream& os, double duration) const {
  os << "  ";
  base::FlagCounter::showPerc1(os, timer_.getElapsed(), duration);
  os << " CrossHandPhaseCal " << name_ << '\n';
}

}  // namespace steps
}  // namespace dp3
