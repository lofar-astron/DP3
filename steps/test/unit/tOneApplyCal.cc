// Copyright (C) 2022 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#include "steps/OneApplyCal.h"

#include <array>
#include <filesystem>

#include <boost/test/unit_test.hpp>
#include <boost/test/data/test_case.hpp>

#include <schaapcommon/h5parm/h5parm.h>
#include <schaapcommon/h5parm/soltab.h>

#include "common/ParameterSet.h"

#include "mock/MockStep.h"

using dp3::steps::OneApplyCal;
using dp3::steps::Step;
using schaapcommon::h5parm::H5Parm;
using schaapcommon::h5parm::SolTab;

namespace {
const std::string kTempH5ParmName = "tOneApplyCal_tmp.h5";
const std::string kAntennaName = "dummy antenna";
constexpr double kFirstTime = 42.0;
constexpr double kLastTime = 43.0;
constexpr double kInterval = 1.0;
constexpr double kFrequency = 100.0;
constexpr double kChannelWidth = 1.0;
constexpr size_t kNCorrelations = 4;

struct TestOneApplyCalFixture {
 public:
  TestOneApplyCalFixture() {
    CreateTempH5Parm();

    parset.add("parmdb", kTempH5ParmName);
    parset.add("correction", "amplitude000");
  }

  ~TestOneApplyCalFixture() {
    std::filesystem::remove(kTempH5ParmName.c_str());
  }

  /// @param directions Names for a direction axis, which is only added if
  /// there are any. Direction i gets amplitude 1 + i, so tests can tell which
  /// direction was applied.
  void CreateTempH5Parm(const std::vector<std::string>& directions = {}) {
    H5Parm h5parm(kTempH5ParmName, true);

    const std::vector<std::string> names{kAntennaName};
    const std::vector<std::array<double, 3>> positions{{0.0, 0.0, 0.0}};
    h5parm.AddAntennas(names, positions);

    const std::vector<double> times{kFirstTime, kLastTime};
    const std::vector<double> frequencies{kFrequency};
    // Without a direction axis, the values are for a single direction.
    const size_t n_directions = directions.empty() ? 1 : directions.size();
    std::vector<double> values(times.size() * frequencies.size() *
                               names.size() * n_directions);
    for (size_t i = 0; i < values.size(); ++i) {
      // "dir" is the last, so fastest varying, axis.
      values[i] = 1.0 + i % n_directions;
    }
    const std::vector<double> weights(values.size(), 1.0);

    std::vector<schaapcommon::h5parm::AxisInfo> axes;
    axes.push_back({"ant", static_cast<unsigned>(names.size())});
    axes.push_back({"time", static_cast<unsigned>(times.size())});
    axes.push_back({"freq", static_cast<unsigned>(frequencies.size())});
    if (!directions.empty()) {
      axes.push_back({"dir", static_cast<unsigned>(directions.size())});
    }

    SolTab soltab = h5parm.CreateSolTab("amplitude000", "amplitude", axes);
    soltab.SetTimes(times);
    soltab.SetFreqs(frequencies);
    soltab.SetAntennas(names);
    if (!directions.empty()) {
      soltab.SetSources(directions);
    }
    soltab.SetValues(values, weights, "temporary OneApplyCal test table");
  }

  /// Gives @p one_apply_cal the metadata of a single antenna, which forms one
  /// (auto-correlation) baseline, and a single channel.
  static void UpdateInfo(OneApplyCal& one_apply_cal, double last_time) {
    dp3::base::DPInfo info(kNCorrelations);
    info.setTimes(kFirstTime, last_time, kInterval);
    info.setChannels(std::vector<double>(1, kFrequency),
                     std::vector<double>(1, kChannelWidth));
    info.setAntennas(std::vector<std::string>(1, kAntennaName),
                     std::vector<double>(1, 1.0),
                     std::vector<casacore::MPosition>(1),
                     std::vector<int>(1, 0), std::vector<int>(1, 0));
    one_apply_cal.updateInfo(info);
  }

  dp3::common::ParameterSet parset;
};

/// Creates an amplitude table with amplitude 1 at @p first_time and 2 at
/// @p last_time, so nearest and linear interpolation differ in between.
void CreateTimeVaryingH5Parm(double first_time, double last_time) {
  H5Parm h5parm(kTempH5ParmName, true);
  const std::vector<std::string> names{kAntennaName};
  h5parm.AddAntennas(names, {{0.0, 0.0, 0.0}});

  std::vector<schaapcommon::h5parm::AxisInfo> axes;
  axes.push_back({"ant", 1});
  axes.push_back({"time", 2});
  axes.push_back({"freq", 1});
  SolTab soltab = h5parm.CreateSolTab("amplitude000", "amplitude", axes);
  soltab.SetTimes({first_time, last_time});
  soltab.SetFreqs({kFrequency});
  soltab.SetAntennas(names);
  soltab.SetValues({1.0, 2.0}, {1.0, 1.0}, "temporary OneApplyCal test table");
}

}  // namespace

BOOST_AUTO_TEST_SUITE(one_apply_cal)

BOOST_FIXTURE_TEST_CASE(fields, TestOneApplyCalFixture) {
  const OneApplyCal one_apply_cal(parset, "", "");
  BOOST_TEST(one_apply_cal.getRequiredFields() ==
             (Step::kDataField | Step::kWeightsField | Step::kFlagsField));
  BOOST_TEST(one_apply_cal.getProvidedFields() ==
             (Step::kDataField | Step::kFlagsField));

  parset.add("updateweights", "true");
  const OneApplyCal updates_weights(parset, "", "");
  BOOST_TEST(updates_weights.getRequiredFields() ==
             (Step::kDataField | Step::kWeightsField | Step::kFlagsField));
  BOOST_TEST(updates_weights.getProvidedFields() ==
             (Step::kDataField | Step::kWeightsField | Step::kFlagsField));
}

// Test a corner case where the time of the buffer is beyond the last time.
BOOST_FIXTURE_TEST_CASE(process_beyond_end, TestOneApplyCalFixture) {
  // Make ApplyCal update parameters every time slot, since that triggered
  // the original bug (GEC-279).
  parset.add("timeslotsperparmupdate", "1");

  OneApplyCal one_apply_cal(parset, "", "");
  auto mock_step = std::make_shared<dp3::steps::MockStep>();
  one_apply_cal.setNextStep(mock_step);

  // The bug from GEC-279 occured when the last time is a multiple of the
  // time interval + a value between between 0.0 and 0.5 * kInterval.
  constexpr double kBufferTime = kLastTime + 0.1 * kInterval;

  // Also use the updated last time in DPInfo.
  UpdateInfo(one_apply_cal, kBufferTime);

  // Pass an empty buffer the adjusted last time.
  auto buffer = std::make_unique<dp3::base::DPBuffer>();
  buffer->SetTime(kBufferTime);
  BOOST_CHECK_NO_THROW(one_apply_cal.process(std::move(buffer)));

  BOOST_CHECK_EQUAL(mock_step->GetRegularBuffers().size(), 1);
  BOOST_CHECK_EQUAL(mock_step->GetRegularBuffers()[0]->GetTime(), kBufferTime);
}

// The H5Parm may store direction names with brackets (legacy) or without, and
// the direction parameter may name them either way.
BOOST_DATA_TEST_CASE_F(TestOneApplyCalFixture, applies_requested_direction,
                       boost::unit_test::data::make({true, false}) *
                           boost::unit_test::data::make({true, false}),
                       h5_has_brackets, request_has_brackets) {
  if (h5_has_brackets) {
    CreateTempH5Parm({"[Patch_0]", "[Patch_1]"});
  } else {
    CreateTempH5Parm({"Patch_0", "Patch_1"});
  }
  parset.add("direction", request_has_brackets ? "[Patch_1]" : "Patch_1");

  OneApplyCal one_apply_cal(parset, "", "");
  auto mock_step = std::make_shared<dp3::steps::MockStep>();
  one_apply_cal.setNextStep(mock_step);
  UpdateInfo(one_apply_cal, kLastTime);

  const std::array<size_t, 3> shape{1, 1, kNCorrelations};
  auto buffer = std::make_unique<dp3::base::DPBuffer>();
  buffer->SetTime(kFirstTime);
  buffer->GetData().resize(shape);
  buffer->GetData().fill(std::complex<float>(1.0f, 0.0f));
  buffer->GetWeights().resize(shape);
  buffer->GetWeights().fill(1.0f);
  buffer->GetFlags().resize(shape);
  buffer->GetFlags().fill(false);
  one_apply_cal.process(std::move(buffer));

  // Patch_1 has amplitude 2. Applying it (inverted, the default) to both
  // antennas of the baseline divides the data by 2 * 2.
  BOOST_REQUIRE_EQUAL(mock_step->GetRegularBuffers().size(), 1);
  for (const std::complex<float>& value :
       mock_step->GetRegularBuffers()[0]->GetData()) {
    BOOST_CHECK_CLOSE(value.real(), 0.25f, 1.0e-4);
    BOOST_CHECK_SMALL(value.imag(), 1.0e-6f);
  }
}

BOOST_FIXTURE_TEST_CASE(unknown_direction, TestOneApplyCalFixture) {
  CreateTempH5Parm({"Patch_0", "Patch_1"});
  parset.add("direction", "Patch_2");
  BOOST_CHECK_THROW(OneApplyCal(parset, "", ""), std::runtime_error);
}

// A substep takes the interpolation of the parent step, unless it has its own.
BOOST_DATA_TEST_CASE_F(TestOneApplyCalFixture, substep_interpolation,
                       boost::unit_test::data::make(std::vector<std::string>{
                           "", "linear", "nearest"}),
                       substep_interpolation) {
  constexpr double kSolutionEnd = kFirstTime + 4.0 * kInterval;
  constexpr double kBufferTime = kFirstTime + kInterval;
  CreateTimeVaryingH5Parm(kFirstTime, kSolutionEnd);
  parset.add("ac.parmdb", kTempH5ParmName);
  parset.add("ac.interpolation", "linear");
  parset.add("ac.sub.correction", "amplitude000");
  if (!substep_interpolation.empty()) {
    parset.add("ac.sub.interpolation", substep_interpolation);
  }

  OneApplyCal one_apply_cal(parset, "ac.sub.", "ac.");
  auto mock_step = std::make_shared<dp3::steps::MockStep>();
  one_apply_cal.setNextStep(mock_step);
  UpdateInfo(one_apply_cal, kSolutionEnd);

  const std::array<size_t, 3> shape{1, 1, kNCorrelations};
  auto buffer = std::make_unique<dp3::base::DPBuffer>();
  buffer->SetTime(kBufferTime);
  buffer->GetData().resize(shape);
  buffer->GetData().fill(std::complex<float>(1.0f, 0.0f));
  buffer->GetWeights().resize(shape);
  buffer->GetWeights().fill(1.0f);
  buffer->GetFlags().resize(shape);
  buffer->GetFlags().fill(false);
  one_apply_cal.process(std::move(buffer));

  // A quarter of the way from amplitude 1 to 2: linear gives 1.25, nearest 1.
  // The amplitude is applied to both antennas of the baseline.
  const float amplitude = (substep_interpolation == "nearest") ? 1.0f : 1.25f;
  BOOST_REQUIRE_EQUAL(mock_step->GetRegularBuffers().size(), 1);
  for (const std::complex<float>& value :
       mock_step->GetRegularBuffers()[0]->GetData()) {
    BOOST_CHECK_CLOSE(value.real(), 1.0f / (amplitude * amplitude), 1.0e-4);
    BOOST_CHECK_SMALL(value.imag(), 1.0e-6f);
  }
}

BOOST_AUTO_TEST_SUITE_END()
