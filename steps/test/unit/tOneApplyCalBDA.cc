// Copyright (C) 2022 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#include "steps/OneApplyCal.h"

#include <array>
#include <filesystem>

#include <boost/test/unit_test.hpp>

#include <schaapcommon/h5parm/h5parm.h>
#include <schaapcommon/h5parm/soltab.h>

#include "common/ParameterSet.h"
#include "base/BdaBuffer.h"
#include "base/DPInfo.h"

#include "mock/MockStep.h"

using dp3::steps::OneApplyCal;
using dp3::steps::Step;
using schaapcommon::h5parm::H5Parm;
using schaapcommon::h5parm::SolTab;

namespace {
const std::string kTempH5ParmName = "tOneApplyCal_tmp.h5";
const std::string kAntennaName = "dummy antenna";
const std::string kPrefix = "";
const std::string kDefaultPrefix = "";
const std::string kPredictDirection = "";
constexpr bool kIsSubstep = false;
constexpr double kFirstTime = 42.0;
constexpr size_t kNTime = 10;
constexpr double kInterval = 0.1;
constexpr double kLastTime = kFirstTime + kNTime * kInterval;
constexpr double kFrequency = 100.0;
constexpr double kChannelWidth = 1.0;
// Amplitude of all solutions. Applying it (inverted, which is the default)
// divides the visibilities by kAmplitude * kAmplitude.
constexpr double kAmplitude = 2.0;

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

  void CreateTempH5Parm() {
    H5Parm h5parm(kTempH5ParmName, true);

    const std::vector<std::string> names{kAntennaName};
    const std::vector<std::array<double, 3>> positions{{0.0, 0.0, 0.0}};
    h5parm.AddAntennas(names, positions);

    const std::vector<double> times{kFirstTime, kLastTime};
    const std::vector<double> frequencies{kFrequency};
    const std::vector<double> values(
        times.size() * frequencies.size() * names.size(), kAmplitude);
    const std::vector<double> weights(values.size(), 1.0);

    std::vector<schaapcommon::h5parm::AxisInfo> axes;
    axes.push_back({"ant", static_cast<unsigned>(names.size())});
    axes.push_back({"time", static_cast<unsigned>(times.size())});
    axes.push_back({"freq", static_cast<unsigned>(frequencies.size())});

    SolTab soltab = h5parm.CreateSolTab("amplitude000", "amplitude", axes);
    soltab.SetTimes(times);
    soltab.SetFreqs(frequencies);
    soltab.SetAntennas(names);
    soltab.SetValues(values, weights, "temporary OneApplyCal test table");
  }

  dp3::common::ParameterSet parset;
};

}  // namespace

BOOST_AUTO_TEST_SUITE(one_apply_cal_bda)

BOOST_FIXTURE_TEST_CASE(fields, TestOneApplyCalFixture) {
  const OneApplyCal one_apply_cal_bda(parset, kPrefix, kDefaultPrefix);
  BOOST_TEST(one_apply_cal_bda.getRequiredFields() ==
             (Step::kDataField | Step::kWeightsField | Step::kFlagsField));
  BOOST_TEST(one_apply_cal_bda.getProvidedFields() ==
             (Step::kDataField | Step::kFlagsField));

  parset.add("updateweights", "true");
  const OneApplyCal updates_weights(parset, kPrefix, kDefaultPrefix);
  BOOST_TEST(updates_weights.getRequiredFields() ==
             (Step::kDataField | Step::kWeightsField | Step::kFlagsField));
  BOOST_TEST(updates_weights.getProvidedFields() ==
             (Step::kDataField | Step::kWeightsField | Step::kFlagsField));
}

BOOST_FIXTURE_TEST_CASE(data_type, TestOneApplyCalFixture) {
  const OneApplyCal regular(parset, kPrefix, kDefaultPrefix);
  BOOST_TEST(regular.accepts(Step::MsType::kRegular));
  BOOST_TEST(!regular.accepts(Step::MsType::kBda));
  BOOST_TEST((regular.outputs() == Step::MsType::kRegular));

  const OneApplyCal bda(parset, kPrefix, kDefaultPrefix, kIsSubstep,
                        kPredictDirection, Step::MsType::kBda);
  BOOST_TEST(bda.accepts(Step::MsType::kBda));
  BOOST_TEST(!bda.accepts(Step::MsType::kRegular));
  BOOST_TEST((bda.outputs() == Step::MsType::kBda));
}

// Test a corner case where the time of the buffer is beyond the last time.
BOOST_FIXTURE_TEST_CASE(process_beyond_end, TestOneApplyCalFixture) {
  using dp3::common::Fields;

  // Make ApplyCal update parameters every time slot, since that triggered
  // the original bug (GEC-279).
  parset.add("timeslotsperparmupdate", "1");

  OneApplyCal one_apply_cal_bda(parset, kPrefix, kDefaultPrefix, kIsSubstep,
                                kPredictDirection, Step::MsType::kBda);
  auto mock_step = std::make_shared<dp3::steps::MockStep>();
  one_apply_cal_bda.setNextStep(mock_step);

  // The bug from GEC-279 occured when the last time is a multiple of the
  // time interval + a value between between 0.0 and 0.5 * kInterval.
  constexpr double kBufferTime = kLastTime + 0.1 * kInterval;
  constexpr size_t kNCorrelations = 4;
  constexpr size_t kNChan = 1;

  dp3::base::DPInfo info(kNCorrelations, kNChan);
  // Also use the updated last time in DPInfo.
  info.setTimes(kFirstTime, kBufferTime, kInterval);
  info.setChannels(std::vector<double>(1, kFrequency),
                   std::vector<double>(1, kChannelWidth));
  info.setAntennas(std::vector<std::string>(1, kAntennaName),
                   std::vector<double>(1, 1.0),
                   std::vector<casacore::MPosition>(1), std::vector<int>(1, 0),
                   std::vector<int>(1, 0));
  one_apply_cal_bda.updateInfo(info);

  constexpr size_t datasize{kNChan * kNCorrelations};
  const Fields kDataField(Fields::Single::kData);
  const Fields kWeightsField(Fields::Single::kWeights);
  const Fields kFlagsField(Fields::Single::kFlags);
  const Fields kAllFields = kDataField | kWeightsField | kFlagsField;

  // Pass a buffer with one row at the adjusted last time, so OneApplyCal has
  // to load the solutions for the last (shortened) time window.
  const std::array<std::complex<float>, datasize> kData{
      std::complex<float>(8.0f, 4.0f), std::complex<float>(-4.0f, 0.0f),
      std::complex<float>(0.0f, 12.0f), std::complex<float>(2.0f, -2.0f)};
  const std::array<bool, datasize> kFlags{false, false, false, false};
  const std::array<float, datasize> kWeights{1.0f, 2.0f, 3.0f, 4.0f};
  auto buffer = std::make_unique<dp3::base::BdaBuffer>(datasize, kAllFields);
  BOOST_REQUIRE(buffer->AddRow(kBufferTime, kInterval, kInterval, 0, kNChan,
                               kNCorrelations, 0, kData.data(), kFlags.data(),
                               kWeights.data()));
  BOOST_CHECK_NO_THROW(one_apply_cal_bda.process(std::move(buffer)));

  BOOST_REQUIRE_EQUAL(mock_step->GetBdaBuffers().size(), 1u);
  dp3::base::BdaBuffer& result = *mock_step->GetBdaBuffers().front();
  BOOST_REQUIRE_EQUAL(result.GetRows().size(), 1u);
  BOOST_CHECK_CLOSE(result.GetRows().front().time, kBufferTime, 1.0e-8);

  const std::complex<float>* data = result.GetData(0);
  const bool* flags = result.GetFlags(0);
  const float* weights = result.GetWeights(0);
  BOOST_REQUIRE(data);
  BOOST_REQUIRE(flags);
  BOOST_REQUIRE(weights);
  constexpr float kScale = 1.0f / (kAmplitude * kAmplitude);
  for (size_t i = 0; i < datasize; ++i) {
    BOOST_CHECK_SMALL(std::abs(data[i] - kData[i] * kScale), 1.0e-5f);
    BOOST_CHECK(!flags[i]);
    // 'updateweights' is off, so the weights are unchanged.
    BOOST_CHECK_EQUAL(weights[i], kWeights[i]);
  }
}

BOOST_AUTO_TEST_SUITE_END()
