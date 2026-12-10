// Copyright (C) 2022 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#include "steps/H5ParmPredict.h"

#include <array>

#include <H5Cpp.h>
#include <boost/test/unit_test.hpp>
#include <boost/test/data/test_case.hpp>

#include "base/DP3.h"

#include "steps/Predict.h"
#include "steps/ResultStep.h"
#include "common/ParameterSet.h"
#include "common/test/unit/fixtures/fDirectory.h"

#include "H5ParmFixture.h"
#include "tPredict.h"

using dp3::base::DPBuffer;
using dp3::base::DPInfo;
using dp3::steps::H5ParmPredict;
using dp3::steps::ResultStep;
using dp3::steps::Step;
using schaapcommon::h5parm::H5Parm;

namespace {

constexpr bool kUseFastPredict[] = {
    false,
#ifdef USE_FAST_PREDICT
    true,
#endif
};

}  // namespace

BOOST_AUTO_TEST_SUITE(h5parm_predict)

BOOST_FIXTURE_TEST_CASE(fields, dp3::steps::test::H5ParmFixture) {
  dp3::common::ParameterSet parset;
  parset.add("sourcedb", dp3::steps::test::kPredictSkyModel);
  parset.add("applycal.parmdb", kParmDb);
  parset.add("applycal.correction", kSoltabName);
  const H5ParmPredict h5predict(parset, "");

  // H5ParmPredict creates Predict steps which have internal OnePredict
  // sub-steps as next step.
  const std::vector<std::string> source_patterns = {
      dp3::steps::test::kPredictDirection};
  auto predict =
      std::make_shared<dp3::steps::Predict>(parset, "", source_patterns);
  const dp3::common::Fields predict_required =
      dp3::base::GetChainRequiredFields(predict);

  // TODO(AST-1033) Determine Predict provided fields using generic DP3
  // functions.
  const dp3::common::Fields predict_provided =
      predict->getNextStep()->getProvidedFields();
  BOOST_TEST(h5predict.getRequiredFields() == predict_required);
  BOOST_TEST(h5predict.getProvidedFields() == predict_provided);
}

// The H5Parm may store direction names with brackets (legacy) or without, and
// the directions parameter may name them either way.
BOOST_DATA_TEST_CASE(finds_requested_direction,
                     boost::unit_test::data::make({true, false}) *
                         boost::unit_test::data::make({true, false}),
                     h5_has_brackets, request_has_brackets) {
  const std::string bracketed_direction =
      '[' + dp3::steps::test::kPredictDirection + ']';
  const dp3::steps::test::H5ParmFixture fixture(
      h5_has_brackets ? bracketed_direction
                      : dp3::steps::test::kPredictDirection);
  dp3::common::ParameterSet parset;
  parset.add("sourcedb", dp3::steps::test::kPredictSkyModel);
  parset.add("applycal.parmdb", fixture.kParmDb);
  parset.add("applycal.correction", fixture.kSoltabName);
  parset.add("directions",
             '[' +
                 (request_has_brackets ? bracketed_direction
                                       : dp3::steps::test::kPredictDirection) +
                 ']');
  BOOST_CHECK_NO_THROW(H5ParmPredict(parset, ""));
}

BOOST_FIXTURE_TEST_CASE(unknown_direction, dp3::steps::test::H5ParmFixture) {
  dp3::common::ParameterSet parset;
  parset.add("sourcedb", dp3::steps::test::kPredictSkyModel);
  parset.add("applycal.parmdb", kParmDb);
  parset.add("applycal.correction", kSoltabName);
  parset.add("directions", "[[unknown]]");
  BOOST_CHECK_THROW(H5ParmPredict(parset, ""), std::runtime_error);
}

BOOST_DATA_TEST_CASE_F(dp3::common::test::FixtureDirectory,
                       uses_cached_solutions,
                       boost::unit_test::data::make(kUseFastPredict),
                       use_fast_predict) {
  constexpr char kParmDb[] = "cached_solutions.h5";
  constexpr char kSoltabName[] = "amplitude000";
  constexpr double kTime = 0.5;
  constexpr double kInterval = 1.0;
  constexpr double kFrequency = 60.0e6;
  const std::vector<std::string> antennas{"ant0", "ant1"};
  const std::vector<std::string> directions{dp3::steps::test::kPredictDirection,
                                            "0005.9+3139"};

  H5Parm h5parm(kParmDb, true);
  auto& soltab =
      h5parm.CreateSolTab(kSoltabName, "amplitude",
                          {{"time", 1}, {"freq", 1}, {"ant", 2}, {"dir", 2}});
  soltab.SetTimes({kTime});
  soltab.SetFreqs({kFrequency});
  soltab.SetAntennas(antennas);
  soltab.SetSources(directions);
  soltab.SetValues({2.0, 3.0, 4.0, 5.0}, {1.0, 1.0, 1.0, 1.0}, "");

  H5::H5File file(kParmDb, H5F_ACC_RDWR);
  dp3::common::ParameterSet parset;
  parset.add("sourcedb", dp3::steps::test::kPredictSkyModel);
  parset.add("applycal.parmdb", kParmDb);
  parset.add("applycal.correction", kSoltabName);
  parset.add("usefastpredict", use_fast_predict ? "true" : "false");
  H5ParmPredict predict(parset, "");

  // Change the gains on disk before the first buffer is processed. Both
  // directions should still use the gains loaded during construction.
  const std::array<double, 4> unity_gains{1.0, 1.0, 1.0, 1.0};
  file.openDataSet("/" + h5parm.GetSolSetName() + "/" + kSoltabName + "/val")
      .write(unity_gains.data(), H5::PredType::NATIVE_DOUBLE);

  auto result = std::make_shared<ResultStep>();
  predict.setNextStep(result);
  DPInfo info(4, 1);
  info.setTimes(kTime, kTime, kInterval);
  info.setChannels(std::vector<double>{kFrequency}, {1.0e6});
  info.setAntennas(antennas, {1.0, 1.0}, std::vector<casacore::MPosition>(2),
                   {0}, {1});
  predict.setInfo(info);

  auto buffer = std::make_unique<DPBuffer>(kTime, kInterval);
  buffer->GetUvw().resize({1, 3});
  buffer->GetUvw().fill(0.0);
  buffer->GetFlags().resize({1, 1, 4});
  buffer->GetFlags().fill(false);
  predict.process(std::move(buffer));

  // At zero UVW and the reference frequency, each visibility is the source
  // flux multiplied by the gains of the two antennas in that direction.
  constexpr float kExpectedFlux = 4.845f * 2.0f * 4.0f + 5.0769f * 3.0f * 5.0f;
  const auto output = result->take();
  BOOST_REQUIRE(output);
  BOOST_CHECK_CLOSE(output->GetData()(0, 0, 0).real(), kExpectedFlux, 1.0e-3);
  BOOST_CHECK_CLOSE(output->GetData()(0, 0, 3).real(), kExpectedFlux, 1.0e-3);
}

BOOST_AUTO_TEST_SUITE_END()
