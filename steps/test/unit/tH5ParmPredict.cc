// Copyright (C) 2022 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#include "steps/H5ParmPredict.h"

#include <boost/test/unit_test.hpp>
#include <boost/test/data/test_case.hpp>

#include "base/DP3.h"

#include "steps/Predict.h"
#include "common/ParameterSet.h"

#include "H5ParmFixture.h"
#include "tPredict.h"

using dp3::steps::H5ParmPredict;
using dp3::steps::Step;
using schaapcommon::h5parm::H5Parm;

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

BOOST_AUTO_TEST_SUITE_END()
