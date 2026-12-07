# Copyright (C) 2022 ASTRON (Netherlands Institute for Radio Astronomy)
# SPDX-License-Identifier: GPL-3.0-or-later

# Register DDECal subtests individually so CTest shows each CPU/GPU case and
# its result separately, and can run cases in parallel.
add_python_tests(ONE_CTEST_PER_SUBTEST tDDECal tBdaDdeCal)

# Running all subtests together takes at most 11 seconds for these tests
# on DAS-6. A single CTest, running all subtests, suffices here.
add_python_tests(tFaradayConstraint tIDGPredict tWGridderPredictDdeCal)
