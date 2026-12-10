# Copyright (C) 2020 ASTRON (Netherlands Institute for Radio Astronomy)
# SPDX-License-Identifier: GPL-3.0-or-later

add_python_tests(
  tApplyBeam
  tApplyCal2
  tBdaExpander
  tBdaPredict
  tImageStep
  tClipper
  tColumnReader
  tCombine
  tCrossHandPhaseCal
  tTransfer
  tDemix
  tFilter
  tFlagTransfer
  tGainCal
  tGainCalH5Parm
  tIDGImager
  tMsIn
  tMsOut
  tWSCleanWriter
  tMultiApplyCal
  tParallacticAngleCorrection
  tPhaseShift
  tPhaseshiftPredict
  tPredict
  tReadOnly
  tNullStokes
  tSplit
  tSVPInput
  tWGridderPredict)

if(LIBDIRAC_FOUND)
  add_python_tests(tSagecalPredict)
endif()
