# Copyright (C) 2024 ASTRON (Netherlands Institute for Radio Astronomy)
# SPDX-License-Identifier: GPL-3.0-or-later

# Append current directory to system path in order to import testconfig
import sys
from subprocess import check_call

import pytest

sys.path.append(".")

import testconfig as tcf
from utils import assert_taql, run_dp3, run_in_tmp_path, untar

"""
Integration tests for the Filter step.

Script can be invoked in two ways:
- as standalone from the build/steps/test/integration directory,
  using `pytest source/Filter.py` (extended with pytest options of your choice)
- using ctest, see DP3/steps/test/integration/CMakeLists.txt
"""

MSIN = "tNDPPP-generic.MS"


@pytest.fixture(autouse=True)
def source_env(run_in_tmp_path):
    untar(f"{tcf.RESOURCEDIR}/{MSIN}.tgz")


def test_filter_added_station():
    """
    Adds two stations and filters out the first added station.
    """
    MSOUT = "out.ms"
    check_call(
        [
            tcf.DP3EXE,
            "checkparset=1",
            f"msin={MSIN}",
            f"msout={MSOUT}",
            "steps=[stationadder,filter]",
            "stationadder.stations={CSNEW:[CS001HBA0,CS002HBA0],RSNEW:[RS106HBA,RS208HBA]}",
            "stationadder.average=False",  # Necessary to keep uvw consistent for uvw compression
            "filter.baseline=!CSNEW",
            "filter.remove=true",
        ]
    )

    taql_command = f"select from {MSOUT}/ANTENNA where NAME='CSNEW'"
    assert_taql(taql_command, 0)

    taql_command = f"select from {MSOUT}/ANTENNA where NAME='RSNEW'"
    assert_taql(taql_command, 1)


@pytest.mark.parametrize("baseline", [None, "CS*&"])
def test_average_and_filter_channel_step(baseline):
    """
    A filter with a channel step after an averager keeps every Nth averaged
    channel. With freqstep=2, the averaged channels are (0,1), (2,3), (4,5),
    (6,7). startchan=1 and chanstep=2 keep (2,3) and (6,7), which must equal
    averaged channels 1 and 3 of the same pipeline without the channel step.
    """
    arguments = [
        f"msin={MSIN}",
        "steps=[average,filter]",
        "average.freqstep=2",
    ]
    if baseline:
        arguments.append(f"filter.baseline={baseline}")
    # All averaged channels, as reference. The filter step keeps every channel
    # here; it only selects the same baselines (if any) as in the run below.
    run_dp3(arguments + ["msout=full.MS"])
    # Averaged channels 1 and 3 of the 4 averaged channels.
    run_dp3(
        arguments
        + ["msout=step.MS", "filter.startchan=1", "filter.chanstep=2"]
    )

    assert_taql("select from step.MS::SPECTRAL_WINDOW where NUM_CHAN != 2")
    for column in ["CHAN_FREQ", "CHAN_WIDTH", "RESOLUTION", "EFFECTIVE_BW"]:
        assert_taql(
            "select from step.MS::SPECTRAL_WINDOW t1, full.MS::SPECTRAL_WINDOW t2"
            f" where not all(t1.{column} == t2.{column}[1::2])"
        )
    for column in ["DATA", "FLAG", "WEIGHT_SPECTRUM"]:
        assert_taql(
            "select from step.MS t1, full.MS t2"
            f" where not all(t1.{column} == t2.{column}[1::2,])"
        )
