# Copyright (C) 2026 ASTRON (Netherlands Institute for Radio Astronomy)
# SPDX-License-Identifier: GPL-3.0-or-later

import sys

import casacore.tables
import numpy as np
import pytest

sys.path.append(".")

import testconfig as tcf
from utils import run_dp3, run_in_tmp_path, untar

MSIN = "tNDPPP-generic.MS"


@pytest.fixture(autouse=True)
def source_env(run_in_tmp_path):
    untar(f"{tcf.RESOURCEDIR}/{MSIN}.tgz")


def test_phase_shift_to_moon():
    """Check that a Moon-frame shift updates visibility, UVW, and MS metadata."""
    run_dp3(
        [
            f"msin={MSIN}",
            "msout=out.MS",
            "steps=[shift]",
            "shift.type=phaseshift",
            "shift.phasecenter=[0deg,0deg]",
            "shift.frame=moon",
        ]
    )

    input_ms = casacore.tables.table(MSIN, ack=False)
    output_ms = casacore.tables.table("out.MS", ack=False)
    try:
        input_data = input_ms.getcol("DATA")
        output_data = output_ms.getcol("DATA")
        input_uvw = input_ms.getcol("UVW")
        output_uvw = output_ms.getcol("UVW")
    finally:
        input_ms.close()
        output_ms.close()

    assert not np.allclose(input_data, output_data)
    assert not np.allclose(input_uvw, output_uvw)

    field_table = casacore.tables.table("out.MS/FIELD", ack=False)
    try:
        measure_info = field_table.getcolkeywords("PHASE_DIR")["MEASINFO"]
    finally:
        field_table.close()
    assert measure_info["Ref"] == "MOON"
