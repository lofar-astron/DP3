# Copyright (C) 2026 ASTRON (Netherlands Institute for Radio Astronomy)
# SPDX-License-Identifier: GPL-3.0-or-later

import sys

import numpy as np
import pytest
from casacore.measures import measures
from casacore.tables import table

sys.path.append(".")

import testconfig as tcf
from utils import run_dp3, run_in_tmp_path, untar

MSIN = "tNDPPP-generic.MS"
STEP = "parallactic_angle_correction"


@pytest.fixture()
def dish_ms(run_in_tmp_path):
    untar(f"{tcf.RESOURCEDIR}/{MSIN}.tgz")
    with table(f"{MSIN}::OBSERVATION", readonly=False, ack=False) as obs:
        obs.putcell("TELESCOPE_NAME", 0, "VLA")
    with table(f"{MSIN}::ANTENNA", readonly=False, ack=False) as antenna:
        positions = antenna.getcol("POSITION")
        antenna.putcol(
            "MOUNT", ["EQUATORIAL"] + ["ALT-AZ"] * (len(positions) - 1)
        )
    return positions


def reference_jones(
    time, positions, radec, receptor_angles, circular, options
):
    dm = measures()
    dm.do_frame(dm.epoch("UTC", f"{time}s"))
    field = dm.direction("J2000", *(f"{v}rad" for v in radec))
    zenith = dm.direction("AZEL", "0deg", "90deg")
    angles = np.zeros(len(positions))  # Antenna 0 has an equatorial mount.
    for antenna, position in enumerate(positions[1:], start=1):
        dm.do_frame(dm.position("ITRF", *(f"{v}m" for v in position)))
        target = (
            dm.measure(field, "APP")
            if options.get("frame", "apparent") == "apparent"
            else field
        )
        angles[antenna] = dm.posangle(target, zenith).get_value("rad")

    swap_feeds = options.get("swapfeeds", False)
    if options.get("receptorangle", True) and not swap_feeds:
        angles += receptor_angles
    if circular:
        jones = np.zeros((len(positions), 2, 2), dtype=complex)
        jones[:, 0, 0] = np.exp(-1j * angles)
        jones[:, 1, 1] = np.exp(1j * angles)
    else:
        c, s = np.cos(angles), np.sin(angles)
        jones = np.array([[c, s], [-s, c]]).transpose(2, 0, 1)
        if swap_feeds:
            jones = jones[:, ::-1, :]
    if options.get("mode", "correct") == "correct":
        jones = jones.conj().swapaxes(-1, -2)
    return jones


@pytest.mark.parametrize(
    "circular,order,options",
    [
        pytest.param(False, [0, 1, 2, 3], {}, id="linear-defaults"),
        pytest.param(
            False, [0, 1, 2, 3], {"swapfeeds": True}, id="swap-correct"
        ),
        pytest.param(
            False,
            [0, 1, 2, 3],
            {"swapfeeds": True, "mode": "corrupt", "frame": "J2000"},
            id="swap-corrupt",
        ),
        pytest.param(
            True,
            [0, 2, 1, 3],
            {"mode": "corrupt", "frame": "J2000"},
            id="circular-from-metadata",
        ),
        pytest.param(
            True,
            [0, 1, 2, 3],
            {"feedtype": "circular", "receptorangle": False},
            id="circular-override",
        ),
    ],
)
def test_parallactic_angle_correction(dish_ms, circular, order, options):
    positions = dish_ms
    receptor_angles = np.linspace(-0.4, 0.3, len(positions))
    with table(f"{MSIN}::FEED", readonly=False, ack=False) as feed:
        angles = receptor_angles[feed.getcol("ANTENNA_ID")]
        feed.putcol("RECEPTOR_ANGLE", np.repeat(angles[:, None], 2, axis=1))
    with table(f"{MSIN}::FIELD", ack=False) as field:
        radec = field.getcell("PHASE_DIR", 0)[0]
    if circular and "feedtype" not in options:
        with table(f"{MSIN}::POLARIZATION", readonly=False, ack=False) as pol:
            pol.putcell(
                "CORR_TYPE", 0, np.array([5, 6, 7, 8], dtype=np.int32)[order]
            )
            pol.putcell(
                "CORR_PRODUCT", 0, pol.getcell("CORR_PRODUCT", 0)[order]
            )

    with table(MSIN, readonly=False, ack=False) as ms:
        row_times = ms.getcol("TIME")
        ant1, ant2 = ms.getcol("ANTENNA1"), ms.getcol("ANTENNA2")
        data = np.empty_like(ms.getcol("DATA"))
        data[:] = np.array([3 + 1j, 0.7 + 0.2j, -0.3 + 0.6j, 2 - 0.1j])
        data *= np.linspace(0.7, 1.3, len(row_times))[:, None, None]
        flags = np.zeros(data.shape, dtype=bool)
        flags[0, 0, :] = True
        weights = np.broadcast_to(
            np.array([1, 2, 3, 4], dtype=np.float32), data.shape
        )
        ms.putcol("DATA", data[..., order])
        ms.putcol("FLAG", flags)
        ms.putcol("FLAG_ROW", np.zeros(len(row_times), dtype=bool))
        ms.putcol("WEIGHT_SPECTRUM", weights[..., order].copy())

    expected = np.empty_like(data)
    for time in np.unique(row_times):
        rows = row_times == time
        gains = reference_jones(
            time, positions, radec, receptor_angles, circular, options
        )
        left, right = gains[ant1[rows]], gains[ant2[rows]]
        rotated = left[:, None] @ data[rows].reshape(-1, data.shape[1], 2, 2)
        expected[rows] = (
            rotated @ right.conj().swapaxes(-1, -2)[:, None]
        ).reshape(-1, data.shape[1], 4)
    if not circular:
        expected[flags] = 0
    if options.get("swapfeeds", False):
        weights = weights[..., ::-1]

    args = [f"msin={MSIN}", "msout=out.MS", f"steps=[{STEP}]"]
    args.extend(f"{STEP}.{key}={value}" for key, value in options.items())
    run_dp3(args)

    with table("out.MS", ack=False) as out:
        np.testing.assert_allclose(
            out.getcol("DATA"), expected[..., order], atol=1e-6
        )
        np.testing.assert_array_equal(out.getcol("FLAG"), flags)
        np.testing.assert_array_equal(
            out.getcol("WEIGHT_SPECTRUM"), weights[..., order]
        )


@pytest.mark.parametrize(
    "offset,error",
    [
        (0.0, None),
        (0.5, b"conflicting receptor angles in FEED"),
        (np.nan, b"nonfinite receptor angle"),
    ],
    ids=["matching", "conflicting", "nonfinite"],
)
def test_receptor_angle_validation(dish_ms, offset, error):
    with table(f"{MSIN}::FEED", readonly=False, ack=False) as feed:
        extra_row = feed.nrows()
        feed_row = feed.row().get(0)
        feed_row["RECEPTOR_ANGLE"] += offset
        feed.addrows()
        feed.row().put(extra_row, feed_row)

    output = run_dp3(
        [f"msin={MSIN}", "msout=out.MS", f"steps=[{STEP}]"],
        must_fail=error is not None,
    )
    if error is not None:
        assert error in output


@pytest.mark.parametrize(
    "difference,error",
    [
        (None, None),
        ("correlations", b"correlation order differs"),
        ("receptorangle", b"feed settings differ"),
        ("mount", b"feed settings differ"),
    ],
    ids=["matching", "correlation-order", "receptor-angle", "mount"],
)
def test_combined_subband_validation(dish_ms, difference, error):
    for band in range(2):
        run_dp3(
            [
                f"msin={MSIN}",
                f"msin.startchan={band * 4}",
                "msin.nchan=4",
                f"msout=band{band}.MS",
                "steps=[]",
            ]
        )

    if difference == "correlations":
        with table("band1.MS::POLARIZATION", readonly=False, ack=False) as pol:
            order = [0, 2, 1, 3]
            for col in ("CORR_TYPE", "CORR_PRODUCT"):
                pol.putcell(col, 0, pol.getcell(col, 0)[order])
    elif difference == "receptorangle":
        with table("band1.MS::FEED", readonly=False, ack=False) as feed:
            feed.putcell(
                "RECEPTOR_ANGLE", 0, feed.getcell("RECEPTOR_ANGLE", 0) + 0.5
            )
    elif difference == "mount":
        with table("band1.MS::ANTENNA", readonly=False, ack=False) as ant:
            ant.putcell("MOUNT", 0, "ALT-AZ")

    output = run_dp3(
        ["msin=[band1.MS,band0.MS]", "msout=out.MS", f"steps=[{STEP}]"],
        must_fail=error is not None,
    )
    if error is not None:
        assert error in output
