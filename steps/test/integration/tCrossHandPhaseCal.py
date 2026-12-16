# Copyright (C) 2026 ASTRON (Netherlands Institute for Radio Astronomy)
# SPDX-License-Identifier: GPL-3.0-or-later

import sys

import h5py
import numpy as np
import pytest
from casacore.tables import makearrcoldesc, maketabdesc, table

# Append current directory to system path in order to import testconfig
sys.path.append(".")

import testconfig as tcf
from utils import run_dp3, run_in_tmp_path, untar

MSIN = "tNDPPP-generic.MS"


def write_model(ms, model):
    ms.addcols(
        maketabdesc(
            makearrcoldesc("MODEL_DATA", 0j, ndim=2, valuetype="complex")
        ),
        {"TYPE": "StandardStMan", "NAME": "ModelData"},
    )
    ms.putcol("MODEL_DATA", model)


def write_cross_hand_data(ms, phase, model_phase=0.0):
    model = np.empty_like(ms.getcol("DATA"))
    model[:] = [3, 2, 2, 1]
    # Give each physical row a different cross-hand phase to check row alignment.
    row_phase = np.exp(1j * (model_phase + 0.2 * np.arange(ms.nrows())))[
        :, None
    ]
    model[:, :, 1] *= row_phase
    model[:, :, 2] *= row_phase.conj()
    data = model.copy()
    data[:, :, 1] *= np.exp(1j * phase)
    data[:, :, 2] *= np.exp(-1j * phase)
    ms.putcol("DATA", data)
    ms.putcol("FLAG", np.zeros(data.shape, dtype=bool))
    ms.putcol("FLAG_ROW", np.zeros(ms.nrows(), dtype=bool))
    ms.putcol("WEIGHT_SPECTRUM", np.ones(data.shape, dtype=np.float32))
    return model


@pytest.mark.parametrize("mode", ["model", "nullv"])
@pytest.mark.parametrize(
    "numpy_filename",
    [None, "", "cross-hand-diagnostics.npz"],
    ids=["default", "empty", "custom"],
)
def test_cross_hand_phase(run_in_tmp_path, tmp_path, mode, numpy_filename):
    untar(f"{tcf.RESOURCEDIR}/{MSIN}.tgz")

    # Six time slots and five selected channels give a partial block on each axis.
    selected_channels = slice(1, 6)
    injected_phase = np.array([[0.2, -0.5, 0.7], [-0.3, 0.4, -0.6]])
    with table(MSIN, readonly=False, ack=False) as ms:
        times, slot, rows_per_slot = np.unique(
            ms.getcol("TIME"), return_inverse=True, return_counts=True
        )
        model = np.empty_like(ms.getcol("DATA"))
        model[:] = [3, 2, 2, 1]  # XX, XY, YX, YY
        if mode == "model":
            # Vary intrinsic cross-hand phases so the selected channel offset matters.
            model[:, :, 1] *= 1j ** np.arange(model.shape[1])
            model[:, :, 2] *= 1j * (1j ** np.arange(model.shape[1]))
            write_model(ms, model)

        phase = injected_phase[slot[:, None] // 4, np.arange(5) // 2]
        data = model.copy()
        data[:, selected_channels, 1] *= np.exp(1j * phase)
        data[:, selected_channels, 2] *= np.exp(-1j * phase)
        flags = np.zeros(data.shape, dtype=bool)
        flags[slot >= 4, 5, :] = True  # Leave the last solution cell empty.
        ms.putcol("DATA", data)
        ms.putcol("FLAG", flags)
        ms.putcol("FLAG_ROW", np.zeros(ms.nrows(), dtype=bool))
        ms.putcol("WEIGHT_SPECTRUM", np.ones(data.shape, dtype=np.float32))

    with table(f"{MSIN}::SPECTRAL_WINDOW", ack=False) as spw:
        freqs = spw.getcell("CHAN_FREQ", 0)[selected_channels]
    expected_freqs = freqs[0] + np.array([0.5, 2.5, 4.5]) * (
        freqs[1] - freqs[0]
    )

    args = [
        f"msin={MSIN}",
        "msin.startchan=1",
        "msin.nchan=5",
        "msout=out.MS",
        "steps=[cross_hand_phase_cal]",
        "cross_hand_phase_cal.h5parm=solutions.h5",
        f"cross_hand_phase_cal.mode={mode}",
        "cross_hand_phase_cal.solint=4",
        "cross_hand_phase_cal.nchan=2",
    ]
    if numpy_filename is not None:
        args.append(f"cross_hand_phase_cal.numpyfilename={numpy_filename}")
    run_dp3(args)

    valid = np.array([[True, True, True], [True, True, False]])
    with h5py.File("solutions.h5", "r") as h5:
        phase = h5["sol000/phase000"]
        np.testing.assert_array_equal(phase["pol"], [b"XX", b"YY"])
        np.testing.assert_allclose(
            phase["time"],
            times[0] + np.array([1.5, 5.5]) * (times[1] - times[0]),
            rtol=0,
            atol=1e-6,
        )
        np.testing.assert_allclose(
            phase["freq"], expected_freqs, rtol=0, atol=1e-6
        )
        shape = (2, 3, len(phase["ant"]), 1, 2)
        expected_phases = np.where(
            valid[..., None],
            np.stack((injected_phase, np.zeros_like(injected_phase)), axis=-1),
            np.nan,
        )
        np.testing.assert_allclose(
            phase["val"],
            np.broadcast_to(expected_phases[:, :, None, None, :], shape),
            atol=1e-6,
        )
        np.testing.assert_array_equal(
            phase["weight"],
            np.broadcast_to(valid[:, :, None, None, None], shape),
        )

    with table("out.MS", ack=False) as out:
        np.testing.assert_array_equal(
            out.getcol("DATA"), data[:, selected_channels]
        )
        np.testing.assert_array_equal(
            out.getcol("FLAG"), flags[:, selected_channels]
        )

    expected_archives = [tmp_path / numpy_filename] if numpy_filename else []
    assert list(tmp_path.glob("*.npz")) == expected_archives
    if not numpy_filename:
        return

    samples = np.outer(
        [rows_per_slot[:4].sum(), rows_per_slot[4:].sum()], [2, 2, 1]
    )
    samples[~valid] = 0
    # Unit visibility weights and cross-hand amplitudes of two.
    if mode == "model":
        expected_weight = 2 * samples
        expected_sum = 8 * samples * np.exp(1j * injected_phase)
    else:
        expected_weight = samples
        expected_sum = 4 * samples * np.exp(2j * injected_phase)
    with np.load(numpy_filename) as sums:
        assert sums["mode"].item() == mode
        np.testing.assert_allclose(
            sums["freqs"], expected_freqs, rtol=0, atol=1e-6
        )
        np.testing.assert_array_equal(sums["weight"], expected_weight)
        np.testing.assert_allclose(sums["sum"], expected_sum, rtol=1e-6)


@pytest.mark.parametrize("flag_partial_blocks", [False, True])
def test_apply_partial_blocks(run_in_tmp_path, flag_partial_blocks):
    untar(f"{tcf.RESOURCEDIR}/{MSIN}.tgz")
    with table(MSIN, readonly=False, ack=False) as ms:
        _, slots = np.unique(ms.getcol("TIME"), return_inverse=True)
        channels = np.arange(ms.getcell("DATA", 0).shape[0])
        block_phases = np.array([[0.2, -0.5], [0.7, -0.3]])
        phase = block_phases[slots[:, None] // 4, channels // 4]
        model = write_cross_hand_data(ms, phase)
        write_model(ms, model)
        flags = np.zeros(model.shape, dtype=bool)
        if flag_partial_blocks:
            flags[slots >= 4, :, :] = True
            flags[:, 4:, :] = True
            ms.putcol("FLAG", flags)

    input_args = [f"msin={MSIN}", "msin.ntimes=5", "msin.nchan=5"]
    run_dp3(
        input_args
        + [
            "msout=",
            "steps=[cross_hand_phase_cal]",
            "cross_hand_phase_cal.h5parm=solutions.h5",
            "cross_hand_phase_cal.solint=4",
            "cross_hand_phase_cal.nchan=4",
        ]
    )
    run_dp3(
        input_args
        + [
            "msout=corrected.MS",
            "steps=[applycal]",
            "applycal.parmdb=solutions.h5",
            "applycal.correction=phase000",
        ]
    )

    expected_flags = flags[slots < 5, :5]
    expected_data = model[slots < 5, :5]
    with table("corrected.MS", ack=False) as out:
        np.testing.assert_array_equal(out.getcol("FLAG"), expected_flags)
        np.testing.assert_allclose(
            out.getcol("DATA")[~expected_flags],
            expected_data[~expected_flags],
            atol=1e-6,
        )


def test_flagged_and_missing_slot_times(run_in_tmp_path):
    untar(f"{tcf.RESOURCEDIR}/{MSIN}.tgz")
    with table(MSIN, readonly=False, ack=False) as ms:
        write_model(ms, write_cross_hand_data(ms, 0.4))
        row_times = ms.getcol("TIME")
        times = np.unique(row_times)
        ms.putcol("FLAG_ROW", row_times == times[2])
        with ms.selectrows(np.flatnonzero(row_times != times[3])) as view:
            view.copy("gap.MS", deep=True).close()

    run_dp3(
        [
            "msin=gap.MS",
            "msout=",
            "steps=[cross_hand_phase_cal]",
            "cross_hand_phase_cal.h5parm=solutions.h5",
            "cross_hand_phase_cal.solint=1",
            "cross_hand_phase_cal.nchan=8",
        ]
    )

    with h5py.File("solutions.h5") as h5:
        phase = h5["sol000/phase000"]
        np.testing.assert_allclose(phase["time"], times, rtol=0, atol=1e-6)
        np.testing.assert_array_equal(phase["weight"][2:4], 0)
        assert np.isnan(phase["val"][2:4]).all()
        np.testing.assert_allclose(
            phase["val"][[0, 1, 4, 5], ..., 0], 0.4, atol=1e-6
        )


def add_circular_band(ms_name):
    with table(f"{ms_name}::POLARIZATION", readonly=False, ack=False) as pol:
        linear = pol.row().get(0)
        pol.addrows(2)
        pol.row().put(1, linear)
        pol.row().put(
            2, {**linear, "CORR_TYPE": np.array([5, 6, 7, 8], dtype=np.int32)}
        )
    with table(
        f"{ms_name}::SPECTRAL_WINDOW", readonly=False, ack=False
    ) as spw:
        band = spw.row().get(0)
        band["CHAN_FREQ"] += 1e6
        band["REF_FREQUENCY"] += 1e6
        spw.addrows(1)
        spw.row().put(1, band)
    with table(
        f"{ms_name}::DATA_DESCRIPTION", readonly=False, ack=False
    ) as dd:
        dd.addrows(1)
        dd.row().put(
            1,
            {"FLAG_ROW": False, "SPECTRAL_WINDOW_ID": 1, "POLARIZATION_ID": 2},
        )


@pytest.mark.parametrize("selection", ["band", "sort"])
def test_model_tracks_selected_rows(run_in_tmp_path, selection):
    untar(f"{tcf.RESOURCEDIR}/{MSIN}.tgz")
    ms_name = "selected.MS"
    with table(MSIN, ack=False) as original:
        rows = np.arange(original.nrows())
        # Duplicate rows in time order for the band test. Reverse row order to
        # exercise both time and baseline sorting in the other case.
        row_order = np.repeat(rows, 2) if selection == "band" else rows[::-1]
        with original.selectrows(row_order) as view:
            view.copy(ms_name, deep=True).close()

    expected_phase = -0.5
    with table(ms_name, readonly=False, ack=False) as ms:
        model = write_cross_hand_data(ms, expected_phase)
        if selection == "band":
            # At any given timestamp, band 0 rows occur after their matching
            # band 1 rows. Give them a different model to expose overwrites.
            ms.putcol(
                "DATA_DESC_ID",
                np.tile([1, 0], ms.nrows() // 2).astype(np.int32),
            )
            model[1::2, :, 1] *= 1j
            model[1::2, :, 2] *= -1j
        write_model(ms, model)

    if selection == "band":
        add_circular_band(ms_name)
        option = "msin.band=1"
        expected_pols = [b"RR", b"LL"]
    else:
        option = "msin.sort=true"
        expected_pols = [b"XX", b"YY"]

    run_dp3(
        [
            f"msin={ms_name}",
            option,
            "msout=",
            "steps=[cross_hand_phase_cal]",
            "cross_hand_phase_cal.h5parm=solutions.h5",
        ]
    )

    with h5py.File("solutions.h5") as h5:
        phase = h5["sol000/phase000"]
        np.testing.assert_allclose(
            phase["val"][..., 0], expected_phase, atol=1e-6
        )
        np.testing.assert_array_equal(phase["pol"], expected_pols)


def test_model_tracks_channel_step(run_in_tmp_path):
    """The model column is read at the channels that msin.chanstep selects."""
    untar(f"{tcf.RESOURCEDIR}/{MSIN}.tgz")
    expected_phase = 0.3
    with table(MSIN, readonly=False, ack=False) as ms:
        model = write_cross_hand_data(ms, expected_phase)
        # A cross-hand model phase that differs per channel, so that the
        # solution is wrong when other model channels are used.
        channel_phase = np.exp(1j * 0.4 * np.arange(model.shape[1]))
        model[:, :, 1] *= channel_phase
        model[:, :, 2] *= channel_phase.conj()
        data = model.copy()
        data[:, :, 1] *= np.exp(1j * expected_phase)
        data[:, :, 2] *= np.exp(-1j * expected_phase)
        ms.putcol("DATA", data)
        write_model(ms, model)

    run_dp3(
        [
            f"msin={MSIN}",
            "msin.startchan=1",
            "msin.chanstep=2",
            "msout=",
            "steps=[cross_hand_phase_cal]",
            "cross_hand_phase_cal.h5parm=solutions.h5",
        ]
    )

    with h5py.File("solutions.h5") as h5:
        phase = h5["sol000/phase000"]
        np.testing.assert_array_equal(phase["weight"], 1)
        np.testing.assert_allclose(
            phase["val"][..., 0], expected_phase, atol=1e-6
        )


def test_model_tracks_combined_subbands(run_in_tmp_path):
    untar(f"{tcf.RESOURCEDIR}/{MSIN}.tgz")
    expected_phases = [0.2, -0.5]
    for band, phase in enumerate(expected_phases):
        ms_name = f"band{band}.MS"
        run_dp3(
            [
                f"msin={MSIN}",
                f"msin.startchan={band * 4}",
                "msin.nchan=4",
                f"msout={ms_name}",
                "steps=[]",
            ]
        )
        with table(ms_name, readonly=False, ack=False) as ms:
            model = write_cross_hand_data(ms, phase, model_phase=0.8 * band)
            write_model(ms, model)

    run_dp3(
        [
            "msin=[band1.MS,band0.MS]",
            "msin.extradatacolumns=[MODEL_DATA]",
            "msout=",
            "steps=[cross_hand_phase_cal]",
            "cross_hand_phase_cal.h5parm=solutions.h5",
            "cross_hand_phase_cal.nchan=4",
        ]
    )

    with h5py.File("solutions.h5") as h5:
        phase = h5["sol000/phase000"]
        assert phase["freq"][0] < phase["freq"][1]
        np.testing.assert_array_equal(phase["weight"], 1)
        for band, expected in enumerate(expected_phases):
            np.testing.assert_allclose(
                phase["val"][0, band, :, 0, 0], expected, atol=1e-6
            )
