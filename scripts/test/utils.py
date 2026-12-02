# Copyright (C) 2021 ASTRON (Netherlands Institute for Radio Astronomy)
# SPDX-License-Identifier: GPL-3.0-or-later

import ctypes
import os
import subprocess
from subprocess import Popen, check_call, check_output, run

import pytest
from testconfig import DP3EXE, HAVE_GPU_PREDICTION, TAQLEXE

COMMON_DP3_ARGUMENTS = ["checkparset=1", "numthreads=1"]


@pytest.fixture(params=[False, True], ids=["cpu", "gpu"])
def use_gpu_prediction(request):
    if not request.param:
        return False
    if not HAVE_GPU_PREDICTION:
        pytest.skip("GPU prediction was not built")

    try:
        cuda = ctypes.CDLL("libcuda.so.1")
    except OSError:
        pytest.skip("CUDA driver is unavailable")

    # Query the driver directly so the probe honors CUDA_VISIBLE_DEVICES.
    status = cuda.cuInit(0)
    if status != 0:
        pytest.skip(f"CUDA is unavailable (cuInit returned {status})")
    count = ctypes.c_int()
    status = cuda.cuDeviceGetCount(ctypes.byref(count))
    if status != 0:
        pytest.skip(f"CUDA device query failed (error {status})")
    if count.value == 0:
        pytest.skip("No CUDA device is visible")
    return True


def assert_taql(command, expected_rows=0):
    result = (
        subprocess.check_output([TAQLEXE, "-noph", "-nopa", command])
        .decode()
        .strip()
    )
    assert result == f"select result of {expected_rows} rows"


def untar(source):
    if not os.path.isfile(source):
        raise IOError(
            f"Not able to find {source} containing test input files."
        )
    subprocess.check_call(["tar", "xf", source])


def get_taql_result(command):
    """Get the output of a taql command"""
    result = (
        subprocess.check_output([TAQLEXE, "-noph", "-nopr", command])
        .decode()
        .strip()
    )
    return result


@pytest.fixture()
def run_in_tmp_path(tmp_path):
    """
    Creates a temporary directory, runs the test in it, and removes the
    directory.
    """
    # 'tmp_path' is a base fixture from Pytest that already
    # does everything else, including cleaning up.
    os.chdir(tmp_path)


def run_dp3(arguments, must_fail=False):
    """
    Run DP3 with the given arguments.
    Prepend common DP3 test arguments (checkparset=1, numthreads=1).
    For testing DP3 with multiple threads, add numthreads=<N> to the arguments.
    """
    all_arguments = COMMON_DP3_ARGUMENTS + arguments
    print("DP3 " + " ".join(all_arguments))
    result = run([DP3EXE] + all_arguments, stdout=subprocess.PIPE)
    if must_fail:
        assert result.returncode != 0
    elif result.returncode != 0:
        # The output is shortened and not well displayed in an exception, so
        # the output is explicitly printed:
        stdout_string = result.stdout.decode("utf-8")
        print(f"DP3 failed. Output was:\n{stdout_string}")
        raise subprocess.CalledProcessError(
            result.returncode,
            cmd="DP3 " + " ".join(all_arguments),
            output=result.stdout,
        )
    return result.stdout


def run_dp3_with_gpu(arguments, use_gpu_prediction, step="ddecal"):
    if use_gpu_prediction:
        arguments = arguments + [
            f"{step}.usegpuprediction=true",
            "verbosity=verbose",
        ]
    output = run_dp3(arguments)


def spawn_dp3(arguments):
    """
    Run DP3 with the given arguments in the background.
    Prepend common DP3 test arguments (checkparset=1, numthreads=1).
    For testing DP3 with multiple threads, add numthreads=<N> to the arguments.
    """
    all_arguments = COMMON_DP3_ARGUMENTS + arguments
    print("DP3 " + " ".join(all_arguments))
    child = Popen(
        [DP3EXE] + all_arguments,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    return child
