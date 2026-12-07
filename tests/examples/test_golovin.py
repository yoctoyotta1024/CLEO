"""
Copyright (c) 2026 MPI-M


----- CLEO -----
File: test_golovin.py
Project: tests
Created Date: Monday 7th December 2026
-----
License: BSD 3-Clause "New" or "Revised" License
https://opensource.org/licenses/BSD-3-Clause
-----
File Description:
RMS error of the Golovin runs (one per seed) against the analytical solution.
Uses the same functions as shima2009_plotting.py. Skipped unless CLEO_BUILD is set,
so `pytest tests/` without the runs skips it. Run from the CLEO folder with:
CLEO_BUILD=build PYTHONPATH=examples/exampleplotting/plotcleo uv run pytest tests/examples/test_golovin.py -s
"""

import os
from pathlib import Path

import numpy as np
import pytest

if "CLEO_BUILD" not in os.environ:
    pytest.skip(
        "set CLEO_BUILD to the folder with the golovin runs", allow_module_level=True
    )

from plotcleo.shima2009fig import (
    calc_massdens_distrib,
    golovin_analytical,
)

from cleopy.sdmout_src import pygbxsdat, pysetuptxt, pyzarr

BUILD = Path(os.environ["CLEO_BUILD"])  # where the bin_1_seed* runs are
GRID = BUILD / "share" / "shima2009_dimlessGBxboundaries.dat"
# [s], the times in Clara's plot (t=0 is the input, so skipped)
TIMES = [1200, 2400, 3600]
THRESHOLD = 0.25  # [g m^-3 / unit lnR], loose for now: the range of Clara's error panel

# same values as shima2009_plotting.py for the golovin kernel
N_A = 2**23  # total no. conc of real droplets [m^-3]
R_A = 30.531e-6  # peak of volume exponential distribution [m]
SMOOTHSIGCONST = 0.62
RSPAN = [10, 5000]  # [µm], fixed so every run and time uses the same bins
NBINS = 500


def rms_errors(run):
    """RMS of (CLEO - analytical) mass density at each time in TIMES for one run folder"""
    setupfile = run / "shima2009_golovin_setup.txt"
    dataset = run / "shima2009_golovin_sol.zarr"

    config = pysetuptxt.get_config(setupfile, nattrs=3, isprint=False)
    consts = pysetuptxt.get_consts(setupfile, isprint=False)
    gbxs = pygbxsdat.get_gridboxes(GRID, consts["COORD0"], isprint=False)
    time = pyzarr.get_time(dataset)
    superdrops = pyzarr.get_supers(dataset, consts)
    smoothsig = SMOOTHSIGCONST * config["maxnsupers"] ** (-1 / 5)

    sliced = superdrops.time_slice(
        TIMES,
        ["time", "radius", "xi"],
        attach_time=True,
        time=time.secs,
        time_units="s",
    )

    rms = []
    for n, t in enumerate(sliced.time()):
        cleo, _ = calc_massdens_distrib(
            RSPAN,
            NBINS,
            gbxs["domainvol"],
            sliced["xi"][n],
            sliced["radius"][n],
            superdrops,
            smoothsig,
        )
        exact, _ = golovin_analytical(RSPAN, t, NBINS, N_A, R_A, superdrops.RHO_L())
        rms.append(np.sqrt(np.mean((cleo - exact) ** 2)))
    return rms


def write_table(runs, table):
    """markdown table: one row per run, then mean ± std. Printed, saved, and put on the Summary page"""
    lines = ["| run | " + " | ".join(f"t={t}s" for t in TIMES) + " |"]
    lines.append("|---" * (len(TIMES) + 1) + "|")
    for run, row in zip(runs, table):
        lines.append(f"| {run.name} | " + " | ".join(f"{x:.4f}" for x in row) + " |")
    mean, std = table.mean(axis=0), table.std(axis=0)
    lines.append(
        "| **mean ± std** | "
        + " | ".join(f"{m:.4f} ± {s:.4f}" for m, s in zip(mean, std))
        + " |"
    )
    text = "## Golovin RMS error [g m^-3 / unit lnR]\n\n" + "\n".join(lines) + "\n"

    print(text)
    (BUILD / "rms_golovin.md").write_text(text)
    summary = os.environ.get("GITHUB_STEP_SUMMARY")  # only set in CI
    if summary:
        with open(summary, "a") as f:
            f.write(text)


@pytest.fixture(scope="module")
def table():
    """RMS of every run at every time, computed once for all tests"""
    runs = sorted(BUILD.glob("bin_1_seed*"), key=lambda r: int(r.name.split("seed")[1]))
    assert runs, f"no runs found in {BUILD}"
    table = np.array([rms_errors(run) for run in runs])  # [run, time]
    write_table(runs, table)
    return table


@pytest.mark.parametrize("n, t", enumerate(TIMES))
def test_mean_rms_below_threshold(table, n, t):
    mean = table[:, n].mean()
    assert mean < THRESHOLD, f"t={t}s: mean RMS {mean:.4f} >= {THRESHOLD}"
