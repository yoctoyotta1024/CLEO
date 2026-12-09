"""
Copyright (c) 2026 MPI-M, Clara Bayley


----- CLEO -----
File: collision_prob_plots.py
Project: tests
Created Date: Wednesday 9th December 2026
Author: Clara Bayley (CB)
Additional Contributors:
-----
License: BSD 3-Clause "New" or "Revised" License
https://opensource.org/licenses/BSD-3-Clause
-----
File Description:
Helpers shared by the pytests which check and plot data written by CLEO's C++ unit tests of the
collision(-coalescence) probabilities (tests/cpp/superdrops/collisions/), e.g. to load that data
and to plot a colourmap of the collision probability for pairs of droplets.
"""

import os
from pathlib import Path

import numpy as np
import pytest

CPP_TESTS_DIR_DEFAULT = Path("build") / "tests" / "cpp"


def load_cpp_unit_test_csv(envvar, filename):
    """Returns path and data of a .csv file written by CLEO's C++ unit tests, or skips the test
    if it doesn't exist. Path is given by the environment variable 'envvar' (default:
    build/tests/cpp/[filename])."""
    csv = Path(os.environ.get(envvar, CPP_TESTS_DIR_DEFAULT / filename))
    if not csv.is_file():
        pytest.skip(f"no data from CLEO's C++ unit tests at {csv}")
    return csv, np.genfromtxt(csv, delimiter=",", names=True)


def plot_collision_probability_colourmap(data, title, savename):
    """Plots log10 of the collision probability, prob_jk, of pairs of droplets with radii r1
    and r2 for delta_t = 1 s and delta_vol = 1 m^3 (i.e. the kernel [m^3 s^-1]) as written by
    collision_test_helpers::write_collision_probability_csv. Zero probabilities are left blank
    and the colourbar spans 10 orders of magnitude below the maximum."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    r1 = np.unique(data["r1_microns"])
    r2 = np.unique(data["r2_microns"])
    prob = data["prob_jk"].reshape(r1.size, r2.size)  # rows have constant r1
    logprob = np.ma.masked_less_equal(prob, 0.0)
    logprob = np.ma.log10(logprob)

    fig, ax = plt.subplots(figsize=(6, 5))
    vmax = logprob.max()
    pcm = ax.pcolormesh(
        r1, r2, logprob.T, cmap="viridis", shading="nearest", vmin=vmax - 10, vmax=vmax
    )
    fig.colorbar(
        pcm,
        ax=ax,
        label=r"log$_{10}$ [prob$_{jk}$], $\delta t$ = 1 s, $\delta V$ = 1 m$^3$",
    )
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_aspect("equal")
    ax.set_xlabel(r"r$_1$ ($\mu$m)")
    ax.set_ylabel(r"r$_2$ ($\mu$m)")
    ax.set_title(title)

    fig.savefig(savename, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return savename
