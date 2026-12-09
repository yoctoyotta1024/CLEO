"""
Copyright (c) 2026 MPI-M, Clara Bayley


----- CLEO -----
File: test_long1974_fig9.py
Project: tests
Created Date: Tuesday 8th December 2026
Author: Clara Bayley (CB)
Additional Contributors:
-----
License: BSD 3-Clause "New" or "Revised" License
https://opensource.org/licenses/BSD-3-Clause
-----
File Description:
Plots Fig. 9 of Long 1974 (J. Atmos. Sci., 31, 1040-1052) using CLEO's Long1974Prob kernel and
checks it against Long 1974 eqn (11a,b). The kernel values are written by CLEO's C++ unit test
"Long1974Prob.WriteFigure9Data" (tests/cpp/superdrops/collisions/test_long1974prob.cpp), so
this test is skipped unless that data file exists. Its path is given by the environment
variable CLEO_LONG1974_FIG9_CSV (default: build/tests/cpp/long1974_fig9.csv). Also plots a
colourmap of the collision probability for pairs of droplets from the data written by
"Long1974Prob.WriteCollisionProbabilityData", whose path is given by the environment variable
CLEO_LONG1974_COLLPROB_CSV (default: build/tests/cpp/long1974_collprob.csv).
"""

import os
from pathlib import Path

import numpy as np
import pytest

from tests.collision_prob_plots import (
    load_cpp_unit_test_csv,
    plot_collision_probability_colourmap,
)

CSV_DEFAULT = Path("build") / "tests" / "cpp" / "long1974_fig9.csv"


def long1974_eqn11(R_microns, r_microns):
    """Long 1974 eqn (11a,b) [cm^3 s^-1] for droplets with volumes x and y [cm^3], where x is
    the volume of the larger droplet, which has radius R [micro-m]."""
    x = 4.0 / 3.0 * np.pi * (R_microns * 1e-4) ** 3
    y = 4.0 / 3.0 * np.pi * (r_microns * 1e-4) ** 3
    return np.where(R_microns <= 50.0, 9.44e9 * (x**2 + y**2), 5.78e3 * (x + y))


@pytest.fixture
def fig9_data():
    csv = Path(os.environ.get("CLEO_LONG1974_FIG9_CSV", CSV_DEFAULT))
    if not csv.is_file():
        pytest.skip(f"no Long1974Prob data from CLEO's C++ unit tests at {csv}")
    data = np.genfromtxt(csv, delimiter=",", names=True)
    return csv, data


def test_long1974_kernel_matches_equation11(fig9_data):
    _, data = fig9_data
    R, r = data["R_microns"], data["r_microns"]
    np.testing.assert_allclose(r / R, 0.5)  # Fig. 9 is for r/R = 0.5
    np.testing.assert_allclose(
        data["K_long1974_cm3_per_s"], long1974_eqn11(R, r), rtol=1e-8
    )


def test_long1974_kernel_figure9_values(fig9_data):
    """log10(K [cm^3 s^-1]) of eqn (11) at the ends of Fig. 9 and either side of R = 50 micro-m"""
    _, data = fig9_data
    R = data["R_microns"]
    logK = np.log10(data["K_long1974_cm3_per_s"])
    assert logK[0] == pytest.approx(-6.774, abs=1e-3)  # R = 10 micro-m
    assert logK[-1] == pytest.approx(1.435, abs=1e-3)  # R = 1000 micro-m
    assert np.all(np.diff(logK[R <= 50.0]) > 0)  # increases with R ...
    assert np.all(np.diff(logK[R > 50.0]) > 0)
    # ... with a small jump up at R = 50 micro-m (0.11 in log10(K) at exactly R = 50 micro-m,
    # plus the increase between the neighbouring radii in the data, here about 0.06)
    jump = logK[R > 50.0][0] - logK[R <= 50.0][-1]
    assert 0.0 < jump < 0.25


def test_plot_long1974_figure9(fig9_data):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    csv, data = fig9_data
    R = data["R_microns"]
    small, large = R <= 50.0, R > 50.0

    fig, ax = plt.subplots(figsize=(5, 5))
    ax.plot(
        R,
        np.log10(data["K_simmel_cm3_per_s"]),
        color="k",
        linewidth=2,
        label="SimmelHydroProb (stand-in for Long's actual kernel)",
    )
    ax.plot(
        R[small],
        np.log10(data["K_long1974_cm3_per_s"][small]),
        color="C0",
        label=r"Long1974Prob: $9.44\times10^9 (x^2+y^2)$, (2.3)",
    )
    ax.plot(
        R[large],
        np.log10(data["K_long1974_cm3_per_s"][large]),
        color="C1",
        label=r"Long1974Prob: $5.78\times10^3 (x+y)$, (1.6)",
    )
    ax.set_xscale("log")
    ax.set_xlim(10, 1000)
    ax.set_ylim(-8, 2)
    ax.set_xlabel(r"R ($\mu$m)")
    ax.set_ylabel(r"log$_{10}$ [collection kernel (cm$^3$ s$^{-1}$)]")
    ax.set_title("Long 1974 Fig. 9, r/R = 0.5")
    ax.legend(loc="lower right", fontsize="small")

    savename = csv.parent / "long1974_fig9.png"
    fig.savefig(savename, dpi=200, bbox_inches="tight")
    plt.close(fig)
    assert savename.is_file()


@pytest.fixture
def collprob_data():
    return load_cpp_unit_test_csv("CLEO_LONG1974_COLLPROB_CSV", "long1974_collprob.csv")


def test_long1974_collision_probability_matches_equation11(collprob_data):
    """prob_jk for delta_t = 1 s and delta_vol = 1 m^3 is the kernel [m^3 s^-1]"""
    _, data = collprob_data
    R = np.maximum(data["r1_microns"], data["r2_microns"])
    r = np.minimum(data["r1_microns"], data["r2_microns"])
    np.testing.assert_allclose(data["prob_jk"] * 1e6, long1974_eqn11(R, r), rtol=1e-8)


def test_plot_long1974_collision_probability(collprob_data):
    csv, data = collprob_data
    savename = plot_collision_probability_colourmap(
        data, "Long1974Prob (Long 1974 eqn (11))", csv.parent / "long1974_collprob.png"
    )
    assert savename.is_file()
