"""
Copyright (c) 2026 MPI-M, Clara Bayley


----- CLEO -----
File: test_consteffhydro.py
Project: tests
Created Date: Wednesday 9th December 2026
Author: Clara Bayley (CB)
Additional Contributors:
-----
License: BSD 3-Clause "New" or "Revised" License
https://opensource.org/licenses/BSD-3-Clause
-----
File Description:
Plots Fig. 4 of Berry 1967 (J. Atmos. Sci., 24, 688-701), i.e. the "geometric sweep-out" kernel
(E_c = 1), and a colourmap of the collision probability for pairs of droplets using CLEO's
ConstEffHydroProb kernel with a collision efficiency of 1, and checks the kernel against
Berry 1967 eqn (9a,b). The data are written by CLEO's C++ unit tests
"ConstEffHydroProb.WriteBerry1967Figure4Data" and "ConstEffHydroProb.WriteCollisionProbabilityData"
(tests/cpp/superdrops/collisions/test_consteffhydroprob.cpp), so these tests are skipped unless
that data exists. Their paths are given by the environment variables
CLEO_CONSTEFFHYDRO_FIG4_CSV and CLEO_CONSTEFFHYDRO_COLLPROB_CSV
(defaults: build/tests/cpp/consteffhydro_[berry1967_fig4/collprob].csv).
"""

import numpy as np
import pytest

from tests.collision_prob_plots import (
    load_cpp_unit_test_csv,
    plot_collision_probability_colourmap,
)


@pytest.fixture
def fig4_data():
    return load_cpp_unit_test_csv(
        "CLEO_CONSTEFFHYDRO_FIG4_CSV", "consteffhydro_berry1967_fig4.csv"
    )


@pytest.fixture
def collprob_data():
    return load_cpp_unit_test_csv(
        "CLEO_CONSTEFFHYDRO_COLLPROB_CSV", "consteffhydro_collprob.csv"
    )


def test_consteffhydro_kernel_matches_geometric_sweepout(fig4_data):
    """V = pi * r^2 * Y_c^2 * |v_r - v_rs| with Y_c = 1 + rs/r, (Berry 1967 eqn (9a) and
    Fig. 4), equivalent to eqn (9b) with E_c = 1, in [cm^3 s^-1]"""
    _, data = fig4_data
    r_cm, rs_cm = data["r_microns"] * 1e-4, data["rs_microns"] * 1e-4
    Yc = 1.0 + rs_cm / r_cm
    vdiff_cm = np.abs(data["v_r_m_per_s"] - data["v_rs_m_per_s"]) * 1e2
    expected = np.pi * r_cm**2 * Yc**2 * vdiff_cm
    np.testing.assert_allclose(data["K_cm3_per_s"], expected, rtol=1e-8, atol=1e-30)


def test_consteffhydro_kernel_figure4_features(fig4_data):
    """kernel is positive for rs < r and zero for rs = r (Fig. 4)"""
    _, data = fig4_data
    r, rs, K = data["r_microns"], data["rs_microns"], data["K_cm3_per_s"]
    assert np.all(K[rs < r] > 0.0)
    assert np.all(K[rs == r] == 0.0)


def test_plot_consteffhydro_berry1967_figure4(fig4_data):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    csv, data = fig4_data
    r, rs, K = data["r_microns"], data["rs_microns"], data["K_cm3_per_s"]

    fig, ax = plt.subplots(figsize=(5, 6))
    for collector in np.unique(r):
        idx = r == collector
        ax.plot(
            rs[idx],
            np.ma.masked_less_equal(K[idx], 0.0),
            label=rf"{collector:g} $\mu$m",
        )
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(4, 400)
    ax.set_ylim(1e-6, 1)
    ax.set_xlabel(r"r$_s$ ($\mu$m)")
    ax.set_ylabel(r"V (cm$^3$ s$^{-1}$)")
    ax.set_title(r"Berry 1967 Fig. 4, geometric sweep-out (E$_c$ = 1)")
    ax.legend(title="collector radius, r", loc="upper left", fontsize="small")

    savename = csv.parent / "consteffhydro_berry1967_fig4.png"
    fig.savefig(savename, dpi=200, bbox_inches="tight")
    plt.close(fig)
    assert savename.is_file()


def test_plot_consteffhydro_collision_probability(collprob_data):
    csv, data = collprob_data
    savename = plot_collision_probability_colourmap(
        data,
        "ConstEffHydroProb (collision efficiency = 1)",
        csv.parent / "consteffhydro_collprob.png",
    )
    assert savename.is_file()
