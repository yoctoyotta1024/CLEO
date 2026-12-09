"""
Copyright (c) 2026 MPI-M, Clara Bayley


----- CLEO -----
File: test_berry1967.py
Project: tests
Created Date: Wednesday 9th December 2026
Author: Clara Bayley (CB)
Additional Contributors:
-----
License: BSD 3-Clause "New" or "Revised" License
https://opensource.org/licenses/BSD-3-Clause
-----
File Description:
Plots Fig. 9 of Berry 1967 (J. Atmos. Sci., 24, 688-701) and a colourmap of the collision
probability for pairs of droplets using CLEO's BerryHydroProb kernel, and checks the kernel
against Berry 1967 eqn (9a,b) and the Appendix. The data are written by CLEO's C++ unit tests
"BerryHydroProb.WriteFigure9Data" and "BerryHydroProb.WriteCollisionProbabilityData"
(tests/cpp/superdrops/collisions/test_berryhydroprob.cpp), so these tests are skipped unless
that data exists. Their paths are given by the environment variables CLEO_BERRY1967_FIG9_CSV
and CLEO_BERRY1967_COLLPROB_CSV (defaults: build/tests/cpp/berry1967_[fig9/collprob].csv).
"""

import numpy as np
import pytest

from tests.collision_prob_plots import (
    load_cpp_unit_test_csv,
    plot_collision_probability_colourmap,
)


def berry1967_linear_efficiency(r_microns, rs_microns):
    """Berry 1967 Appendix: linear collision efficiency, Y_c, of a collector with radius r
    [micro-m] for collected droplets with radius rs [micro-m], with constants for Shafrir and
    Neiburger 1963. Negative values are set to zero."""
    A, B, D1, D2, E1, E2 = 1.0, 1.0, -27.0, 1.65, -58.0, 1.9
    F1, F2, G1, G2, G3, Mf, Mg = 15.0, 1.13, 16.7, 1.0, 0.004, 4.0, 8.0
    r, p = r_microns, rs_microns / r_microns
    D, E = D1 / r**D2, E1 / r**E2
    F = (F1 / r) ** Mf + F2
    G = (G1 / r) ** Mg + G2 + G3 * r
    with np.errstate(divide="ignore", over="ignore", invalid="ignore"):
        Yc = A + B * p + D / p**F + E / (1.0 - p) ** G
    return np.where(np.isfinite(Yc) & (Yc > 0.0), Yc, 0.0)


@pytest.fixture
def fig9_data():
    return load_cpp_unit_test_csv("CLEO_BERRY1967_FIG9_CSV", "berry1967_fig9.csv")


@pytest.fixture
def collprob_data():
    return load_cpp_unit_test_csv(
        "CLEO_BERRY1967_COLLPROB_CSV", "berry1967_collprob.csv"
    )


def test_berry1967_collision_efficiency_matches_appendix(fig9_data):
    """E_c = Y_c^2 * r^2 / (r + rs)^2, (Berry 1967 eqn (9a,b))"""
    _, data = fig9_data
    r, rs = data["r_microns"], data["rs_microns"]
    expected = berry1967_linear_efficiency(r, rs) ** 2 * (r / (r + rs)) ** 2
    np.testing.assert_allclose(data["Ec"], expected, rtol=1e-8, atol=1e-12)


def test_berry1967_kernel_matches_equation9(fig9_data):
    """V = pi * (r + rs)^2 * E_c * |v_r - v_rs|, (Berry 1967 eqn (9b)) in [cm^3 s^-1]"""
    _, data = fig9_data
    sumr_cm = (data["r_microns"] + data["rs_microns"]) * 1e-4
    vdiff_cm = np.abs(data["v_r_m_per_s"] - data["v_rs_m_per_s"]) * 1e2
    expected = np.pi * sumr_cm**2 * data["Ec"] * vdiff_cm
    np.testing.assert_allclose(data["K_cm3_per_s"], expected, rtol=1e-8, atol=1e-30)


def test_berry1967_kernel_figure9_features(fig9_data):
    """kernel is zero for rs = r and, for the 20 micro-m collector, for small rs (Fig. 9)"""
    _, data = fig9_data
    r, rs, K = data["r_microns"], data["rs_microns"], data["K_cm3_per_s"]
    assert np.all(K >= 0.0)
    assert np.all(K[rs == r] == 0.0)
    assert np.all(K[(r == 20.0) & (rs < 5.0)] == 0.0)
    for collector in np.unique(r):
        assert np.any(K[r == collector] > 0.0)


def test_plot_berry1967_figure9(fig9_data):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    csv, data = fig9_data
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
    ax.set_title("Berry 1967 Fig. 9, hydrodynamic capture")
    ax.legend(title="collector radius, r", loc="upper left", fontsize="small")

    savename = csv.parent / "berry1967_fig9.png"
    fig.savefig(savename, dpi=200, bbox_inches="tight")
    plt.close(fig)
    assert savename.is_file()


def test_plot_berry1967_collision_probability(collprob_data):
    csv, data = collprob_data
    savename = plot_collision_probability_colourmap(
        data, "BerryHydroProb (Berry 1967)", csv.parent / "berry1967_collprob.png"
    )
    assert savename.is_file()
