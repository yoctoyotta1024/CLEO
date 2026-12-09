"""
Copyright (c) 2026 MPI-M, Clara Bayley


----- CLEO -----
File: test_simmel2002.py
Project: tests
Created Date: Wednesday 9th December 2026
Author: Clara Bayley (CB)
Additional Contributors:
-----
License: BSD 3-Clause "New" or "Revised" License
https://opensource.org/licenses/BSD-3-Clause
-----
File Description:
Plots the terminal velocity and hydrodynamic kernel of Simmel et al. 2002 (Atmos. Res., 61,
135-148) using CLEO's SimmelHydroProb, and a colourmap of its collision probability for pairs of
droplets, and checks them against Simmel et al. 2002 eqns (12), (13) and (14) and Table 2. The
kernel is plotted for the same collectors as Fig. 9 of Berry 1967 for comparison with
test_berry1967.py. The data are written by CLEO's C++ unit tests
"SimmelHydroProb.WriteTerminalVelocityData", "SimmelHydroProb.WriteKernelData" and
"SimmelHydroProb.WriteCollisionProbabilityData"
(tests/cpp/superdrops/collisions/test_simmelhydroprob.cpp), so these tests are skipped unless
that data exists. Their paths are given by the environment variables CLEO_SIMMEL2002_TERMV_CSV,
CLEO_SIMMEL2002_KERNEL_CSV and CLEO_SIMMEL2002_COLLPROB_CSV
(defaults: build/tests/cpp/simmel2002_[terminalvelocity/kernel/collprob].csv).
"""

import numpy as np
import pytest

from tests.collision_prob_plots import (
    load_cpp_unit_test_csv,
    plot_collision_probability_colourmap,
)

RHO_L = 998.203  # density of liquid water [kg m^-3] (as in CLEO)


def simmel2002_terminal_velocity(radius_microns):
    """Simmel et al. 2002 eqn (14) and Table 2: v = alpha * x^beta [cm/s] for droplet mass x [g].
    Returns v [m/s]."""
    radius = np.asarray(radius_microns) * 1e-6  # [m]
    x = 4.0 / 3.0 * np.pi * RHO_L * radius**3 * 1e3  # [g]
    v = np.select(
        [radius < 6.7215e-5, radius < 7.5582e-4, radius < 1.73892e-3],
        [
            4.5795e5 * x ** (2.0 / 3.0),
            4.962e3 * x ** (1.0 / 3.0),
            1.732e3 * x ** (1.0 / 6.0),
        ],
        default=9.17e2,
    )
    return v / 100.0  # [m/s]


def simmel2002_collision_efficiency(R_microns, r_microns):
    """Simmel et al. 2002 eqn (13): Long's collision efficiency, E = 1 for R >= 50 micro-m,
    otherwise E = max(4.5e4 * R^2 * (1 - 3e-4/r), 1e-3) for radii R >= r in [cm]."""
    R, r = R_microns * 1e-4, r_microns * 1e-4  # [cm]
    eff = np.maximum(4.5e4 * R**2 * (1.0 - 3e-4 / r), 1e-3)
    return np.where(R_microns >= 50.0, 1.0, eff)


@pytest.fixture
def termv_data():
    return load_cpp_unit_test_csv(
        "CLEO_SIMMEL2002_TERMV_CSV", "simmel2002_terminalvelocity.csv"
    )


@pytest.fixture
def kernel_data():
    return load_cpp_unit_test_csv("CLEO_SIMMEL2002_KERNEL_CSV", "simmel2002_kernel.csv")


@pytest.fixture
def collprob_data():
    return load_cpp_unit_test_csv(
        "CLEO_SIMMEL2002_COLLPROB_CSV", "simmel2002_collprob.csv"
    )


def test_simmel2002_terminal_velocity_matches_equation14(termv_data):
    _, data = termv_data
    expected = simmel2002_terminal_velocity(data["radius_microns"])
    np.testing.assert_allclose(data["v_simmel_m_per_s"], expected, rtol=1e-8)


def test_simmel2002_kernel_matches_equations12_and_13(kernel_data):
    """V = pi * (r + rs)^2 * E * |v_r - v_rs| in [cm^3 s^-1]. Collectors with r = 50 micro-m
    are excluded because their radius in CLEO may be rounded to just below the threshold
    of eqn (13)."""
    _, data = kernel_data
    at_threshold = np.isclose(data["r_microns"], 50.0, rtol=1e-12, atol=0.0)
    data = data[~at_threshold]
    r, rs = data["r_microns"], data["rs_microns"]
    np.testing.assert_allclose(
        data["v_r_m_per_s"], simmel2002_terminal_velocity(r), rtol=1e-8
    )
    np.testing.assert_allclose(
        data["v_rs_m_per_s"], simmel2002_terminal_velocity(rs), rtol=1e-8
    )
    sumr_cm = (r + rs) * 1e-4
    vdiff_cm = np.abs(data["v_r_m_per_s"] - data["v_rs_m_per_s"]) * 1e2
    expected = np.pi * sumr_cm**2 * simmel2002_collision_efficiency(r, rs) * vdiff_cm
    np.testing.assert_allclose(data["K_cm3_per_s"], expected, rtol=1e-8, atol=1e-30)


def test_plot_simmel2002_terminal_velocity(termv_data):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    csv, data = termv_data
    radius = data["radius_microns"]

    fig, ax = plt.subplots(figsize=(6, 4.5))
    ax.plot(radius, data["v_simmel_m_per_s"], label="Simmel et al. 2002")
    ax.plot(
        radius,
        data["v_rogersgk_m_per_s"],
        linestyle="--",
        label="Rogers et al. 1993 (Gunn and Kinzer 1949)",
    )
    for threshold in [67.215, 755.82, 1738.92]:  # Simmel et al. 2002 Table 2
        ax.axvline(threshold, color="grey", linewidth=0.5, linestyle=":")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"radius ($\mu$m)")
    ax.set_ylabel(r"terminal velocity (m s$^{-1}$)")
    ax.set_title("Simmel et al. 2002 eqn (14) and Table 2")
    ax.legend(fontsize="small")

    savename = csv.parent / "simmel2002_terminalvelocity.png"
    fig.savefig(savename, dpi=200, bbox_inches="tight")
    plt.close(fig)
    assert savename.is_file()


def test_plot_simmel2002_kernel(kernel_data):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    csv, data = kernel_data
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
    ax.set_title("Simmel et al. 2002 kernel\n(collectors as in Berry 1967 Fig. 9)")
    ax.legend(title="collector radius, r", loc="upper left", fontsize="small")

    savename = csv.parent / "simmel2002_kernel.png"
    fig.savefig(savename, dpi=200, bbox_inches="tight")
    plt.close(fig)
    assert savename.is_file()


def test_plot_simmel2002_collision_probability(collprob_data):
    csv, data = collprob_data
    savename = plot_collision_probability_colourmap(
        data,
        "SimmelHydroProb (Simmel et al. 2002)",
        csv.parent / "simmel2002_collprob.png",
    )
    assert savename.is_file()
