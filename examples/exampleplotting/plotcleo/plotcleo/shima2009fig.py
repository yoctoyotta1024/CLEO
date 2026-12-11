"""
----- CLEO -----
File: shima2009fig.py
Project: plotcleo
Created Date: Friday 17th November 2023
Author: Clara Bayley (CB)
Additional Contributors:
-----
License: BSD 3-Clause "New" or "Revised" License
https://opensource.org/licenses/BSD-3-Clause
-----
Copyright (c) 2023 MPI-M, Clara Bayley
-----
File Description:
functions for plotting similar to
figure 2(a) from Shima et al. 2009
"""

import awkward as ak
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import iv

from .pltdist import logr_distribution


def plot_validation_figure(
    witherr,
    time,
    superdrops,
    t2plts,
    domainvol,
    n_a,
    r_a,
    smoothsig,
    xlims=None,
    savename="",
    withgol=False,
):
    if xlims is None:
        xlims = [10, 5000]
    variables2slice = ["time", "radius", "xi"]
    superdrops_timeslice = superdrops.time_slice(
        t2plts, variables2slice, attach_time=True, time=time.secs, time_units="s"
    )

    nbins = 500
    non_nanradius = ak.nan_to_none(superdrops["radius"])
    rspan = [ak.min(non_nanradius), ak.max(non_nanradius)]

    fig, ax, ax_err = setup_validation_figure(witherr, xlims)

    for n in range(len(superdrops_timeslice.time())):
        t = superdrops_timeslice.time()[n]
        tlab = f"t = {t:.2f}" + superdrops_timeslice.time_units()
        c = "C" + str(n)

        if withgol:
            golsol, hcens = golovin_analytical(
                rspan, t, nbins, n_a, r_a, superdrops.RHO_L()
            )
            plot_golovin_analytical_solution(ax, hcens, golsol, n, c)

        radius = superdrops_timeslice["radius"][n]
        xi = superdrops_timeslice["xi"][n]
        hist, hcens = calc_massdens_distrib(
            rspan, nbins, domainvol, xi, radius, superdrops, smoothsig
        )

        if smoothsig:
            ax.plot(hcens, hist, label=tlab, color=c)
        else:
            ax.step(hcens, hist, label=tlab, where="mid", color=c)

        if witherr:
            golsol, hcens = golovin_analytical(
                rspan, t, nbins, n_a, r_a, superdrops.RHO_L()
            )
            diff = hist - golsol
            ax_err.plot(hcens, diff, c=c)

    ax.legend()

    fig.tight_layout()

    if savename != "":
        fig.savefig(savename, dpi=400, bbox_inches="tight", facecolor="w", format="png")
        print("Figure .png saved as: " + str(savename))

    return fig, ax


def plot_ensemble_validation_figure(
    witherr,
    times,
    ensemble,
    t2plts,
    domainvol,
    n_a,
    r_a,
    smoothsig,
    xlims=None,
    savename="",
    withgol=False,
    minshade=5,
):
    """like plot_validation_figure, but for an ensemble of runs (one per seed) in one plot.
    times and ensemble are lists with the time and superdrops of each run.
    Ensembles larger than minshade are drawn as their mean with mean +/- 1 std shaded,
    smaller ensembles as one line per run."""
    if xlims is None:
        xlims = [10, 5000]
    variables2slice = ["time", "radius", "xi"]
    sliced = [
        superdrops.time_slice(
            t2plts, variables2slice, attach_time=True, time=time.secs, time_units="s"
        )
        for time, superdrops in zip(times, ensemble)
    ]

    nbins = 500
    radii = [ak.nan_to_none(superdrops["radius"]) for superdrops in ensemble]
    rspan = [
        min(ak.min(r) for r in radii),
        max(ak.max(r) for r in radii),
    ]  # same bins for all runs

    fig, ax, ax_err = setup_validation_figure(witherr, xlims)
    isshaded = len(ensemble) > minshade
    RHO_L = ensemble[0].RHO_L()

    for n in range(len(sliced[0].time())):
        t = sliced[0].time()[n]
        tlab = f"t = {t:.2f}" + sliced[0].time_units()
        c = "C" + str(n)

        hists = []  # [run, bin]
        for superdrops_timeslice in sliced:
            hist, hcens = calc_massdens_distrib(
                rspan,
                nbins,
                domainvol,
                superdrops_timeslice["xi"][n],
                superdrops_timeslice["radius"][n],
                ensemble[0],
                smoothsig,
            )
            hists.append(hist)
        hists = np.asarray(hists)
        mean, std = hists.mean(axis=0), hists.std(axis=0)

        golsol, golcens = golovin_analytical(rspan, t, nbins, n_a, r_a, RHO_L)
        if withgol:
            plot_golovin_analytical_solution(ax, golcens, golsol, n, c)

        if isshaded:
            ax.plot(hcens, mean, label=tlab, color=c)
            ax.fill_between(hcens, mean - std, mean + std, color=c, alpha=0.3, lw=0)
        else:
            for i, hist in enumerate(hists):
                ax.plot(hcens, hist, label=tlab if i == 0 else None, color=c, lw=0.8)

        if witherr:
            if isshaded:
                ax_err.plot(hcens, mean - golsol, c=c)
                ax_err.fill_between(
                    hcens,
                    mean - std - golsol,
                    mean + std - golsol,
                    color=c,
                    alpha=0.3,
                    lw=0,
                )
            else:
                for hist in hists:
                    ax_err.plot(hcens, hist - golsol, c=c, lw=0.8)

    title = f"ensemble of {len(ensemble)} runs"
    if isshaded:
        title += ": mean (line) and mean $\\pm$ 1 std (shaded)"
    ax.set_title(title)
    ax.legend()

    fig.tight_layout()

    if savename != "":
        fig.savefig(savename, dpi=400, bbox_inches="tight", facecolor="w", format="png")
        print("Figure .png saved as: " + str(savename))

    return fig, ax


def setup_validation_figure(witherr, xlims):
    if witherr:
        gd = {"height_ratios": [5, 1]}
        fig, [ax, ax_err] = plt.subplots(
            ncols=1, nrows=2, figsize=(8, 7), gridspec_kw=gd
        )
    else:
        fig, ax = plt.subplots(ncols=1, nrows=1, figsize=(8, 6))

    ax.set_xscale("log")
    ax.set_xlim(xlims)
    ax.set_xlabel("radius, r, /\u03bcm")

    ax.set_ylabel("mass density distribution,\n g(lnR) /g m$^{-3}$ / unit lnR")
    ax.set_ylim([0, 1.8])

    if witherr:
        ax_err.set_xscale("log")
        ax_err.set_xlim(xlims)
        ax_err.set_xlabel("radius, r, /\u03bcm")
        ax.set_xlabel(None)
        ax.set_xticklabels([])

        ax_err.set_ylabel("error /g m$^{-3}$\n/ unit lnR")
        ax_err.set_ylim([-0.25, 0.25])

        return fig, ax, ax_err

    else:
        return fig, ax, []


def golovin_analytical(rspan, t, nbins, n_a, r_a, RHO_L):
    b = 1500
    rspan = [r / 1e6 for r in rspan]  # convert from microns to m

    if t < 1e-16:
        t = 1e-10

    hedgs = np.linspace(
        np.log(rspan[0]), np.log(rspan[1]), nbins + 1
    )  # edges to lnr bins
    hcens = (hedgs[1:] + hedgs[:-1]) / 2  # lnr bin centres
    r = np.exp(hcens)

    vol_a = 4 / 3 * np.pi * r_a**3
    x = 4 / 3 * np.pi * r**3 / vol_a
    tau = 1 - np.exp(-b * n_a * vol_a * t)
    bsl_exp = iv(1, 2 * x * np.sqrt(tau)) * np.exp(-(1 + tau) * x)
    asym = 1 / (2 * np.sqrt(np.pi * x)) * np.exp(x * (2 * np.sqrt(tau) - 1 - tau))
    np.nan_to_num(bsl_exp, copy=False, nan=asym, posinf=asym, neginf=np.inf)

    phi = (1 - tau) / (x * np.sqrt(tau)) * bsl_exp
    n = n_a / vol_a * phi
    # dv_dlnR = 4/3*np.pi*((rwdths[1:])**3-(rwdths[:-1])**3)/hwdths
    dv_dlnR = 3 * (4 / 3 * np.pi * r**3)
    massdens = (
        n * RHO_L * (4 / 3 * np.pi * r**3) * dv_dlnR
    )  # mass density as if water [Kg m^-3 /unit lnR]]

    return massdens * 1000, r * 1e6  # units: [g m^-3 /unit lnR] , [microns]


def plot_golovin_analytical_solution(ax, hcens, golsol, n, c):
    if n == 0:
        # add legend to analytical solution
        glab = "analytical solution"
        ax.plot(hcens, golsol, label=glab, color="k", linestyle="--")

    ax.plot(hcens, golsol, label=None, color=c, linestyle="--")

    return ax


def calc_massdens_distrib(rspan, nbins, domainvol, xi, radius, superdrops, smoothsig):
    m_asif_water = (
        superdrops.vol(radius) * superdrops.RHO_L()
    )  # superdrops mass as if water [g]
    weights = xi * m_asif_water * 1000 / domainvol  # real droplets [g/m^3]

    hist, _hedges, hcens = logr_distribution(
        rspan, nbins, radius, weights, perlogR=True, smooth=smoothsig
    )

    return hist, hcens
