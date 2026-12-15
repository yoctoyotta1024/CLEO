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
    minshade=5,
):
    """time and superdrops are of one run, or lists with one per run of an ensemble.
    Ensembles larger than minshade are drawn as their mean with mean +/- 1 std shaded,
    smaller ones as one line per run."""
    if xlims is None:
        xlims = [10, 5000]
    time_runs = time if isinstance(time, list) else [time]
    superdrops_runs = superdrops if isinstance(superdrops, list) else [superdrops]

    variables2slice = ["time", "radius", "xi"]
    timeslices = [
        sd.time_slice(
            t2plts, variables2slice, attach_time=True, time=t.secs, time_units="s"
        )
        for t, sd in zip(time_runs, superdrops_runs)
    ]

    nbins = 500
    radii = [ak.nan_to_none(sd["radius"]) for sd in superdrops_runs]
    rspan = [
        min(ak.min(r) for r in radii),
        max(ak.max(r) for r in radii),
    ]  # same bins for all runs
    RHO_L = superdrops_runs[0].RHO_L()
    isshaded = len(superdrops_runs) > minshade
    lw = 0.8 if len(superdrops_runs) > 1 else None  # thin lines for several runs

    fig, ax, ax_err = setup_validation_figure(witherr, xlims)

    for n in range(len(timeslices[0].time())):
        t = timeslices[0].time()[n]
        tlab = f"t = {t:.2f}" + timeslices[0].time_units()
        c = "C" + str(n)

        if withgol or witherr:
            golsol, golcens = golovin_analytical(rspan, t, nbins, n_a, r_a, RHO_L)
        if withgol:
            plot_golovin_analytical_solution(ax, golcens, golsol, n, c)

        hists = []  # [run, bin]
        for sd, timeslice in zip(superdrops_runs, timeslices):
            hist, hcens = calc_massdens_distrib(
                rspan,
                nbins,
                domainvol,
                timeslice["xi"][n],
                timeslice["radius"][n],
                sd,
                smoothsig,
            )
            hists.append(hist)
        hists = np.asarray(hists)

        if isshaded:
            mean, std = hists.mean(axis=0), hists.std(axis=0)
            ax.plot(hcens, mean, label=tlab, color=c)
            ax.fill_between(hcens, mean - std, mean + std, color=c, alpha=0.3, lw=0)
            if witherr:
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
            for i, hist in enumerate(hists):
                label = tlab if i == 0 else None
                if smoothsig:
                    ax.plot(hcens, hist, label=label, color=c, lw=lw)
                else:
                    ax.step(hcens, hist, label=label, where="mid", color=c, lw=lw)
                if witherr:
                    ax_err.plot(hcens, hist - golsol, c=c, lw=lw)

    if len(superdrops_runs) > 1:
        title = f"ensemble of {len(superdrops_runs)} runs"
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
