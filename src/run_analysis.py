"""Abell 119 time-integrated point-source analysis with IceCube 10-year data.

Produces: TS, n_s hat, 90% upper limit on n_s, the 90% flux limit at 100 TeV,
Fig. 1 (TS vs n_s) and Fig. 2 (background PDF vs declination).

Usage:  python src/run_analysis.py
"""
import json

import astropy.units as u
import matplotlib.pyplot as plt
import numpy as np
from astropy.coordinates import SkyCoord

import config
from data import load_effective_area, load_events, season_livetime_seconds
from exposure import season_exposure
from likelihood import PointSourceLikelihood, background_pdf, signal_pdf


def style_axes(ax):
    for spine in ax.spines.values():
        spine.set_linewidth(2)
    ax.tick_params(axis="both", which="major", width=2, length=6, labelsize=13)
    for lab in ax.get_xticklabels() + ax.get_yticklabels():
        lab.set_fontweight("bold")


def main():
    config.PLOTS_DIR.mkdir(exist_ok=True)
    config.RESULTS_DIR.mkdir(exist_ok=True)

    src = config.SOURCE
    dec_src = src.dec.deg
    print(f"{config.SOURCE_NAME}: RA = {src.ra.deg:.4f} deg, Dec = {dec_src:.4f} deg")

    # ---- events in the declination band -----------------------------------
    ev = load_events()
    mask = np.abs(ev["dec"] - dec_src) < config.DEC_BAND_DEG
    sel = SkyCoord(ra=ev["ra"][mask] * u.deg, dec=ev["dec"][mask] * u.deg)
    n_events = int(mask.sum())
    e_max = 10 ** ev["log10_e"][mask].max()
    print(f"Selected events (+/-{config.DEC_BAND_DEG:g} deg): {n_events}")
    print(f"Max energy in band: {e_max:.3e} GeV")

    # ---- likelihood -------------------------------------------------------
    theta = sel.separation(src).rad
    sigma = np.radians(ev["ang_err"][mask])
    S = signal_pdf(theta, sigma)
    B = np.full_like(S, background_pdf(dec_src, config.DEC_BAND_DEG))
    like = PointSourceLikelihood(S, B)

    ns_hat, ts_max = like.fit()
    ns_90 = like.upper_limit(ns_hat, ts_max, config.TS_DROP_90)
    print(f"TS = {ts_max:.3f}  (sqrt = {np.sqrt(max(ts_max, 0)):.3f} sigma)")
    print(f"n_s hat = {ns_hat:.2f}   n_s^90 = {ns_90:.2f}")

    # ---- exposure and flux limit -----------------------------------------
    total_exposure = 0.0
    for season in config.SEASONS:
        area = load_effective_area(config.area_file(season))
        t_s = season_livetime_seconds(config.uptime_file(season))
        exp_i = season_exposure(area, t_s, dec_src, config.GAMMA, config.E0_GEV)
        print(f"  {season:9s} livetime = {t_s / 86400:7.1f} d   exposure = {exp_i:.3e}")
        total_exposure += exp_i

    phi0_90 = ns_90 / total_exposure
    e2phi = config.E0_GEV ** 2 * phi0_90
    print(f"phi_0 (90%) = {phi0_90:.3e} GeV^-1 cm^-2 s^-1")
    print(f"E^2 phi at {config.E0_GEV / 1e3:.0f} TeV = {e2phi:.3e} GeV cm^-2 s^-1")

    results = {
        "source": config.SOURCE_NAME, "ra_deg": src.ra.deg, "dec_deg": dec_src,
        "n_events_selected": n_events, "ts": ts_max, "ns_hat": ns_hat,
        "ns_90": ns_90, "gamma": config.GAMMA, "pivot_energy_GeV": config.E0_GEV,
        "phi0_90_GeV-1_cm-2_s-1": phi0_90, "E2phi_90_GeV_cm-2_s-1": e2phi,
    }
    (config.RESULTS_DIR / "results.json").write_text(json.dumps(results, indent=2))

    # ---- Fig. 1: TS vs n_s -----------------------------------------------
    ns_scan = np.linspace(0, max(10, 2 * ns_90), 500)
    ts_scan = [like.ts(x) for x in ns_scan]
    fig, ax = plt.subplots(figsize=(7, 5))
    ax.plot(ns_scan, ts_scan, "k", lw=3, label=r"$\mathbf{TS}(\mathbf{n_s})$")
    ax.axhline(ts_max - config.TS_DROP_90, ls=":", lw=3,
               label=r"$\mathbf{\Delta TS = -1.64}$")
    ax.axvline(ns_90, ls="-.", lw=3, label=r"$\mathbf{n_s^{90}}$")
    ax.set_xlabel(r"$\mathbf{n_s}$", fontsize=16)
    ax.set_ylabel(r"$\mathbf{TS}(\mathbf{n_s})$", fontsize=16)
    ax.grid(True, alpha=0.4)
    ax.legend(prop={"weight": "bold", "size": 13})
    style_axes(ax)
    fig.tight_layout()
    fig.savefig(config.PLOTS_DIR / "profile_likelihood.png", bbox_inches="tight", dpi=300)
    plt.close(fig)

    # ---- Fig. 2: background PDF vs declination ----------------------------
    edges = np.arange(dec_src - config.DEC_BAND_DEG, dec_src + config.DEC_BAND_DEG + 1, 1)
    centres = 0.5 * (edges[1:] + edges[:-1])
    b_i = np.array([background_pdf(c, config.DEC_BAND_DEG) for c in centres])
    fig, ax = plt.subplots(figsize=(7, 5))
    ax.step(centres, b_i, where="mid", color="k", lw=2)
    ax.axvline(dec_src, color="b", ls="--", label=config.SOURCE_NAME)
    ax.set_xlabel(r"$\mathbf{\delta^\circ}$")
    ax.set_ylabel(r"$\mathbf{B_i = 1/\Omega_{\delta\pm5^\circ}}$ [sr$\mathbf{^{-1}}$]",
                  fontweight="bold")
    ax.legend(frameon=False)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(config.PLOTS_DIR / f"B_i_vs_dec.{ext}", dpi=150)
    plt.close(fig)
    print(f"Saved results/results.json and figures in {config.PLOTS_DIR}")


if __name__ == "__main__":
    main()
