"""Fig. 3: IceCube Abell 119 limit versus projected sensitivities of future detectors.

Left panel: 5-sigma discovery potentials (IceCube-Gen2, P-ONE, TRIDENT).
Right panel: 90% C.L. point-source sensitivities (KM3NeT/ARCA230, TRIDENT).
Both panels also show the Harale & Paul and Hussain et al. model predictions.

The future-detector curves are read off published figures (digitized) and stored
in data/digitized/. See data/README.md for the expected columns.

Usage:
    python src/make_sensitivity_plot.py                    # curve exactly as in the original notebook
    python src/make_sensitivity_plot.py --ic-curve powerlaw   # flat Gamma = 2 limit from run_analysis.py
"""
import argparse
import json

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.interpolate import interp1d
from scipy.ndimage import gaussian_filter1d

import config
from data import load_effective_area

E_RANGE_GEV = np.array([1e2, 1e6])


def digitized(key, names):
    """Read a digitized curve (two header rows, first two columns)."""
    path = config.DATA_DIR / "digitized" / config.DIGITIZED[key]
    df = pd.read_csv(path, header=1, usecols=[0, 1], names=names).astype(float)
    return df.sort_values(names[0]).reset_index(drop=True)


def value_at(df, names, x):
    return float(interp1d(df[names[0]], df[names[1]], kind="linear")(x))


def icecube_curve():
    """Per-energy-bin IceCube curve: N_S * E^2 / (sum_k A_eff^k T_k * dE), smoothed."""
    dec = config.SOURCE.dec.deg
    first = load_effective_area(config.area_file(config.SEASONS[0]))
    bins = (first[["log10E_min", "log10E_max"]].drop_duplicates()
            .sort_values("log10E_min").reset_index(drop=True))
    e_lo, e_hi = 10 ** bins["log10E_min"].values, 10 ** bins["log10E_max"].values
    e_mid, d_e = np.sqrt(e_lo * e_hi), e_hi - e_lo

    aeff_t = np.zeros(len(bins))
    for season in config.SEASONS:
        df = load_effective_area(config.area_file(season))
        t_s = config.LIVETIME_DAYS[config.AREA_SEASON[season]] * 86400.0
        rows = (df[(df["dec_min"] <= dec) & (df["dec_max"] > dec)]
                .sort_values("log10E_min").reset_index(drop=True))
        aeff_t += rows["Aeff"].values * t_s

    e2phi = config.N_S_CURVE * e_mid ** 2 / (aeff_t * d_e)
    smooth = 10 ** gaussian_filter1d(np.log10(e2phi), sigma=config.SMOOTH_SIGMA_BINS)
    keep = e_mid <= 1e6
    return e_mid[keep], smooth[keep]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ic-curve", choices=["notebook", "powerlaw"], default="notebook")
    args = ap.parse_args()

    config.PLOTS_DIR.mkdir(exist_ok=True)
    sin_dec = np.sin(np.radians(config.SOURCE.dec.deg))

    if args.ic_curve == "notebook":
        ic_e, ic_flux = icecube_curve()
    else:
        res = json.loads((config.RESULTS_DIR / "results.json").read_text())
        ic_e = np.array([1.2e2, 8.1e6])
        ic_flux = np.full(2, res["E2phi_90_GeV_cm-2_s-1"])   # E^2 phi is constant for Gamma = 2

    # ---- future detectors (digitized, evaluated at the source declination) -----
    n = ["sin_dec", "phi"]
    arca = value_at(digitized("arca", n), n, sin_dec) * 1.0 ** 2           # GeV
    trident_sens = value_at(digitized("trident_sens", n), n, sin_dec) * 1e3   # TeV^-1 -> GeV
    trident_5s = value_at(digitized("trident_5sigma", n), n, sin_dec) * 1e3
    pone = value_at(digitized("pone", n), n, sin_dec) * 1e3
    gen2 = value_at(digitized("gen2", ["sin_dec", "e2phi_TeV"]),
                    ["sin_dec", "e2phi_TeV"], sin_dec) * 1e3                   # TeV -> GeV

    # ---- model predictions -------------------------------------------------
    e_vals = np.logspace(-0.2, 8, 500)   # GeV
    hp = config.HP_PHI0 * 1.0 ** 2 * e_vals ** (2 - config.GAMMA) * 4 * np.pi
    hu = pd.read_csv(config.DATA_DIR / "digitized" / config.DIGITIZED["hussain"])
    hu.columns = ["E_eV", "Flux"]
    hu = hu[hu["E_eV"] != "X"]
    e_hu = pd.to_numeric(hu["E_eV"]).to_numpy() / 1e9                 # eV -> GeV
    f_hu = pd.to_numeric(hu["Flux"]).to_numpy() * 1e-3                # MeV -> GeV
    f_hu *= (config.D_VIRGO_MPC / config.D_ABELL119_MPC) ** 2         # Virgo -> Abell 119

    def theory(ax):
        ax.plot(e_vals, hp, color="deeppink", ls="--", lw=2, label="Harale & Paul")
        ax.plot(e_hu, f_hu, color="blue", ls=":", lw=2, label="Hussain et al")

    def style(ax):
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.set_xlabel(r"$\mathbf{E_\nu}$ [GeV]", fontsize=15, fontweight="bold")
        ax.set_ylabel(r"$\mathbf{E^2 \Phi_\nu}$ [GeV cm$\mathbf{^{-2}}$ s$\mathbf{^{-1}}$]",
                      fontsize=15, fontweight="bold")
        ax.legend(frameon=False)
        ax.tick_params(axis="both", which="major", labelsize=14)

    fig, (ax_d, ax_s) = plt.subplots(1, 2, figsize=(16, 6))
    for ax in (ax_d, ax_s):
        ax.step(ic_e, ic_flux, color="black", lw=2, label="IceCube (this work)")

    ax_d.plot(E_RANGE_GEV, [gen2] * 2, color="goldenrod", lw=2,
              label=r"IceCube-Gen2 (5$\sigma$ Discovery Potential)")
    ax_d.plot(E_RANGE_GEV, [pone] * 2, color="teal", lw=2,
              label=r"P-ONE (5$\sigma$ Discovery Potential)")
    ax_d.plot(E_RANGE_GEV, [trident_5s] * 2, color="green", lw=2,
              label=r"TRIDENT (5$\sigma$ Discovery Potential)")
    theory(ax_d); style(ax_d)

    ax_s.plot(E_RANGE_GEV, [arca] * 2, color="red", lw=2,
              label="KM3NeT/ARCA230 (90% c.l. point source sensitivity)")
    ax_s.plot(E_RANGE_GEV, [trident_sens] * 2, color="green", lw=2,
              label=r"TRIDENT ($E_{\min}^\nu = 10$ TeV) (90% c.l. point source sensitivity)")
    theory(ax_s); style(ax_s)
    ax_s.set_ylabel("")

    fig.tight_layout()
    stem = "sensitivity_final" if args.ic_curve == "notebook" else "sensitivity_powerlaw"
    for ext in ("png", "pdf"):
        fig.savefig(config.PLOTS_DIR / f"{stem}.{ext}", dpi=150)
    print(f"Saved {config.PLOTS_DIR / stem}.png/.pdf")


if __name__ == "__main__":
    main()
