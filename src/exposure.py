"""Exposure integral:  n_s = phi_0 * sum_k T_k * int A_eff^k(E, dec) (E/E0)^-Gamma dE."""
import numpy as np

_trapezoid = getattr(np, "trapezoid", None) or np.trapz


def season_exposure(area_df, livetime_s, dec_deg, gamma, e0_gev):
    """Exposure of one season, in units such that phi_0 = n_s / total_exposure.

    A_eff is used as provided in the IceCube release (no unit conversion).
    The energy integral is a trapezoid rule over bin-centre energies, in units
    of E0, then multiplied by E0 and the livetime.
    """
    sel = (area_df["dec_min"].values <= dec_deg) & (area_df["dec_max"].values > dec_deg)
    log10_e = 0.5 * (area_df["log10E_min"].values[sel] + area_df["log10E_max"].values[sel])
    e_rel = 10 ** log10_e / e0_gev
    integral = _trapezoid(area_df["Aeff"].values[sel] * e_rel ** (-gamma), x=e_rel)
    return integral * livetime_s * e0_gev
