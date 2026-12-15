"""Unbinned maximum-likelihood point-source analysis (Braun et al. 2008 framework)."""
import numpy as np
from scipy.optimize import brentq, minimize_scalar


def signal_pdf(theta_rad, sigma_rad):
    """2D Gaussian signal PDF; theta = angular distance to the source."""
    s2 = sigma_rad ** 2
    return np.exp(-theta_rad ** 2 / (2 * s2)) / (2 * np.pi * s2)


def background_pdf(dec_src_deg, band_deg=5.0):
    """Flat-in-RA background: 1 / solid angle of the declination band."""
    omega = 2 * np.pi * (np.sin(np.radians(dec_src_deg + band_deg))
                         - np.sin(np.radians(dec_src_deg - band_deg)))
    return 1.0 / omega


class PointSourceLikelihood:
    """L(n_s) = prod_i [ n_s/N S_i + (1 - n_s/N) B_i ]."""

    def __init__(self, signal, background):
        self.S = np.asarray(signal)
        self.B = np.asarray(background)
        self.N = len(self.S)

    def log_likelihood(self, ns):
        ns = np.clip(ns, 0, self.N)
        term = (ns / self.N) * self.S + (1 - ns / self.N) * self.B
        return np.sum(np.log(np.clip(term, 1e-300, None)))

    def ts(self, ns):
        return 2 * (self.log_likelihood(ns) - self.log_likelihood(0))

    def fit(self):
        """Return (ns_hat, TS_max)."""
        res = minimize_scalar(lambda x: -self.log_likelihood(x),
                              bounds=(0, self.N), method="bounded")
        return res.x, self.ts(res.x)

    def upper_limit(self, ns_hat, ts_max, drop=1.64):
        """n_s at which TS has fallen by `drop` from its maximum (above ns_hat)."""
        target = ts_max - drop
        return brentq(lambda x: self.ts(x) - target, ns_hat, self.N)
