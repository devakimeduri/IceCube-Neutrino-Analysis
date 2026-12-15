"""Central configuration for the Abell 119 IceCube analysis.

Everything that is a choice (source position, declination band, spectral index,
file names, season livetimes) lives here so the scripts stay short.
"""
from pathlib import Path

from astropy.coordinates import SkyCoord

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
PLOTS_DIR = ROOT / "plots"
RESULTS_DIR = ROOT / "results"

# --- Source -----------------------------------------------------------------
SOURCE_NAME = "Abell 119"
SOURCE = SkyCoord(ra="00h56m21s", dec="-01d15m46s", frame="icrs")

# --- Analysis settings ------------------------------------------------------
DEC_BAND_DEG = 5.0      # events are selected within +/- this band around the source
GAMMA = 2.0             # power-law spectral index of the assumed signal
E0_GEV = 1.0e5          # pivot energy (100 TeV)
TS_DROP_90 = 1.64       # Delta TS used for the 90% C.L. upper limit on n_s

# --- IceCube 10-year (IceTracks-DR1) seasons ---------------------------------
SEASONS = [
    "IC40", "IC59", "IC79",
    "IC86_I", "IC86_II", "IC86_III", "IC86_IV", "IC86_V", "IC86_VI", "IC86_VII",
]

# The public release provides one effective-area file for IC86-II and uses it
# for IC86-II ... IC86-VII.
AREA_SEASON = {s: s for s in ("IC40", "IC59", "IC79", "IC86_I", "IC86_II")}
AREA_SEASON.update({s: "IC86_II" for s in
                    ("IC86_III", "IC86_IV", "IC86_V", "IC86_VI", "IC86_VII")})


def events_file(season):
    return DATA_DIR / "events" / f"{season}_exp_new.csv"


def area_file(season):
    return DATA_DIR / "effective_area" / f"{AREA_SEASON[season]}_effectiveArea.csv"


def uptime_file(season):
    return DATA_DIR / "uptime" / f"{season}_exp.csv"


# --- Fig. 3 (future-detector comparison) -------------------------------------
# Livetimes in days used by make_sensitivity_plot.py (carried over from the
# original notebook; IC86-III...VII reuse the IC86-II value).
LIVETIME_DAYS = {
    "IC40": 375.5, "IC59": 359.0, "IC79": 315.4, "IC86_I": 332.6, "IC86_II": 330.4,
}
N_S_CURVE = 2.44          # n_s used for the per-energy-bin IceCube curve (from the notebook)
SMOOTH_SIGMA_BINS = 100   # Gaussian smoothing width (in bins) applied to that curve

# Distance scaling of the Hussain et al. (Virgo) model to Abell 119
D_VIRGO_MPC = 16.5
D_ABELL119_MPC = 190.0

# Harale & Paul model: muon-neutrino E^2 flux at 1 GeV, per steradian
HP_PHI0 = 1e-10

DIGITIZED = {
    "arca": "km.csv",
    "trident_sens": "trident_sin.csv",
    "trident_5sigma": "tri_5sig.csv",
    "gen2": "icecube_vio.csv",
    "pone": "pone.csv",
    "hussain": "km3netarca.csv",
}
