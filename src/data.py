"""Loading of IceCube event, effective-area and uptime files."""
import numpy as np
import pandas as pd

import config

AREA_COLUMNS = ["log10E_min", "log10E_max", "dec_min", "dec_max", "Aeff"]


def load_events(seasons=config.SEASONS):
    """Stack all season event files.

    Columns in each file: MJD, log10(E/GeV), angular error [deg], RA [deg],
    Dec [deg], azimuth, zenith.
    """
    data = np.vstack([np.loadtxt(config.events_file(s)) for s in seasons])
    mjd, log10_e, ang_err, ra, dec, azim, zen = data.T
    return {"mjd": mjd, "log10_e": log10_e, "ang_err": ang_err,
            "ra": ra, "dec": dec, "azim": azim, "zenith": zen}


def load_effective_area(path):
    """Read one effective-area table (single '#' header line, whitespace separated)."""
    return pd.read_csv(path, sep=r"\s+", names=AREA_COLUMNS, skiprows=1, comment="#")


def season_livetime_seconds(path):
    """Total uptime of a season in seconds from its (start, stop) MJD table."""
    df = pd.read_csv(path, sep=r"\s+", names=["start", "stop"], skiprows=1, comment="#")
    return float(np.sum(df["stop"] - df["start"]) * 86400.0)
