"""
IceCube point-source likelihood analysis pipeline.

Target source coordinates can be modified to analyse
any astrophysical object with known RA/Dec.
"""

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u
from scipy.optimize import minimize_scalar, brentq
import matplotlib.pyplot as plt

#Load events
files = [
    "data/IC40_exp_new.csv","data/IC59_exp_new.csv","data/IC79_exp_new.csv",
    "data/IC86_I_exp_new.csv","data/IC86_II_exp_new.csv",
    "data/IC86_III_exp_new.csv","data/IC86_IV_exp_new.csv",
    "data/IC86_V_exp_new.csv","data/IC86_VI_exp_new.csv",
    "data/IC86_VII_exp_new.csv"
]

data = np.loadtxt(files[0])
for f in files[1:]:
    data = np.vstack((data, np.loadtxt(f)))

mjd, log10_E, Ang_err, RA, Dec, Azim, Zenith = data.T

#Source coordinates (Abell 119)
source = SkyCoord(
    ra="00h56m21s",
    dec="-01d15m46s",
    frame="icrs"
)

events = SkyCoord(ra=RA*u.deg, dec=Dec*u.deg)
print(source.dec*u.deg)

#declination band for event selection
mask = np.abs(Dec - source.dec.deg) < 5

RA_sel = RA[mask]
Dec_sel = Dec[mask]
err_sel = Ang_err[mask]

events_sel = SkyCoord(ra=RA_sel*u.deg, dec=Dec_sel*u.deg)

N = len(RA_sel)
print("Selected events:", N)

#signal and background pdfs
theta = events_sel.separation(source).rad
sigma = np.radians(err_sel)

def signal_pdf(theta, sigma):
    sigma2 = sigma**2
    return (1/(2*np.pi*sigma2)) * np.exp(-theta**2/(2*sigma2))

def background_pdf(dec_src_deg, band=5):
    omega = 2*np.pi * (
        np.sin(np.radians(dec_src_deg+band)) -
        np.sin(np.radians(dec_src_deg-band))
    )
    return 1/omega

S = signal_pdf(theta, sigma)
B_val = background_pdf(source.dec.deg)
B = np.full_like(S, B_val)

#likelihood definition
def log_likelihood(ns):
    ns = np.clip(ns, 0, N)
    term = (ns/N)*S + (1 - ns/N)*B
    term = np.clip(term, 1e-300, None)
    return np.sum(np.log(term))

def TS(ns):
    return 2*(log_likelihood(ns) - log_likelihood(0))

#finding ns hat
res = minimize_scalar(lambda ns: -log_likelihood(ns),
                      bounds=(0, N), method="bounded")

ns_hat = res.x
TS_val = TS(ns_hat)

print(f"TS = {TS_val:.3f}")
print(f"ns_hat = {ns_hat:.3f}")
print(f"sqrt(TS) = {np.sqrt(max(TS_val,0)):.3f}")

#calculate 90% confidence interval
ts_target = TS_val - 1.64

def f(ns):
    return TS(ns) - ts_target

try:
    ns_90 = brentq(f, 0, N)
except:
    ns_grid = np.linspace(0, N, 500)
    vals = [f(x) for x in ns_grid]
    idx = np.where(np.diff(np.sign(vals)))[0]
    ns_90 = ns_grid[idx[0]] if len(idx)>0 else N

print("ns_90:", ns_90)

ns_scan = np.linspace(0, max(10, 2*ns_90), 500)

TS_scan = [TS(ns) for ns in ns_scan]

#TS vs ns
plt.figure(figsize=(7,5))
plt.plot(ns_scan, TS_scan,
         linewidth=2,
         label=r"TS$(n_s)$",
         color='black') #TS
plt.axhline(ts_target,
            linestyle=":",
            linewidth=2,
            label=r"$\Delta$TS $= -1.64$") #90% limit
plt.axvline(ns_90,
            linestyle="-.",
            linewidth=2,
            label=r"$n_s^{90}$") #upper limit
plt.xlabel(r"$\mathbf{n_s}$",
           fontsize=13)
plt.ylabel(r"TS($\mathbf{n_s}$)",
           fontsize=13,fontweight='bold')
plt.grid(True, alpha=0.4)
plt.legend()
plt.tight_layout()
plt.savefig("plots/profile_likelihood.pdf",
            bbox_inches='tight')
plt.show()

#effective area files
column_names = ["logEmin","logEmax","decmin","decmax","Aeff"]

area_files = [
    "data/IC40_effectiveArea.csv",
    "data/IC59_effectiveArea.csv",
    "data/IC79_effectiveArea.csv",
    "data/IC86_I_effectiveArea.csv",
    "data/IC86_II_effectiveArea.csv",
    #reusing IC86_II files for other seasons
    "data/IC86_II_effectiveArea.csv",
    "data/IC86_II_effectiveArea.csv",
    "data/IC86_II_effectiveArea.csv",
    "data/IC86_II_effectiveArea.csv",
    "data/IC86_II_effectiveArea.csv"
]

areas = [
    pd.read_csv(f,
                sep=r"\s+",
                names=column_names,
                skiprows=1)
    for f in area_files
]

#exposure time files
time_files = [
    "data/IC40_exp.csv","data/IC59_exp.csv","data/IC79_exp.csv","data/IC86_I_exp.csv",
    "data/IC86_II_exp.csv","data/IC86_III_exp.csv","data/IC86_IV_exp.csv",
    "data/IC86_V_exp .csv","data/IC86_VI_exp.csv","data/IC86_VII_exp.csv"
]

def get_time(file):
    df = pd.read_csv(file, sep="\s+", names=["start","stop"], skiprows=1)
    return np.sum(df["stop"] - df["start"]) * 86400

times = [get_time(f) for f in time_files]

#exposure integral
gamma = 2.2
dec_src = source.dec.deg

def season_exposure(df, t):
    Emin = df["logEmin"].values
    Emax = df["logEmax"].values
    decmin = df["decmin"].values
    decmax = df["decmax"].values
    Aeff = df["Aeff"].values

    idx = (decmin <= dec_src) & (decmax > dec_src)

    log10E = 0.5 * (Emin[idx] + Emax[idx])

    E = 10**(log10E - 5)

    phiE = E**(-gamma)

    y = Aeff[idx] * phiE

    eff = np.trapz(y, x=E)

    return eff * t * 1e5

expo_total = 0

for i, (df_area, t) in enumerate(zip(areas, times)):
    exp_i = season_exposure(df_area, t)
    print(f"Season {i}: exposure = {exp_i:.3e}")
    expo_total += exp_i

print("Total exposure:", expo_total)

#flux calculation
phi0_90 = ns_90 / expo_total

E = 1e5
E2_phi = (E**2) * phi0_90

print("\nFINAL RESULTS:")
print("phi0_90 (GeV^-1 cm^-2 s^-1):", phi0_90)
print("E^2 Phi at 100 TeV:", E2_phi)
