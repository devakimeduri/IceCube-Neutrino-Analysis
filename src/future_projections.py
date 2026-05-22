import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

Evals = np.logspace(-0.2, 8, 500)   # GeV
Evals_TeV = Evals / 1e3

#obtain limits
def compute_limit(gamma):

    expo_total = 0

    for df_area, t in zip(areas, times):

        Emin = df_area["logEmin"].values
        Emax = df_area["logEmax"].values
        decmin = df_area["decmin"].values
        decmax = df_area["decmax"].values
        Aeff = df_area["Aeff"].values

        idx = (decmin <= dec_src) & (decmax > dec_src)

        log10E = 0.5 * (Emin[idx] + Emax[idx])

        E = 10**(log10E - 5)

        phiE = E**(-gamma)

        y = Aeff[idx] * phiE

        eff = np.trapz(y, x=E)

        expo_total += eff * t * 1e5

    phi0 = ns_90 / expo_total

    Eref = 1e5

    E2_phi = (Eref**2) * phi0

    return phi0, E2_phi

#limits for two spectral indices: 2.0 and 2.2
phi0_20, E2_phi_20 = compute_limit(2.0)
phi0_22, E2_phi_22 = compute_limit(2.2)

#scale factors for future detectors
scale_factors = {
    "IceCube": 1.0,
    "IceCube-Gen2": 8.0,
    "KM3NeT": 5.0,
    "P-ONE": 1.0,
    "TRIDENT": 7.5,
    "HUNT": 30.0
}

T_IC = sum(times)
T_future = 10 * 365 * 86400

results_20 = {}
results_22 = {}

for det, area_scale in scale_factors.items():

    scaling = np.sqrt(T_IC / (area_scale * T_future))

    if det == "IceCube":
        scaling = 1.0

    results_20[det] = E2_phi_20 * scaling
    results_22[det] = E2_phi_22 * scaling
    
#Husain et al file
df = pd.read_csv(
    "data/NuFlux_icrc25.txt",
    comment="#",
    sep=r"\s+",
    names=["E_eV", "Flux"]
)
E_file = df["E_eV"].values / 1e12 #eV to TeV conversion
Flux_file = df["Flux"].values * 1e-3 #MeV to GeV conversion

#scaling by distance from Perseus to Abell 119
scale = (80/190)**2
Flux_file *= scale
Flux_file *= 4*np.pi

def make_plot(results_dict, gamma, filename):
    mask = Evals_TeV >= 1e-1

    plt.figure(figsize=(9,6))
    for det, val in results_dict.items():

        phi0 = val / (1e5**2)

        phiE = phi0 * (Evals/1e5)**(-gamma)

        curve = Evals**2 * phiE

        if det == "IceCube":
            plt.plot(
                Evals_TeV[mask],
                curve[mask],
                color='black',
                label='IceCube (this work)',
                zorder=10)
        else:
            plt.plot(
                Evals_TeV[mask],
                curve[mask],
                alpha=0.9,
                label=det)

    #Harale and Paul limit
    E_HP_point = 1e-3
    HP_value = 2.5e-10 * (4*np.pi)
    HP_value/=3
        
    plt.scatter(
        E_HP_point,
        HP_value,
        color='deeppink',
        marker='*',s=100,label='Harale and Paul')
        
    plt.plot(
        E_file,
        Flux_file,
        color='blue',
        linestyle=':',
        linewidth=3,
        label='Hussain et al')
    
    plt.xscale('log')
    plt.yscale('log')

    plt.tick_params(labelsize=16)

    plt.xlabel(
        r'Neutrino Energy [TeV]',
        fontsize=13,
        fontweight='bold'
    )

    plt.ylabel(
        r'$\mathbf{E^2 \Phi}$ '
        r'$\mathbf{[\mathbf{GeV\,cm^{-2}\,s^{-1}}]}$',
        fontsize=13
    )

    plt.title(
    rf'Projected Sensitivities ($\mathbf{{\Gamma = {gamma}}}$)',
    fontsize=14,
    fontweight='bold'
)

    plt.legend(fontsize=9)
    plt.tight_layout()
    plt.savefig(filename, bbox_inches='tight')
    plt.show()

#plotting
make_plot(
    results_20,
    gamma=2.0,
    dpi=300,
    filename="plots/sensitivity_gamma2_div3.png"
)
make_plot(
    results_22,
    gamma=2.2,
    dpi=300,
    filename="plots/sensitivity_gamma22_div3.png"
)
