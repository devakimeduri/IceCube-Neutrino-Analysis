# IceCube-Neutrino-Analysis

Analysis code for **"Limit on high energy neutrino emission from Abell 119 using IceCube 10-year muon track data"**
S. D. Meduri and S. Desai, *Astroparticle Physics* **185**, 103312 (2027) · [arXiv:2605.11966](https://arxiv.org/abs/2605.11966)

The pipeline runs a time-integrated unbinned maximum-likelihood search for muon-neutrino emission from the galaxy cluster Abell 119 using the public IceCube 10-year muon-track data (IceTracks-DR1, 2008-2018), and converts the result into a 90% C.L. flux upper limit.

## Results (point source, Γ = 2.0)

| Quantity | Value |
|---|---|
| Source position (ICRS) | RA 00h56m21s, Dec −01d15m46s |
| Events in the ±5° declination band | 136,504 |
| Best-fit signal events n̂ₛ | 7.5 |
| Test statistic TS | 0.47 |
| 90% C.L. upper limit on nₛ (ΔTS = −1.64) | 23.5 |
| φ₀ at E₀ = 100 TeV | 1.2 × 10⁻¹⁹ GeV⁻¹ cm⁻² s⁻¹ |
| E²φ at 100 TeV (90% C.L.) | 1.2 × 10⁻⁹ GeV cm⁻² s⁻¹ |

No significant excess is found (TS ≪ 25).

## Figures

| | |
|---|---|
| ![TS vs ns](plots/profile_likelihood.png) | ![Background PDF](plots/B_i_vs_dec.png) |
| Fig. 1: TS(nₛ) with the 90% limit | Fig. 2: background PDF in the ±5° band |

![Sensitivities](plots/sensitivity_final.png)

Fig. 3: IceCube result compared with model predictions and projected sensitivities of future detectors.

## Method

1. Select events within ±5° declination of the source.
2. Signal PDF: 2D Gaussian with each event's angular uncertainty. Background PDF: uniform in right ascension, 1/Ω of the declination band.
3. Likelihood: `L(nₛ) = Π [ (nₛ/N) Sᵢ + (1 − nₛ/N) Bᵢ ]`, test statistic `TS = 2 ln[ L(n̂ₛ) / L(0) ]`.
4. 90% upper limit on nₛ where TS drops by 1.64 from its maximum.
5. Convert to a flux with `nₛ = φ₀ Σₖ Tₖ ∫ A_eff^k(E, δ) (E/E₀)^−Γ dE`, summed over the ten seasons IC40 to IC86-VII, with E₀ = 100 TeV and Γ = 2.

## Repository layout

```
IceCube-Neutrino-Analysis/
├── data/                    # input files (see data/README.md)
├── plots/                   # generated figures
├── results/results.json     # numbers from the last run
├── src/
│   ├── config.py            # source position, band, spectral index, file names
│   ├── data.py              # file readers
│   ├── likelihood.py        # PDFs, TS, n_s fit and upper limit
│   ├── exposure.py          # exposure integral
│   ├── run_analysis.py      # Fig. 1, Fig. 2 and the flux limit
│   └── make_sensitivity_plot.py   # Fig. 3
├── notebooks/neutrino_plots_original.ipynb   # original notebook the scripts were derived from
├── CITATION.cff
├── LICENSE
└── requirements.txt
```

## Quick start

```bash
git clone https://github.com/devakimeduri/IceCube-Neutrino-Analysis.git
cd IceCube-Neutrino-Analysis
pip install -r requirements.txt
# copy the data files into data/  (see data/README.md)
python src/run_analysis.py
python src/make_sensitivity_plot.py
```

## Analysing another source

Edit `SOURCE` in `src/config.py`, for example:

```python
SOURCE = SkyCoord(ra="03h19m48.1s", dec="+41d30m42s", frame="icrs")
```

The effective area is evaluated at the source declination, so the same data files work for any declination. Check that the ±5° band does not run past a pole.

## Citation

```bibtex
@article{Meduri:2027abell119,
  author  = {Meduri, Sri Devaki and Desai, Shantanu},
  title   = {Limit on high energy neutrino emission from Abell 119 using IceCube 10-year muon track data},
  journal = {Astroparticle Physics},
  volume  = {185},
  pages   = {103312},
  year    = {2027},
  eprint  = {2605.11966},
  archivePrefix = {arXiv}
}
```

## License

MIT, see [LICENSE](LICENSE).
