# IceCube-Neutrino-Analysis
Analysis pipeline for high-energy neutrino emission using IceCube 10-year muon-track data.

## Overview

This repository contains a high-energy neutrino analysis pipeline built using public IceCube data.

The analysis includes:
1. Flux upper-limit calculations
2. Point-source sensitivity estimation
3. Effective-area integration
4. Likelihood-based test statistics
5. Comparison with IceCube 10-year sensitivity curves

## Data

The analysis uses:
1. IceCube public event data
2. Detector effective-area files
3. Exposure-time information

## Methods

The pipeline implements:
1. Signal and Background probability density functions (PDFs)
2. Likelihood maximisation
3. Test Statistic (TS) estimation
4. Profile-likelihood upper limits
5. Exposure integration
6. Power-law neutrino flux models

## Outputs

The pipeline produces:
1. Test Statistic (TS) values
2. Best-fit source event counts
3. 90% confidence upper limits
4. Energy-dependent detector response
5. Projected sensitivity curves

## Source

The current analysis target is the Abell 119 galaxy cluster.
Coordinates are handled using Astropy sky-coordinate utilities.

## Figures Generated

The repository generates:
1. Profile likelihood scans
2. Sensitivity curves for different spectral indices
3. Detector comparison plots
4. Flux upper-limit visualisations

## Installation

Clone the repository:

```bash
git clone https://github.com/devakimeduri/IceCube-Neutrino-Analysis.git
```

Install required packages:

```bash
pip install numpy pandas matplotlib scipy astropy
```

## Running the Analysis

Run the likelihood analysis:

```bash
python src/TS_results.py
```

Run future detector sensitivity projections:

```bash
python src/future_projections.py
```

## Example Output

### Profile Likelihood Scan

![Profile Likelihood](plots/profile_likelihood.png)

### Future Detector Sensitivities

![Sensitivity Curves](plots/sensitivity_gamma2.png)

## Author
Sri Devaki Meduri
