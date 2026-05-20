# Fast–Slow Climate Dynamics and Peak Global Warming

Code accompanying the paper:
> Seshadri, A. K. (2016). Fast–slow climate dynamics and peak global warming. *Climate Dynamics*, 48, 2235–2253. [doi:10.1007/s00382-016-3202-8](https://doi.org/10.1007/s00382-016-3202-8)

## Overview

The dynamics of a linear two-box energy balance climate model (EBM) is analyzed as a fast–slow system. The atmosphere, land, and near-surface ocean respond within a few years to external forcing, whereas the deep-ocean responds much more slowly. Solutions are approximated by expanding the system's eigenvalue problem in a perturbation parameter ε = c_s/c_d (ratio of upper to lower box heat capacities). The solution decomposes into a fast response depending on radiative forcing and a slow response depending on integrals of radiative forcing. Applications include conditions for a warming peak, effects of individual CO₂ pulse emissions, and metrics for comparing contributions of different climate forcers to maximum global warming.

## Repository Structure

```
├── README.md
├── LICENSE
├── setup.m                          # Run first: adds all paths to MATLAB
├── .gitignore
├── shared/                          # Shared model functions
│   ├── twoboxmodel.m                # Two-box EBM with CO2 + BC forcing
│   ├── twoboxmodelpulse.m           # Two-box EBM for CO2 pulse emissions
│   ├── forcing.m                    # Total radiative forcing calculator
│   ├── co2conc.m                    # CO2 concentration from emissions
│   ├── co2conc_co2only.m            # CO2 concentration (CO2-only scenarios)
│   ├── co2concpulse.m               # CO2 concentration from pulse emission
│   ├── bcconc.m                     # Black carbon concentration ODE
│   ├── calcconc.m                   # Generic species concentration ODE
│   └── getnpointavg.m               # N-point running average utility
├── figures/                         # Scripts to reproduce paper figures
│   ├── PaperFig1.m                  # Fig. 1: Eigenvalue approximation verification
│   ├── PaperFig2.m                  # Fig. 2: Radiative forcing scenarios and EBM results
│   ├── PaperFig3.m                  # Fig. 3: Approximation errors across 16 GCMs (+ SI Figs. 1–8)
│   ├── PaperFig4.m                  # Fig. 4: Damping-timescale, τ_D/τ_1, and r_d(t)
│   ├── PaperFig5.m                  # Fig. 5: Condition for a global warming peak
│   ├── PaperFig6.m                  # Fig. 6: Pulse emission warming verification
│   ├── PaperFig7.m                  # Fig. 7: Time-lag isopleths (pulse → peak warming)
│   └── PaperFig8_9.m                  # Figs. 8–9: Peak warming metric and percentage errors
└── data/                            # Input data files
    ├── co2.txt                      # Historical CO2 emissions (from Boden et al. 2011)
    ├── betaandnu.txt                # β and η parameters from Geoffroy et al. (2013b)
    ├── heatcapacity.txt             # c_s, c_d, γ from Geoffroy et al. (2013b)
    ├── histF.txt                    # Historical radiative forcing time series
    └── RFother.txt                  # RCP scenario radiative forcing projections
```

## Requirements

- **MATLAB** (tested with R2016b and later)
- No additional toolboxes required

## Usage

1. Open MATLAB and run `setup` from the repository root to add all function and data paths:

   ```matlab
   cd('/path/to/fast-slow-ebm')
   setup
   ```

2. Navigate to the figures directory and run any script:

   ```matlab
   cd figures
   PaperFig1
   ```

   Data files are resolved via the MATLAB path configured by `setup.m`. Functions in `shared/` are similarly accessible from any working directory.

## Model Description

The two-box EBM (Held et al. 2010; Gregory 2000) comprises:

- **Upper box** (atmosphere + land + near-surface ocean): heat capacity c_s, temperature anomaly T_s
- **Lower box** (deep-ocean): heat capacity c_d, temperature anomaly T_d

The governing equations are:

    c_s dT_s/dt = −βT_s − ηγ(T_s − T_d) + F(t)
    c_d dT_d/dt = γ(T_s − T_d)

Default parameters are CMIP5 multi-model means from Geoffroy et al. (2013b): β = 1.2 W m⁻² K⁻¹, γ = 0.67 W m⁻² K⁻¹, c_s = 8.2 W a m⁻² K⁻¹, c_d = 110 W a m⁻² K⁻¹, η = 1.3.

## Citation

If you use this code, please cite:

```bibtex
@article{Seshadri2016,
  title   = {Fast--slow climate dynamics and peak global warming},
  author  = {Seshadri, Ashwin K.},
  journal = {Climate Dynamics},
  volume  = {48},
  pages   = {2235--2253},
  year    = {2016},
  doi     = {10.1007/s00382-016-3202-8}
}
```

## License

This project is licensed under the [MIT License](LICENSE). If you use this code, please cite the paper.

## Contact

Ashwin K. Seshadri — ashwins@iisc.ac.in
Indian Institute of Science, Bengaluru, India
