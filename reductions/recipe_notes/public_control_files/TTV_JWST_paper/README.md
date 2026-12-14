# ExoEcho III. A JWST Survey for Transit Timing Variations of 37 Exoplanets

[![DOI](https://zenodo.org/badge/1247194843.svg)](https://doi.org/10.5281/zenodo.20586449)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

This repository contains the code, configuration files, and data products used in the analysis of JWST transit light curves and transit timing variation (TTV) modeling for 37 exoplanet systems.

---

## 📁 Repository Structure

```
.
├── LC/          # Light curve extraction, fitting, and timing compilation
│   ├── data/    # Per-observation pipeline configuration files
│   └── main/    # Light curves, fitting results, and compiled transit timings
│
├── TTV/         # Transit timing variation analysis and fitting results
│
└── parameters.json   # Stellar and planetary parameters for all targets
```

See the README files inside `LC/` and `TTV/` for detailed descriptions of their contents.

---

## 📝 Citation

If you use this code or data, please cite the associated paper:

> Wu et al., *ExoEcho: Exoplanet Ephemerides Change Observations. III. A JWST Survey for Transit Timing Variations of 37 Exoplanets*, ApJS, doi:[10.3847/1538-4365/aea075](https://doi.org/10.3847/1538-4365/aea075)

This work is part of the **ExoEcho** project. Related publications in the series include [Wu et al. (2026)](https://doi.org/10.3847/2041-8213/ae2ac8), [Wang et al. (2024)](https://doi.org/10.3847/1538-4365/ad0847), [Zhang et al. (2024)](https://doi.org/10.3847/1538-4365/ad89a6), [Wang et al. (2025)](https://doi.org/10.3847/1538-4357/add3f2), and [Ma et al. (2025)](https://doi.org/10.3847/1538-3881/ada95d).

---
