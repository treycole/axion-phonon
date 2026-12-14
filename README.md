# Axion–phonon coupling in magnetic insulators

This repository computes how atomic displacements change the Chern–Simons axion angle in MnBi₂Te₄ and Y₂Ir₂O₇.

**[Start with the analysis guide](analysis/README.md)** for trial orbitals, energy windows, available amplitudes and U values, and which steps PythTB handles.

| Task | Entry point |
|---|---|
| Reproduce the saved pattern responses | [Both materials](analysis/axion_response/pattern_couplings.ipynb) · [Numerical audit](analysis/reproducibility_report.md) |
| Follow a single calculation from Wannier90 to the integral | [Explicit MBT Te1 walkthrough](analysis/tutorials/01_dtheta_explicit.ipynb) |
| Check a live curvature point against production | [PythTB Te1 walkthrough](analysis/tutorials/02_dtheta_pythtb.ipynb) |
| Find reported values and convergence tests | [Results](RESULTS.md) · [Reproduction instructions](REPRODUCE.md) |
| Trace a job or inspect the implementation | [Cluster pipeline](workflow/README.md) · [Python package](axion_phonon/) · [Tests](tests/README.md) |
| Locate material studies and plots | [Material settings](config/) · [Electronic structure](analysis/electronic_structure/) · [Figures](analysis/figures/README.md) |

Use the `axion` environment. Large calculation files under `data/` and the working manuscript under `paper/draft/` are local. The tracked `paper/main.tex` is an older copy. See [REPRODUCE.md](REPRODUCE.md) for software versions and data layout.

## Licenses

[![Code: GPL v3](https://img.shields.io/badge/Code-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
[![Paper: CC BY 4.0](https://img.shields.io/badge/Paper-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)
