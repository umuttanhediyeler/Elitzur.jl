[![Paper DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25655582.svg)](https://doi.org/10.5281/zenodo.25655582)
[![Software DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25655836.svg)](https://doi.org/10.5281/zenodo.25655836)

# Elitzur.jl

Pure-Julia **Quantum Zeno & Interaction-Free Imaging** simulation and protocol optimization engine for phototoxicity-limited biological microscopy.

`Elitzur.jl` generalizes the Elitzur-Vaidman (1993) and Kwiat et al. (1995) interaction-free measurement protocols to realistic open quantum systems (mirror loss, dephasing, dark counts) and semi-transparent, phase-shifting 2D biological tissues.

## Core Capabilities

- **Open Quantum System Physics:** Kraus-operator density matrix evolution with strict probability conservation (Tr(ρ) + P_abs + P_loss = 1).
- **Metrology & Bounds:** Fisher information comparisons against classical laser cameras, classical phase-contrast interferometers, and single-Fock Quantum Cramer-Rao Bounds (QCRB).
- **Protocol Optimization:** Simplex-constrained (∑θ_k = π/2) BFGS variable-angle beam-splitter solvers tailored to empirical tissue transmittance distributions.
- **Zero-Dependency 2D In-Silico Benchmarks:** Equal-damage (fixed absorbed photon budget) multi-seed imaging comparisons on `.pgm` biological micrographs.

## 2D Equal-Damage Benchmarks (1,000 Absorbed Photons)

| Tissue / Case Study | Classical Laser | Fixed-Angle Zeno | Simplex Opt. Zeno (π/2) | Zeno Gain (PSNR) |
| :--- | :---: | :---: | :---: | :---: |
| **Synthetic Cell Phantom** | 8.41 ± 0.05 dB (68.2%) | 14.95 dB (98.6%) | 15.13 ± 0.10 dB (98.2%) | **+6.72 dB** |
| **Peripheral Blood Smear** | 6.46 dB (66.9%) | 11.63 dB (94.7%) | 11.67 dB (94.6%) | **+5.21 dB** |
| **Confocal HeLa Cells** | 9.23 dB (63.2%) | 13.64 dB (78.3%) | **15.69 dB (80.4%)** | **+6.46 dB** |

### Visual Comparisons

![Synthetic Cell Phantom](results/2d_imaging_comparison.svg)
![Peripheral Blood Smear](results/real_blood_cell_comparison.svg)
![Confocal HeLa Cells](results/real_hela_cell_comparison.svg)

## Usage Example

```julia
using Elitzur

hw = HardwareParams(0.005, 0.95, 1e-5, 0.002)
obj = ObjectParams(0.25, 0.0)
thetas = fill((pi / 2) / 20, 20)
res = run_zeno_protocol(thetas, hw, obj)
println("P(det0)=", round(res.p_det0; digits=4), " P(abs)=", round(res.p_absorbed; digits=4))
```

## Quick Start

```bash
julia --threads=auto scripts/run_all.jl
```

Runs the full verification suite (**666 automated tests**), metrology benchmarks, phase diagrams, and 2D imaging experiments.


## Citation

If you use `Elitzur.jl` in your research, please cite the accompanying preprint and software archive:

```bibtex
@article{guney2026elitzur_paper,
  author = {G{\"u}ney, Umut},
  title  = {Elitzur.jl: Open-System Quantum Zeno Protocol Optimization and Equal-Damage 2D Biological Imaging},
  year   = {2026},
  month  = dec,
  doi    = {10.5281/zenodo.25655582},
  url    = {https://doi.org/10.5281/zenodo.25655582}
}

@software{guney2026elitzur_software,
  author    = {G{\"u}ney, Umut},
  title     = {Elitzur.jl},
  version   = {1.0.0},
  year      = {2026},
  month     = dec,
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.25655836},
  url       = {https://doi.org/10.5281/zenodo.25655836}
}
```
## Disclosure
Parts of the tooling, documentation, and review workflows were assisted by AI/LLM tools and manually verified.
