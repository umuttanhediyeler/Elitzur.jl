# Contributing to Elitzur.jl

Thank you for your interest in contributing to **Elitzur.jl**! Contributions from physicists, biologists, and Julia developers are warmly welcome.

## Ways to Contribute
- **Physics & Metrology:** New noise channels, alternative quantum interrogation protocols, or additional classical baselines.
- **Optimization:** Faster or alternative constrained solvers for variable-angle beam-splitter schedules.
- **Biological Benchmarks:** Open-license (CC0 / CC-BY) tissue micrographs converted to `.pgm` transmittance maps.
- **Documentation & Tests:** Clearer examples, docstrings, and edge-case tests.

## Development Workflow
1. Fork the repository and create a feature branch:
   `git checkout -b feat/your-feature-name`
2. Keep the package **zero-dependency** (Julia standard library only) unless discussed in an issue first.
3. Ensure all physics invariants hold (especially $\mathrm{Tr}(\rho) + P_{\mathrm{abs}} + P_{\mathrm{loss}} = 1$).
4. Run the full test suite before opening a PR:
   `julia --project=. --threads=auto -e 'using Pkg; Pkg.test()'`
5. Open a Pull Request describing the physical motivation and test results.
