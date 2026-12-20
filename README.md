# hydrogen-network-design

C++20 implementation for:

> **Multi-period stochastic network design for combined natural gas and hydrogen distribution**  
> Umur Hasturk, Albert H. Schrotenboer, Kees Jan Roodbergen, Evrim Ursavas  
> *EURO Journal on Transportation and Logistics*, Vol. 15, 100178, 2026  
> DOI: [10.1016/j.ejtl.2026.100178](https://doi.org/10.1016/j.ejtl.2026.100178)

## Overview

This repository implements the multi-period, multi-commodity stochastic network design model for transitioning natural gas (NG) pipelines to hydrogen (H2) distribution under supply, demand, and infrastructure uncertainty.

Included components:
- **Instance generation (`hnd_core`)**: detour-filtered network topology, diameter-based construction and conversion costs (`f`, `g`, `c`, `h1`, `h2`), growing H2 / shrinking NG demand scenarios with seasonality, storage and node-type uncertainty, and scenario bundling utilities.
- **Solvers (`hnd_gurobi`)**:
  - **Progressive Hedging (`ph`, `ph-ec`)**: bundled, linearized augmented-Lagrangian PH with warm starts, optional corridor-fixing heuristic cuts (`ph`), and early convergence finalized via a restricted stochastic MIP.
  - **Extensive form (`gurobi`)**: full two-stage stochastic MIP with pipeline construction, assignment, conversion, storage, and imbalance variables.
  - **Mean-value model (`mean`)**: deterministic expected-scenario benchmark.
  - **Benders decomposition (`benders`)**: L-shaped method with scenario-separable dual subproblems.

## Project Structure

```text
hydrogen-network-design/
├── include/hnd/
│   ├── core/       # NumConfig, NetworkGraph, NetworkCosts, ScenarioParams, PH math, utils
│   └── solvers/    # Problem generator, extensive form, PH, Benders (Gurobi)
├── src/
│   ├── core/
│   ├── solvers/
│   └── main.cpp    # CLI entry point
├── tests/
│   └── smoke_tests.cpp
├── CMakeLists.txt
├── CMakePresets.json
├── CITATION.cff
└── LICENSE
```

## Requirements

- CMake ≥ 3.20
- C++20 compiler (Clang, GCC, or MSVC)
- [Gurobi Optimizer](https://www.gurobi.com/) with an active license (`GUROBI_HOME` set)
- OpenMP (optional; automatically enabled when available for parallel loops)

## Build & Run

```bash
export GUROBI_HOME=/path/to/gurobi
cmake --preset release
cmake --build --preset release -j
ctest --preset release --output-on-failure
```

Example CLI runs:

```bash
# Bundled Progressive Hedging with corridor heuristic (default method)
./build/release/hnd --method ph --nodes 12 --periods 8 --scenarios 120 --bundle-size 8 --seed 1 --save-outputs

# Extensive-form stochastic MIP
./build/release/hnd --method gurobi --nodes 8 --periods 6 --scenarios 30 --seed 1

# Benders decomposition benchmark
./build/release/hnd --method benders --nodes 8 --periods 6 --scenarios 30 --seed 1 --time-limit 3600
```

Supported `--method` values: `ph`, `ph-ec`, `gurobi`, `mean`, `benders`. Run `./build/release/hnd --help` for all options.

## Data Note

Synthetic instances are generated deterministically from `--seed`. External geographic input files from the industrial case study (`x.txt`, `y.txt`, `nodetype*.txt`) are not redistributed in this repository.

## Citation

If you use this code, please cite the accompanying paper (see also [CITATION.cff](CITATION.cff)):

```bibtex
@article{hasturk2026hydrogen,
  title   = {Multi-period stochastic network design for combined natural gas and hydrogen distribution},
  author  = {Hasturk, Umur and Schrotenboer, Albert H. and Roodbergen, Kees Jan and Ursavas, Evrim},
  journal = {EURO Journal on Transportation and Logistics},
  volume  = {15},
  pages   = {100178},
  year    = {2026},
  doi     = {10.1016/j.ejtl.2026.100178}
}
```

## Acknowledgements

This research was supported by the Fuel Cells and Hydrogen 2 Joint Undertaking (now Clean Hydrogen Partnership) under the European Union's Horizon 2020 research and innovation programme, **HEAVENN** project (Grant Agreement No. 875090), and by the Dutch Research Council (**NWO**). Computational experiments were performed on the **Hábrók** HPC cluster at the University of Groningen.

## License

Released under the [MIT License](LICENSE).
