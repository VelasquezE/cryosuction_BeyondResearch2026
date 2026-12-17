<h1 align="center">Cryosuction simulation</h1>

<p align="center">
  <img src="https://img.shields.io/badge/C%2B%2B-00599C?logo=cplusplus&logoColor=fff&style=for-the-badge">
  <img src="https://img.shields.io/badge/deal.II-%E2%89%A5%209.3-orange?style=for-the-badge" alt="deal.II">
  <img src="https://img.shields.io/badge/CMake-064F8C?logo=cmake&logoColor=fff&style=for-the-badge">
  <img src="https://img.shields.io/badge/Python-3-3776AB?style=for-the-badge&logo=python&logoColor=white" alt="Python">
  <img src="https://img.shields.io/badge/physics-porous%20media-ff69b4?style=for-the-badge" alt="physics">
</p>

<p align="center">
  <i>Growth of a single spherical ice lens within a hydrogel.<br>
  Using the LENS (Linear-Elastic Nonlinear-Swelling) framework and the finite-element library deal.II.</i>
</p>

<p align="center">
  <img src="results/radius_evolution.png" width="45%" alt="Radial profiles of Phi">
  <img src="results/adot_evolution.png" width="45%" alt="Ice growth rate">
</p>

|  |  |
|---|---|
| **Concepts** | Finite elements, heat (diffusion) equation, cryosuction in a soft porous gel |
| **Context** | Beyond Research 2026-II |
| **Status** | Stages 1 and 2 done. Stage 3 (advection and moving ice boundary) not implemented |

## Table of Contents

- [Overview](#overview)
- [Implementation](#implementation)
- [Folder Structure](#folder-structure)
- [Requirements](#requirements)
- [Building](#building)
- [Reproducing the results](#reproducing-the-results)
- [Parameters](#parameters)
- [Results](#results)
- [References](#references)

## Overview

When ice grows in a soft porous material, it sucks water toward itself. This is called *cryosuction*, and it is what makes segregated ice lenses grow in frozen soil. This project recreates part of the model of Webber (2026) with [deal.II](https://dealii.org), starting from the tutorial step-26 (heat equation).

The unknown is the water fraction ratio `Φ = φ/φ0`, where `Φ = 1` is the untouched gel. The ice is a sphere of radius `a = 1`, and we solve in an octant of a spherical shell `a < r < L`, with `L = 6`.

**Stage 1 – fixed ice sphere, diffusion only.** In dimensionless form

$$\frac{\partial \Phi}{\partial t} = \Delta \Phi, \qquad \Phi(r,0)=1,$$

$$\Phi = 1+\mathcal{T} \ \text{ at } r=a, \qquad \Phi = 1 \ \text{ at } r=L,$$

with zero flux on the three symmetry planes. Here `𝒯` is the undercooling parameter. Since the radius is fixed, there is an exact solution to compare with:

$$\Phi(r,t) = 1 + \mathcal{T}\,\frac{a}{r}\,erfc\!\left(\frac{r-a}{2\sqrt t}\right).$$

**Stage 2 – ice growth rate.** The water arriving at the ice surface makes the sphere grow:

$$\dot a = \frac{\rho}{1+\mathcal{T}}\;\frac{\oint \nabla\Phi\cdot n \,dS}{\oint dS}, \qquad \dot a_{\text{exact}} = \frac{\rho\,\mathcal{T}}{1+\mathcal{T}}\left(\frac1a+\frac{1}{\sqrt{\pi t}}\right).$$

The code computes `ȧ` in two ways and compares both with the exact value.

## Implementation

```mermaid
flowchart TD
    A["make_grid<br/>octant of a spherical shell"] --> B["setup_system<br/>FE_Q(2), matrices M and A"]
    B --> C["Initial condition<br/>Φ = 1"]
    C --> D{"t &lt; end_time?"}
    D -- yes --> E["assemble_time_step<br/>θ-scheme + Dirichlet values"]
    E --> F["solve_time_step<br/>CG + SSOR"]
    F --> G["Diagnostics<br/>VTK, L2 error, profiles, adot"]
    G --> D
    D -- no --> H["Finished"]
```

- **Mesh:** `GridGenerator::quarter_hyper_shell` with `SphericalManifold`, 3 global refinements. Boundary ids: 0 = ice surface, 1 = outer boundary, 2–4 = symmetry planes.
- **Space:** `FE_Q(2)` elements with a `MappingQ(2)` so the curved boundary is represented well.
- **Time:** implicit Euler (`θ = 1`), `dt = 0.01`, up to `t = 1`.
- **Linear solver:** CG with SSOR preconditioner (relative tolerance 1e-10).
- **Growth rate, two ways:**
  - *Gradient:* integrate `∇Φ·n` over the ice surface with `FEFaceValues`. Simple, but about 10 % off.
  - *Residual:* compute the flux from the discrete equations at the ice nodes. Much better, around 0.3–1.4 % off after the first steps.
- The very first time step is left out of the `ȧ` plots because the jump from `Φ = 1` to `1+𝒯` makes it meaningless.

## Folder Structure

```text
cryosuction_BeyondResearch2026/
├── results/               # figures written by the Python scripts
├── .gitignore
├── CMakeLists.txt         # build configuration
├── README.md
├── main.cpp               # entry point
├── cryosuction.h          # Parameters struct and the Cryosuction class
├── cryosuction.cpp        # solver implementation
├── cryosuction_utils.h    # exact solution and helper functions
├── plot_results.py        # Phi profiles and L2 error plots
└── plot_adot.py           # growth rate plots
```

| File | Description |
|---|---|
| `main.cpp` | Creates the `Parameters`, builds the problem and calls `run()` |
| `cryosuction.h/.cpp` | Mesh, assembly, solver, error and growth rate computation, output |
| `cryosuction_utils.h` | Exact solution of Stage 1 and exact `ȧ` |
| `plot_results.py` | Reads `build/profiles.csv` and `build/errors.csv` |
| `plot_adot.py` | Reads `build/adot.csv` |

## Requirements

| Tool | Version | Notes |
|---|---|---|
| deal.II | 9.3 or newer | Must be built with the default options (no MPI needed) |
| C++ compiler | C++17 | `g++` or `clang++` |
| CMake | 3.13 or newer | |
| Python | 3.8 or newer | Only for the plots |
| Python packages | | `numpy`, `pandas`, `matplotlib` |

## Building

```bash
git clone https://github.com/VelasquezE/cryosuction_BeyondResearch2026.git
cd cryosuction_BeyondResearch2026

mkdir build
cd build
cmake -DCMAKE_BUILD_TYPE=Release ..
make
```

This creates the executable `cryosuction` inside `build/`.

If CMake cannot find deal.II, tell it where it is:

```bash
cmake -DCMAKE_BUILD_TYPE=Release -DDEAL_II_DIR=/path/to/dealii ..
```

Use `Release`. A `Debug` build works too but is much slower.

## Results

<p align="center">
  <img src="results/radius_evolution.png" width="45%" alt="Radial profiles">
  <img src="results/phi_error.png" width="45%" alt="Phi error">
</p>
<p align="center">
  <img src="results/adot_evolution.png" width="45%" alt="Growth rate">
  <img src="results/adot_error.png" width="45%" alt="Growth rate error">
</p>

- `Φ` follows the exact solution closely. The error is largest at early times, when the diffusion layer is thinner than one mesh cell.
- The residual flux gives a much better `ȧ` than the plain gradient.

## References

1. J. J. Webber, *Segregated ice growth by cryosuction in three-dimensional soft porous media*, IMA Journal of Applied Mathematics, 2026.
2. deal.II tutorial [step-26](https://dealii.org/current/doxygen/deal.II/step_26.html): heat equation with adaptive meshes.
3. D. Arndt et al., *The deal.II library*, [dealii.org](https://dealii.org).
