# ChargedParticleDynamics.jl

*Benchmark problems, equilibrium presets, and diagnostics for single-particle plasma dynamics with [GeometricEquations.jl](https://github.com/JuliaGNI/GeometricEquations.jl) and [GeometricIntegrators.jl](https://github.com/JuliaGNI/GeometricIntegrators.jl).*

[![Documentation](https://img.shields.io/badge/docs-stable-blue.svg)](https://juliaplasma.github.io/ChargedParticleDynamics.jl/stable/)
[![Documentation](https://img.shields.io/badge/docs-latest-blue.svg)](https://juliaplasma.github.io/ChargedParticleDynamics.jl/latest/)
[![License](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE.md)
[![CI](https://github.com/JuliaPlasma/ChargedParticleDynamics.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/JuliaPlasma/ChargedParticleDynamics.jl/actions/workflows/CI.yml)
[![codecov](https://codecov.io/gh/JuliaPlasma/ChargedParticleDynamics.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/JuliaPlasma/ChargedParticleDynamics.jl)

## Overview

`ChargedParticleDynamics.jl` provides benchmark equations, equilibrium presets, initialization utilities, conservation diagnostics, and plotting functions for simulating single-particle motion in static electromagnetic fields.

### Model Families

The package organizes its dynamical formulations into five model-family submodules:

- **`ChargedParticle3d`**: Full three-dimensional Lorentz-force dynamics without gyro-averaging, available in canonical (`Canonical`, on $(x, p)$) and noncanonical (`Noncanonical`, on $(x, v)$) formulations (`podeproblem`, `iodeproblem`, `lodeproblem`, `odeproblem`, `sodeproblem`).
- **`PauliParticle3d`**: Three-dimensional Pauli particle dynamics combining full charged-particle motion with the $\mu \lvert B \rvert$ guiding-centre term via a regular Lagrangian (`podeproblem`, `hodeproblem`, `iodeproblem`).
- **`GuidingCenter3d`**: Constrained canonical three-dimensional guiding-centre dynamics with the parallel velocity eliminated by the constraints $v \times b = 0$ (`hodeproblem`, `hodeproblem_canonical`, `hodeproblem_compact`).
- **`GuidingCenter4d`**: Degenerate noncanonical four-dimensional guiding-centre dynamics on $q = (X, u)$ built from the one-form $\vartheta = A + u b$ (`odeproblem`, `iodeproblem`, `iodeproblem_λ`, `lodeproblem`, `iodeproblem_dg`, `lodeproblem_formal_lagrangian`).
- **`GyroKinetics4d`**: Divergence-free four-dimensional gyrokinetic Vlasov characteristics in rescaled time $dt = \omega_{\mathrm{abs}} \, ds$ with $\omega_{\mathrm{abs}} = J B^{\star}_{\parallel}$ (reducing to $B^{\star}_{\parallel} \, ds$ in Cartesian charts) for volume-preserving splittings (`odeproblem`, `sodeproblem`).

### Equilibria, Utilities, and Diagnostics

- **Equilibrium presets**: Each model family contains equilibrium submodules backed by [ElectromagneticFields.jl](https://github.com/JuliaPlasma/ElectromagneticFields.jl) across tokamak (small, medium, and ITER in Cartesian, cylindrical, and toroidal charts), Solov'ev (symmetric, ITER, and ITER with X-point), dipole, quadratic-potential, symmetric, theta-pinch, and singular fields. Each preset exposes `FIELD`, `default_parameters`, `GeometricEquations.jl` problem constructors, and trapped or passing initial conditions where applicable.
- **Physical initialization**: `InitialConditions` and `InitialConditionsGC` compute consistent normalized initial states from physical parameters, paired with model extractors (`charged_particle`, `guiding_center`, `pauli_particle`) and particle constants (`e`, `me`, `mp`, `md`, `mα`).
- **Field caching and coordinates**: `FieldPoints` (`FieldPoint`, `fieldpoint`) evaluates electromagnetic field tensors once per phase-space point in orthogonal charts; `cartesian_solution` transforms axisymmetric solutions into Cartesian coordinates and major radius $(R, X, Y, Z)$; internal helpers `periodic_domain` and `check_chart` manage chart periodicity and consistency.
- **Diagnostics and Poincaré invariants**: Equilibrium modules provide conservation diagnostics (`hamiltonian`, `toroidal_momentum`, `compute_energy`, `compute_energy_error`, `compute_toroidal_momentum`, `compute_toroidal_momentum_error`) and first and second Poincaré integral invariants via [PoincareInvariants.jl](https://github.com/JuliaGNI/PoincareInvariants.jl).
- **Optional plotting extension**: Loading `Makie` (for example `CairoMakie`) together with `LaTeXStrings` enables the `ChargedParticlePlots` extension, providing `plot_fieldlines`, `plot_components`, `plot_trajectory_poloidal`, `plot_trajectory_3d`, `plot_invariant`, `plot_invariant_error`, `plot_poincare_invariant_error`, `plot_poincare_loop`, `plot_poincare_surface`, and `plot_poincare_trajectories`.

## Installation

`ChargedParticleDynamics.jl` requires Julia 1.13 or later. Install it from the Julia package manager:

```julia
using Pkg
Pkg.add("ChargedParticleDynamics")
```

To use the optional `ChargedParticlePlots` extension, also install and load a `Makie` backend (such as `CairoMakie`) and `LaTeXStrings`:

```julia
using Pkg
Pkg.add(["CairoMakie", "LaTeXStrings"])
```

## Quick Start

The example below initializes a 1 MeV deuteron in the cylindrical ITER tokamak equilibrium, constructs a 4D guiding-centre implicit ODE problem, integrates it with a projected variational integrator from `GeometricIntegrators.jl`, and converts the trajectory to Cartesian coordinates. In addition to `ChargedParticleDynamics`, it imports `ElectromagneticFields` and `GeometricIntegrators` directly:

```julia
using Pkg
Pkg.add(["ElectromagneticFields", "GeometricIntegrators"])
```

```julia
using ChargedParticleDynamics
using ChargedParticleDynamics: GuidingCenter4d
using ElectromagneticFields: from_cartesian
using GeometricIntegrators

field = GuidingCenter4d.TokamakIterCylindrical.FIELD
X₀ = Vector(from_cartesian(field, 0, [7.0, 0.0, 0.0]))
ics = InitialConditions(X₀, 0.0, 5π / 16, 1.0e6, md, 1, field)
q₀, μ = guiding_center(ics)

prob = GuidingCenter4d.TokamakIterCylindrical.iodeproblem(
    q₀;
    parameters = (field = field, μ = μ),
    timespan = (0.0, 1000.0),
    timestep = 1.0,
)
sol = integrate(prob, SymmetricProjection(VPRKGauss(1)); f_abstol = 1e-12, max_iterations = 50)
car = cartesian_solution(sol)
```

With `CairoMakie` and `LaTeXStrings` loaded, plot the poloidal projection directly:

```julia
using CairoMakie, LaTeXStrings

fig, ax = plot_trajectory_poloidal(car.R, car.Z, field)
```

## Documentation

Full documentation, including normalization conventions, initialization formulas, model audits, and worked examples, is available online:

- [Stable documentation](https://juliaplasma.github.io/ChargedParticleDynamics.jl/stable/)
- [Latest documentation](https://juliaplasma.github.io/ChargedParticleDynamics.jl/latest/)

## References

- Xinjie Li, Ruili Zhang, Jian Liu, *Approximately symplectic Runge-Kutta methods for the guiding center dynamics*, Journal of Computational Physics **563**, 115069 (2026), [doi:10.1016/j.jcp.2026.115069](https://doi.org/10.1016/j.jcp.2026.115069).
- Ruili Zhang, Jian Liu, Tong Liu, Wenxiang Li, Xiaogang Wang, *Canonical Hamiltonian guiding center theory and classical intrinsic magnetic moment*, Frontiers of Physics **21**(2), 026200 (2026), [doi:10.15302/frontphys.2026.026200](https://doi.org/10.15302/frontphys.2026.026200).
- Jianyuan Xiao, Hong Qin, *Slow manifolds of classical Pauli particle enable structure-preserving geometric algorithms for guiding center dynamics*, [arXiv:2006.03818](https://arxiv.org/abs/2006.03818) (2020).
- Joshua W. Burby, *Guiding center dynamics as motion on a formal slow manifold in loop space*, Journal of Mathematical Physics **61**, 012703 (2020), [doi:10.1063/1.5119801](https://doi.org/10.1063/1.5119801).

## Acknowledgements

Stefan Possaner's contributions to sorting out normalization and initialization are gratefully acknowledged.

## License

`ChargedParticleDynamics.jl` is licensed under the MIT License. See [LICENSE.md](LICENSE.md) for details.

## Contributing

Contributions are welcome. See [CONTRIBUTING.md](CONTRIBUTING.md) for development setup and git
hooks.
