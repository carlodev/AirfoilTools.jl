<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/src/assets/logo-dark.svg">
    <img src="docs/src/assets/logo.svg" width="520" alt="AirfoilTools.jl">
  </picture>
</p>

<p align="center">
  <a href="https://github.com/carlodev/AirfoilTools.jl/actions/workflows/CI.yml?query=branch%3Amaster"><img src="https://github.com/carlodev/AirfoilTools.jl/actions/workflows/CI.yml/badge.svg?branch=master" alt="CI"></a>
  <a href="https://carlodev.github.io/AirfoilTools.jl/dev/"><img src="https://img.shields.io/badge/docs-dev-blue.svg" alt="Docs dev"></a>
  <a href="https://codecov.io/gh/carlodev/AirfoilTools.jl"><img src="https://codecov.io/gh/carlodev/AirfoilTools.jl/branch/master/graph/badge.svg" alt="Coverage"></a>
</p>

Lightweight airfoil geometry and shape parametrization in Julia:
- airfoil point sets;
- CST (Kulfan) parametrization;
- RBF morphing.

AirfoilTools is the geometry core of a shape-optimization pipeline, and runs on every MPI rank of the optimizer. So it depends only on Julia standard libraries, and its geometry kernels are meant to work with ForwardDiff.

> **Status:** under active refactoring. The API will change before the first registered release. Breaking changes are listed in [NEWS.md](NEWS.md).

## Installation

AirfoilTools is not registered yet. It requires Julia 1.12 and is tested on 1.12.6.

```julia
using Pkg
Pkg.add(url = "https://github.com/carlodev/AirfoilTools.jl")
```

## Modules

| Module | Contents |
|---|---|
| `AirfoilCore` | `AirfoilPoints` (upper and lower surface from the leading edge, with trailing-edge and leading-edge detection) and its accessors; coordinate files (`read_airfoil`, `write_airfoil_csv`, `dat_to_csv`, `from_url_to_csv`, `naca4`); the unit-chord `DesignFrame` and `rotate`; the abstract types `AirfoilDesign` and `DesignParameters` and the design interface (`get_DesignParameters`, `create_AirfoilDesign`, `perturb_DesignParameter`) |
| `AirfoilCST` | CST parametrization: `CSTweights`, `CSTGeometry`, `AirfoilCSTDesign`, `airfoil_from_cst` |
| `AirfoilRBF` | RBF morphing: `MorphRBF`, the kernels `RBF_CP0` … `RBF_GAUSS`, `ControlPoints`, `RBFGeometry`, `RBFDesign` |

`using AirfoilTools` exports the names of all three modules.

## Quick start

```julia
using AirfoilTools

# CST airfoil: three weights per side, 101 points on a cosine grid
cst = CSTGeometry(cstw = CSTweights([0.17, 0.20, 0.22], [-0.17, -0.10, -0.12]))
d = AirfoilCSTDesign(cst, 100)

w = get_DesignParameters(d)              # [wu; wl]
d2 = create_AirfoilDesign(d, w .+ 0.01)  # same x stations, new weights

# An airfoil from a contour: here NACA 2412, or read_airfoil("file.csv")
ap = AirfoilPoints(naca4("2412")...)
leading_edge(ap), trailing_edge(ap), chord(ap)
x, y, n_upper = selig(ap)                # back to one Selig-ordered contour
```

## Documentation

The [documentation](https://carlodev.github.io/AirfoilTools.jl/dev/) has the API reference. To build it locally:

```
julia --project=docs -e "using Pkg; Pkg.instantiate()"
julia --project=docs docs/make.jl
```

## Examples

The scripts in `examples/` have their own environment, because they use Plots:

```
julia --project=examples -e "using Pkg; Pkg.instantiate()"
julia --project=examples examples/CST/EX1.jl
```

## Tests

```
julia --project -e "using Pkg; Pkg.test()"
```

## License

MIT, see [LICENSE](LICENSE).
