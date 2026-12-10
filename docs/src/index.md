# AirfoilTools.jl

Lightweight airfoil geometry and shape parametrization in Julia:
- airfoil point sets;
- CST (Kulfan) parametrization;
- RBF morphing.

AirfoilTools is the geometry core of a shape-optimization pipeline, and runs on every MPI rank of the optimizer. So it depends only on Julia standard libraries, and its geometry kernels are meant to work with ForwardDiff.

!!! warning "Under active refactoring"
    The API will change before the first registered release. Breaking changes are listed in [NEWS.md](https://github.com/carlodev/AirfoilTools.jl/blob/master/NEWS.md).

## Installation

AirfoilTools is not registered yet. It requires Julia 1.12 and is tested on 1.12.6.

```julia
using Pkg
Pkg.add(url = "https://github.com/carlodev/AirfoilTools.jl")
```

## Modules

| Module | Contents |
|:-------|:---------|
| `AirfoilCore` | `AirfoilPoints` (upper and lower surface from the leading edge, with trailing-edge and leading-edge detection) and its accessors; coordinate files (`read_airfoil`, `write_airfoil_csv`, `dat_to_csv`, `from_url_to_csv`, `naca4`); the unit-chord `DesignFrame` and `rotate`; the abstract types `AirfoilDesign` and `DesignParameters` and the design interface (`get_DesignParameters`, `create_AirfoilDesign`, `perturb_DesignParameter`) |
| `AirfoilCST` | CST parametrization: `CSTweights`, `CSTGeometry`, `AirfoilCSTDesign`, `airfoil_from_cst` |
| `AirfoilRBF` | RBF morphing: `MorphRBF`, the kernels `RBF_CP0` … `RBF_GAUSS`, `ControlPoints`, `RBFGeometry`, `RBFDesign` |

`using AirfoilTools` exports the names of all three modules. The [API reference](api.md) lists the documented ones.

## Quick start

A CST airfoil with three weights per side, on a cosine grid of 101 points:

```@example quickstart
using AirfoilTools

cst = CSTGeometry(cstw = CSTweights([0.17, 0.20, 0.22], [-0.17, -0.10, -0.12]))
d = AirfoilCSTDesign(cst, 100)

w = get_DesignParameters(d)              # [wu; wl]
```

A new design with shifted weights, on the same x stations:

```@example quickstart
d2 = create_AirfoilDesign(d, w .+ 0.01)
maximum(d2.ap.yu - d.ap.yu)
```

An airfoil from a contour in Selig order, as `naca4` returns it or `read_airfoil` reads it from a file. Both surfaces start at the leading edge:

```@example quickstart
ap = AirfoilPoints(naca4("2412")...)
leading_edge(ap), trailing_edge(ap), chord(ap)
```
