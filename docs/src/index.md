# AirfoilTools.jl

Lightweight airfoil geometry and shape parametrization in Julia:
- airfoil point sets;
- CST (Kulfan) parametrization;
- RBF morphing;
- Hicks–Henne bumps.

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
| `AirfoilCore` | [`AirfoilPoints`](airfoils.md) and its accessors; coordinate files (`read_airfoil`, `write_airfoil_csv`, `dat_to_csv`, `from_url_to_csv`, `naca4`); the unit-chord `DesignFrame`, `rotate` and `chordwise_interpolant`; [thickness and camber](airfoils.md) (`thickness`, `camber`, `max_thickness`, `thickness_penalty`); the [design interface](designs.md) (`AirfoilDesign`, `design_parameters`, `with_design_parameters`, `airfoil_points`, `design_frame`, `default_bounds`, `parameter_side`, `surface_velocity`) |
| `AirfoilCST` | [CST parametrization](cst.md): `CSTDesign`, `cst_fit`, `cst_basis` |
| `AirfoilRBF` | [RBF morphing](rbf.md): `MorphRBF`, the kernels `RBF_CP0` … `RBF_GAUSS` of de Boer et al. (2007), `ControlPoints`, `RBFGeometry`, `RBFDesign` |
| `AirfoilHH` | [Hicks–Henne bumps](hickshenne.md) (Hicks and Henne, 1978): `HicksHenneDesign` |

`using AirfoilTools` exports the names of all four modules. The [API reference](api.md) lists the documented ones.

## Quick start

A CST airfoil with three weights per surface, on a cosine grid of 101 points:

```@example quickstart
using AirfoilTools

d = CSTDesign([0.17, 0.20, 0.22], [-0.17, -0.10, -0.12], 100)
w = design_parameters(d)                   # [wu; wl]
```

A new design with shifted weights, at the same x stations:

```@example quickstart
d2 = with_design_parameters(d, w .+ 0.01)
maximum(d2.ap.yu - d.ap.yu)
```

An airfoil from a contour in Selig order, as `naca4` returns it or `read_airfoil` reads it from a file. Both surfaces start at the leading edge:

```@example quickstart
ap = AirfoilPoints(naca4("2412")...)
leading_edge(ap), trailing_edge(ap), chord(ap)
```

Its CST fit, with 8 weights per surface:

```@example quickstart
CSTDesign(ap, 8)
```
