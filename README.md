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
- RBF morphing;
- Hicks–Henne bumps;
- thickness, camber and a thickness penalty.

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
| `AirfoilCore` | `AirfoilPoints` (upper and lower surface from the leading edge, with trailing-edge and leading-edge detection) and its accessors; coordinate files (`read_airfoil`, `write_airfoil_csv`, `dat_to_csv`, `from_url_to_csv`, `naca4`); the unit-chord `DesignFrame`, `rotate` and `chordwise_interpolant`; `thickness`, `camber`, `max_thickness`, `thickness_penalty`; the design interface (`AirfoilDesign`, `design_parameters`, `with_design_parameters`, `airfoil_points`, `design_frame`, `default_bounds`, `parameter_side`, `surface_velocity`); design records as plain values, for results files (`design_record`, `design_from_record`, `airfoil_record`) |
| `AirfoilCST` | CST parametrization: `CSTDesign` (from weights, or fitted to an airfoil by least squares), `cst_fit`, `cst_basis` |
| `AirfoilRBF` | RBF morphing: `MorphRBF`, the kernels `RBF_CP0` … `RBF_GAUSS`, `ControlPoints`, `RBFGeometry`, `RBFDesign`. Kernels and names after A. de Boer, M. S. van der Schoot and H. Bijl, *Mesh deformation based on radial basis function interpolation*, Computers & Structures 85, 2007, [doi:10.1016/j.compstruc.2007.01.013](https://doi.org/10.1016/j.compstruc.2007.01.013) |
| `AirfoilHH` | Hicks–Henne bumps: `HicksHenneDesign`, after R. M. Hicks and P. A. Henne, *Wing design by numerical optimization*, Journal of Aircraft 15, 1978, [doi:10.2514/3.58379](https://doi.org/10.2514/3.58379) |

`using AirfoilTools` exports the names of all four modules.

## Quick start

```julia
using AirfoilTools

# CST airfoil: three weights per surface, 101 points on a cosine grid
d = CSTDesign([0.17, 0.20, 0.22], [-0.17, -0.10, -0.12], 100)

w = design_parameters(d)                   # [wu; wl]
d2 = with_design_parameters(d, w .+ 0.01)  # same x stations, new weights

# The trailing edge is sharp by default; dz is half its thickness
b = CSTDesign([0.17, 0.20, 0.22], [-0.17, -0.10, -0.12], 100; dz = 0.0025)

# An airfoil from a contour: here NACA 2412, or read_airfoil("file.csv")
ap = AirfoilPoints(naca4("2412")...)
leading_edge(ap), trailing_edge(ap), chord(ap)
x, y, i_le = selig(ap)                   # back to one Selig-ordered contour

# Its CST fit: 8 weights per surface, by least squares
f = CSTDesign(ap, 8)

# An RBF design of it: the y of 3 + 3 control points, morphing the baseline
xc = [0.2, 0.5, 0.8]
r = RBFDesign(RBFGeometry(ControlPoints(xc, xc), RBFFunctionLocalSupport(RBF_CP4, 0.5)), ap)
r2 = with_design_parameters(r, design_parameters(r) .+ 0.01)

# Hicks–Henne: 5 + 5 bumps on the baseline; the parameters are their amplitudes
h = HicksHenneDesign(ap, 5)
h2 = with_design_parameters(h, [0, 0, 0.01, 0, 0, zeros(5)...])   # the upper bump at x = 0.5, 0.01 up

# What an optimizer needs: bounds, and the exact surface velocity ∂y/∂wᵢ of each parameter
lb, ub = default_bounds(f)
v = surface_velocity(f, 2, :top)         # a function of the chordwise station x ∈ [0, 1]
p = thickness_penalty(airfoil_points(h2)) # penalizes the stations thinner than 0.5 % of the chord

# A design as plain values (numbers, strings, vectors) for a results file, and back, exactly
r = design_record(h2)                    # Dict("type" => "HicksHenneDesign", "w" => ..., "settings" => ...)
h3 = design_from_record(r)
```

## Documentation

The [documentation](https://carlodev.github.io/AirfoilTools.jl/dev/) has guides on airfoil points, CST airfoils, RBF morphing, Hicks–Henne bumps and the design interface, and the API reference. To build it locally:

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
