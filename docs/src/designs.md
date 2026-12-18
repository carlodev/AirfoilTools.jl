# Design interface

Every parametrization, [`CSTDesign`](cst.md), [`RBFDesign`](rbf.md) and [`HicksHenneDesign`](hickshenne.md), is an
`AirfoilDesign`. An optimizer needs nothing else from it than these functions:

| Function | Returns |
|:---------|:--------|
| `design_parameters(d)` | the design vector `w`, a new vector |
| `with_design_parameters(d, w)` | the design with the vector `w` |
| `airfoil_points(d)` | the points, in physical coordinates |
| `design_frame(d)` | the frame of the parametrization: unit chord, LE at (0, 0), TE midpoint at (1, 0) |
| `default_bounds(d; kwargs...)` | `(lb, ub)`, bounds on `w` for an optimizer |
| `parameter_side(d, i)` | `:top`, `:bottom` or `:both`: the surface that parameter `i` moves |
| `surface_velocity(d, i, side)` | ``∂y/∂w_i`` along `:top`, `:bottom` or `:base`, in the design frame |

## The contract

Every design guarantees, and `test/test_conformance.jl` checks, on a sharp and on a blunt TE:
- `with_design_parameters(d, design_parameters(d))` gives the points of `d` back;
- **purity:** `with_design_parameters` depends on `w` only, never on the vector `d` had:
  `with_design_parameters(with_design_parameters(d, w1), w2)` is `with_design_parameters(d, w2)`;
- the points stay at the same stations, so the LE index and the number of points stay;
- the LE and the TE do not move, so neither does `design_frame(d)`, and a sharp TE stays sharp;
- `surface_velocity(d, i, side)` is the derivative of `with_design_parameters`: it agrees with the central finite
  difference;
- `design_from_record(design_record(d))` is `d` again: the same points, design parameters and surface velocities (see
  [Saving a design](@ref)).

`with_design_parameters` works with any real element type of `w`, so ForwardDiff differentiates through the
points.

## Surface velocities

`surface_velocity(d, i, side)` returns a function. On `:top` and `:bottom`, `f(xd)` is the vertical velocity of the
surface at the chordwise station `xd ∈ [0, 1]` of the design frame. On `:base`, the segment between the two TE points
of a blunt TE, `f(η)` goes from the upper (`η = 0`) to the lower TE point (`η = 1`). Map it to the mesh frame with
`to_physical(design_frame(d), (0, v); vector = true)`.

```@example designs
using AirfoilTools
d = CSTDesign(AirfoilPoints(naca4("2412")...), 6)
v = surface_velocity(d, 2, :top)            # weight 2 moves the upper surface by C(x)·B₂(x)
v(0.1), surface_velocity(d, 2, :bottom)(0.1), surface_velocity(d, 2, :base)(0.5)
```

## Saving a design

`design_record(d)` turns a design into plain values: a `Dict{String,Any}` of numbers, strings, vectors and nested
dictionaries of them, with no Julia struct. Store it in a results file (VMSAdjoint writes one per design with JLD2),
and rebuild the design later with `design_from_record(r)`, even after the design types have changed: the record
carries a format version, and later versions of AirfoilTools keep reading the older ones.

```@example designs
r = design_record(d)
r["type"], r["format_version"], r["w"], sort(collect(keys(r["settings"])))
```

```@example designs
d2 = design_from_record(r)
airfoil_points(d2) == airfoil_points(d), design_parameters(d2) == design_parameters(d)
```

The design parameters are `r["w"]`; the settings are what the type needs to rebuild the design from them:

| `"type"` | `"settings"` | Rebuilt as |
|:---------|:-------------|:-----------|
| `"CSTDesign"` | the stations `xu`, `xl`; the weight counts `nu`, `nl`; `dz`, `N1`, `N2`, `name` | `CSTDesign(wu, wl, xu, xl; dz, N1, N2, name)` |
| `"HicksHenneDesign"` | the baseline `ap0`; the peaks `h_top`, `h_bottom`; `t` | `with_design_parameters(HicksHenneDesign(ap0, h_top, h_bottom; t), w)` |
| `"RBFDesign"` | the baseline `ap0`; the control `x` `cu`, `cl`; the `kernel` name; `support_radius` (`Inf`: global support) | `with_design_parameters(RBFDesign(RBFGeometry(ControlPoints(cu, cl), kernel), ap0), w)` |

- The rebuilt design is the same, exactly: the same points, design parameters and surface velocities.
- The baselines `ap0` are airfoil records: `airfoil_record(ap)` gives the points as plain values (`xu`, `yu`, `xl`,
  `yl`, `name`), and `AirfoilPoints(r)` reads them back.
- An RBF design records its baseline, not its current points, so a design rebuilt after an optimization step morphs
  the same baseline as before.
- An RBF kernel is recorded by name. A kernel of your own is recorded with its module (`"Main.mykernel"`), but
  `design_from_record` cannot rebuild it, and says how to rebuild the design by hand.

## Writing a design

A new design subtypes `AirfoilDesign` and defines `design_parameters`, `with_design_parameters` and
`airfoil_points`. It then gets `design_frame` (from its points) and `surface_velocity` (a central finite difference
of `with_design_parameters`, interpolated linearly between the stations) for free. It should define
`default_bounds` and `parameter_side`, and an exact `surface_velocity` if it has one.

```@example designs
struct ThicknessDesign <: AirfoilDesign      # scales the upper surface by 1 + w[1], the lower by 1 + w[2]
    ap0::AirfoilPoints{Float64}
    w::Vector{Float64}
end
AirfoilTools.design_parameters(d::ThicknessDesign) = copy(d.w)
AirfoilTools.with_design_parameters(d::ThicknessDesign, w::AbstractVector{<:Real}) = ThicknessDesign(d.ap0, w)
AirfoilTools.airfoil_points(d::ThicknessDesign) =
    AirfoilPoints(d.ap0.xu, (1 + d.w[1]) * d.ap0.yu, d.ap0.xl, (1 + d.w[2]) * d.ap0.yl)

t = ThicknessDesign(AirfoilPoints(naca4("0012")...), [0.0, 0.0])
v = surface_velocity(t, 1, :top)             # ∂yu/∂w₁ = yu: 0.06 at the max thickness of the NACA 0012
v(0.3)
```

To save it, define its record and the method that rebuilds it, dispatched on the type name:

```@example designs
AirfoilTools.design_record(d::ThicknessDesign) =
    Dict{String,Any}("type" => "ThicknessDesign", "format_version" => 1, "w" => copy(d.w),
                     "settings" => Dict{String,Any}("ap0" => airfoil_record(d.ap0)))
AirfoilTools.design_from_record(::Val{:ThicknessDesign}, r::AbstractDict) =
    ThicknessDesign(AirfoilPoints(r["settings"]["ap0"]), r["w"])

design_from_record(design_record(t)) isa ThicknessDesign
```

## The v1 names

The v1 functions are deprecated, and will be removed in the next release:

| v1 | v2 |
|:---|:---|
| `get_DesignParameters(d)` | `design_parameters(d)` |
| `create_AirfoilDesign(d, w)` | `with_design_parameters(d, w)` |
| `perturb_DesignParameter(d, i, δ)` | `w = design_parameters(d); w[i] += δ; with_design_parameters(d, w)` |
| `RBFDesign(d, w)` | `with_design_parameters(d, w)` |
| `d.ap` | `airfoil_points(d)` (the field stays) |
