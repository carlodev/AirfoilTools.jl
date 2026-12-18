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
  difference.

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

## The v1 names

The v1 functions are deprecated, and will be removed in the next release:

| v1 | v2 |
|:---|:---|
| `get_DesignParameters(d)` | `design_parameters(d)` |
| `create_AirfoilDesign(d, w)` | `with_design_parameters(d, w)` |
| `perturb_DesignParameter(d, i, δ)` | `w = design_parameters(d); w[i] += δ; with_design_parameters(d, w)` |
| `RBFDesign(d, w)` | `with_design_parameters(d, w)` |
| `d.ap` | `airfoil_points(d)` (the field stays) |
