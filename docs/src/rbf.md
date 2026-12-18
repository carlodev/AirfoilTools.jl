# RBF morphing

Radial basis function (RBF) interpolation moves a few nodes by given displacements and spreads the motion smoothly
to every other point. AirfoilTools uses it to morph airfoils, and `RBFDesign` builds an [`AirfoilDesign`](designs.md)
on it. The kernels, and their names, follow

> A. de Boer, M. S. van der Schoot and H. Bijl, "Mesh deformation based on radial basis function interpolation",
> *Computers & Structures* 85(11–14), 784–795, 2007.
> [doi:10.1016/j.compstruc.2007.01.013](https://doi.org/10.1016/j.compstruc.2007.01.013)

## Kernels

| Kernel | de Boer et al. | ``φ`` | Support |
|:-------|:---------------|:------|:--------|
| `RBF_CP0` | CP C0 | ``(1-ξ)^2`` | compact |
| `RBF_CP2` | CP C2 | ``(1-ξ)^4 (4ξ + 1)`` | compact |
| `RBF_CP4` | CP C4 | ``(1-ξ)^6 (35ξ^2/3 + 6ξ + 1)`` | compact |
| `RBF_CP6` | CP C6 | ``(1-ξ)^8 (32ξ^3 + 25ξ^2 + 8ξ + 1)`` | compact |
| `RBF_CTPS0` | CTPS C0 | ``(1-ξ)^5`` | compact |
| `RBF_CTPS1` | CTPS C1 | ``1 + \frac{80}{3}ξ^2 - 40ξ^3 + 15ξ^4 - \frac{8}{3}ξ^5 + 20ξ^2 \log ξ`` | compact |
| `RBF_IQB` | IQB | ``1/(1 + r^2)`` | global |
| `RBF_GAUSS` | Gaussian | ``e^{-r^2}`` | global |

The compact polynomials (CP) are Wendland's functions. A compact kernel takes ``ξ = r/R``, the distance ``r`` over
the support radius ``R``, and is 0 from ``r = R``: wrap it in `RBFFunctionLocalSupport(RBF_CP4, R)`. A global
kernel takes the distance itself: `RBFFunctionGlobalSupport(RBF_GAUSS)`. Either one is callable, `f(r)`.

```@example rbf
using AirfoilTools
f = RBFFunctionLocalSupport(RBF_CP4, 0.5)
f(0.0), f(0.25), f(0.5)
```

## Morphing points

`MorphRBF(points, movenodes, fixnodes, displacement, f)` moves the `movenodes` by `displacement`, keeps the
`fixnodes`, and interpolates the motion to the `points`. The nodes must be distinct. The solve is direct.

```@example rbf
line = [[x, 0.0] for x in 0:0.25:1]
moved = MorphRBF(line, [[0.5, 0.0]], [[0.0, 0.0], [1.0, 0.0]], [[0.0, 0.1]], RBFFunctionLocalSupport(RBF_CP2, 1.0))
last.(moved)
```

`AirfoilPoints2vv(ap)` and `vv2AirfoilPoints(v, ap)` convert an airfoil to this list of points and back.

## An RBF design

`RBFDesign(RBFGeometry(control_points, f), ap)` morphs the baseline airfoil `ap` through control points on its
surfaces. `ControlPoints(xu, xl)` gives their chordwise positions on the upper and on the lower surface, in the
[design frame](airfoils.md) (fractions of the chord, from the LE). Each control point sits on the station of its
surface nearest to its `x`. Its design parameter is the `y` of that station.

```@example rbf
ap = AirfoilPoints(naca4("0012")...)
xc = [0.1, 0.3, 0.5, 0.7, 0.9]
d = RBFDesign(RBFGeometry(ControlPoints(xc, xc), RBFFunctionLocalSupport(RBF_CP4, 0.5)), ap)
```

A design vector `w` moves each control station vertically, by `w - w0` from the baseline `w0`. The RBF interpolation
moves the other points of the surface, with the other surface, the LE and the TE as fixed nodes:

```@example rbf
w = design_parameters(d)
w[3] += 0.02                        # the upper control point at x = 0.5, 0.02 up
d2 = with_design_parameters(d, w)
i = argmin(abs.(ap.xu .- 0.5))
d2.ap.yu[i] - ap.yu[i] ≈ 0.02, d2.ap.yl == ap.yl, leading_edge(d2.ap) == leading_edge(ap), trailing_edge(d2.ap) == trailing_edge(ap)
```

The moves are vertical in the design frame. For this NACA 0012 it is the physical frame; for an airfoil that is
scaled, rotated or moved, `with_design_parameters` maps them to physical displacements, and the points that do not
move stay exactly where they are.

The rules:
- **History-free.** `with_design_parameters(d, w)` always morphs the baseline, and every control point of a surface
  is a node, the unmoved ones with zero displacement. So the morph is linear in `w`, and the result depends only on
  `w`, never on the path that led to it.
- **The parameters are the points.** For any `w`, the control stations sit at `y = w`, so
  `design_parameters(RBFDesign(rbfg, airfoil_points(d2))) == w`.
- **One surface each.** A parameter moves its own surface only (`parameter_side(d, i)`), and the LE and the TE never
  move, sharp or blunt.
- **Placement.** A control station must not be the LE or the TE station, and two control points of a surface must not
  share a station: the constructor throws an `ArgumentError` otherwise. Keep the control points away from the ends
  (for example `LinRange(0.05, 0.95, n)`) and spaced at least as far apart as the stations.
- **Support radius.** ``R`` is in chords, as the design frame. A larger ``R`` spreads each move over more of the
  surface.

The morph of a unit move of control point `i` is its exact surface velocity, at the stations of the design:

```@example rbf
v = surface_velocity(d, 3, :top)
v(0.5), v(0.3), v(0.0)
```

The baseline and its two morph matrices are built once, by `RBFDesign(rbfg, ap)`, and shared by every design made
from it: `with_design_parameters` is a matrix-vector product per surface. It works with any element type of `w`,
including `ForwardDiff.Dual`.
