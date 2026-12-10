# CST airfoils

The class-shape transformation (CST, [Kulfan 2008](https://doi.org/10.2514/1.29958)) describes each surface as

```math
y(x) = C(x) \sum_{i=1}^{n} w_i B_i(x) \pm x\, d_z, \qquad C(x) = x^{N_1} (1 - x)^{N_2},
```

where ``B_i`` are the Bernstein polynomials of degree ``n - 1`` and the ``w_i`` are the weights. The default
exponents ``N_1 = 0.5``, ``N_2 = 1`` give a round nose and a pointed tail. ``d_z`` is half the thickness of the
trailing edge: ``+d_z`` on the upper surface and ``-d_z`` on the lower one. The airfoil lives in the design frame:
unit chord, LE at the origin.

The surface is linear in the weights: ``y = A w + x\, d_z``, where `A = cst_basis(x, n, N1, N2)`. Column ``i`` of
`A` is ``\partial y / \partial w_i``. The same matrix evaluates the airfoil and fits it.

## A CST airfoil

`CSTDesign(wu, wl, N)` evaluates the weights on a cosine grid of `N + 1` contour points (`N` even), clustered at the
LE and the TE:

```@example cst
using AirfoilTools

d = CSTDesign([0.17, 0.20, 0.22, 0.18], [-0.17, -0.10, -0.12, -0.05], 100; dz = 0.002)
```

The points are an [`AirfoilPoints`](airfoils.md). `selig` gives the closed contour, and `write_airfoil_csv` writes
it:

```@example cst
ap = airfoil_points(d)
x, y, i_le = selig(ap)
(x[1], y[1]), (x[i_le], y[i_le]), (x[end], y[end])
```

`CSTDesign(wu, wl, xu, xl)` evaluates the weights at given stations instead, from 0 to 1, one vector per surface.

## Fitting an airfoil

`CSTDesign(ap, nu, nl)` fits `nu` upper and `nl` lower weights to the airfoil `ap`, at its own points. The fit is a
linear least-squares problem, so it is exact and fast, and needs no optimizer or starting guess. It works in the
design frame of `ap`, so the chord, position and pitch of `ap` do not matter. By default the fit keeps the trailing
edge of `ap`; see [below](#Sharp-or-blunt-trailing-edge) to close it or set its thickness.

The error of the fit on NACA 0012 (sharp TE, 201 points) against the number of weights per surface, in chords. The
largest error is at the nose:

```@example cst
naca = AirfoilPoints(naca4("0012")...)
[(n, maximum(abs, CSTDesign(naca, n).ap.yu - naca.yu)) for n in (4, 6, 8, 10)]
```

A fit also smooths and refines coarse or noisy data: fit a few weights, then evaluate them on a fine grid with
`CSTDesign(d, N)`.

```@example cst
coarse = AirfoilPoints(naca4("2412"; n = 15)...)      # 31 points
fine = CSTDesign(CSTDesign(coarse, 6, 4), 300)         # 6 + 4 weights, 301 points
```

## Sharp or blunt trailing edge

The trailing edge (TE) of a CST airfoil is the pair of points `(1, ±dz)`: `dz = 0` gives a sharp TE, and `dz > 0` a
blunt one, `2dz` thick. You choose it when you build the design:

| You want | Call |
|:---------|:-----|
| a sharp TE, from weights | `CSTDesign(wu, wl, N)` |
| a blunt TE, from weights | `CSTDesign(wu, wl, N; dz = t / 2)`, for a TE `t` chords thick |
| the TE of an airfoil you fit | `CSTDesign(ap, nu, nl)` |
| that airfoil with a sharp TE | `CSTDesign(ap, nu, nl; dz = 0)` |
| that airfoil with another TE thickness | `CSTDesign(ap, nu, nl; dz = t / 2)` |

`dz` then stays fixed: it is not a design parameter. An optimizer changes only the weights, and the weights move
neither the LE `(0, 0)` nor the TE points. So a sharp TE stays sharp, a blunt TE keeps its base, and the mesh around
the airfoil keeps its topology.

Changing the TE thickness changes the whole airfoil a little, since `dz` enters each surface as `±x dz`, but most
of the change is near the TE. NACA 6422 fitted with a TE 0.45 % of the chord thick, and with a sharp one:

```@example cst
n6422 = AirfoilPoints(naca4("6422")...)
blunt = CSTDesign(n6422, 8; dz = 0.00225)
sharp = CSTDesign(n6422, 8; dz = 0)
trailing_edge(blunt.ap), trailing_edge(sharp.ap)
```

```@example cst
front = blunt.ap.xu .< 0.8                               # largest change over the front 80 % of the chord
maximum(abs, blunt.ap.yu[front] - sharp.ap.yu[front])
```

## As a design

A `CSTDesign` is an `AirfoilDesign`, and its design vector is the weights, upper first:
`design_parameters(d) == [wu; wl]`. `with_design_parameters(d, w)` is the same design with the weights `w`,
evaluated at the same stations and with the same `dz` as `d`. It is a pure function of `w`, so the result does not
depend on the weights `d` had.

```@example cst
w = design_parameters(d)
d2 = with_design_parameters(d, w .+ 0.01)
d2.ap.xu == d.ap.xu, trailing_edge(d2.ap) == trailing_edge(d.ap)
```

The points are generic in the element type of `w`, so ForwardDiff differentiates through them:

```julia
using ForwardDiff
J = ForwardDiff.jacobian(w -> airfoil_points(with_design_parameters(d, w)).yu, w)   # == cst_basis(d.ap.xu, 4)
```

Weight `i` moves its own surface by `C(x)·Bᵢ(x)`, exactly: that is `surface_velocity(d, i, :top)` (or `:bottom`).
`dz` is fixed, so the base never moves. `default_bounds(d)` lets the three nose weights of each surface move by
`±Δnose` (0.03) only, and the others within VMSAdjoint's box. The
[design interface](designs.md) has the full contract, and the deprecated v1 names.

## Coming from AirfoilGmsh

AirfoilGmsh's CST functions map to `CSTDesign` as follows. Note that `CSTDesign` takes the upper weights first.

| AirfoilGmsh | AirfoilTools |
|:------------|:-------------|
| `CST_airfoil(wl, wu, dz, N)` | `selig(CSTDesign(wu, wl, N; dz).ap)[1:2]` |
| `cst2csv(wl, wu, dz, N; airfoil_name)` | `write_airfoil_csv("$(airfoil_name)_CST.csv", CSTDesign(wu, wl, N; dz).ap)` |
| `cst_fit(x, y, n; dz, N1, N2)` | `cst_fit(x, y, n; dz, N1, N2)` |
| `increase_resolution_airfoil(file, N; n_upper, n_lower)` | `CSTDesign(CSTDesign(AirfoilPoints(read_airfoil(file)...), n_upper, n_lower), N)` |

`increase_resolution_airfoil` used `dz = 0` unless told otherwise. `CSTDesign(ap, nu, nl)` takes `dz` from the TE of
the airfoil.
