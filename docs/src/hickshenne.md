# Hicks–Henne bumps

Hicks–Henne bump functions add smooth, local bumps to a baseline airfoil. Each design parameter is the amplitude of
one bump, so its effect is easy to read; the shape is linear in the amplitudes; and the bumps leave the leading and
the trailing edge in place. This makes them a common choice for aerodynamic shape optimization, from the original
work on wings to adjoint-based airfoil design:

> R. M. Hicks and P. A. Henne, "Wing design by numerical optimization", *Journal of Aircraft* 15(7), 407–412, 1978.
> [doi:10.2514/3.58379](https://doi.org/10.2514/3.58379)

## The bump

On the chordwise station ``x ∈ [0, 1]``, the bump with its peak at the station ``h`` is

```math
b(x) = \sin^t\left(π x^m\right), \qquad m = \frac{\ln 0.5}{\ln h}.
```

The power ``x^m`` maps ``h`` to ``1/2``, where the sine peaks: so ``b(h) = 1``, and ``b(0) = b(1) = 0``. Below, three
bumps with the same width and their peaks at ``h = 0.2``, ``0.5`` and ``0.8``:

![Three Hicks–Henne bumps with t = 3: each rises from 0 at x = 0 to 1 at its peak station h (0.2, 0.5, 0.8) and falls back to 0 at x = 1; the bump at 0.2 has a long tail towards the trailing edge, the one at 0.8 a long tail towards the leading edge.](assets/hh_peaks.svg)

The exponent ``t`` sets the width: the larger ``t``, the narrower the bump, and the more local its effect.

![One Hicks–Henne bump at h = 0.3 for t = 2, 3 and 5: all three peak at 1 at x = 0.3; t = 2 is the widest and t = 5 the narrowest.](assets/hh_width.svg)

`AirfoilTools.hicks_henne_bump(x, h, t)` evaluates it (public, not exported):

```@example hh
using AirfoilTools
using AirfoilTools: hicks_henne_bump
hicks_henne_bump(0.3, 0.3, 3), hicks_henne_bump(0.0, 0.3, 3), hicks_henne_bump(1.0, 0.3, 3)
```

## A Hicks–Henne design

`HicksHenneDesign(ap0, n, nl = n; t = 3)` puts `n` bumps on the upper surface and `nl` on the lower surface of the
baseline airfoil `ap0`. In the [design frame](airfoils.md) of `ap0`, each surface ``s`` moves vertically by

```math
Δy_s(x) = \sum_i a_{s,i}\, b_i(x).
```

The design parameters are the amplitudes ``a``, upper surface first, in chords. They start at zero, so the design is
the baseline:

```@example hh
ap = AirfoilPoints(naca4("0012")...)
d = HicksHenneDesign(ap, 5)
d.h_top, design_parameters(d)
```

A new design vector moves the surfaces. Below, the upper bump at ``h = 0.5`` goes up by 0.02 chord and the lower bump
at ``h = 0.25`` down by 0.015, on three bumps per surface:

```@example hh
d3 = HicksHenneDesign(ap, [0.25, 0.5, 0.75])
d4 = with_design_parameters(d3, [0, 0.02, 0, -0.015, 0, 0])
maximum(d4.ap.yu - ap.yu), leading_edge(d4.ap) == leading_edge(ap), trailing_edge(d4.ap) == trailing_edge(ap)
```

![A NACA 0012, and the same airfoil with an upper bump of amplitude 0.02 at h = 0.5 and a lower bump of amplitude −0.015 at h = 0.25: the upper surface is raised around mid-chord, the lower surface lowered around the first quarter, and the leading and trailing edges are unchanged.](assets/hh_airfoil.svg)

## Choosing the bumps

- **Number and peaks.** `HicksHenneDesign(ap0, n, nl)` puts the peaks on a cosine distribution,
  `AirfoilTools.hicks_henne_peaks(n)`: denser near the leading and the trailing edge, where the shape is most
  sensitive. `HicksHenneDesign(ap0, h_top, h_bottom)` takes them as given, inside ``(0, 1)``.
- **Width.** `t = 3` by default; 2 to 5 is the usual range. Bumps should overlap their neighbours, so that the
  amplitudes can move every part of the surface: with many bumps, a larger ``t`` keeps each one local; with few, a
  smaller ``t`` covers the gaps.
- **Near the ends.** A peak close to 0 or 1 makes a lopsided bump, steep on the near side and with a long tail on
  the other (see ``h = 0.2`` and ``h = 0.8`` above). Peaks very close to the leading edge move its curvature quickly.

## What a design guarantees

- **The leading and the trailing edge do not move.** Every bump vanishes at ``x = 0`` and ``x = 1``. On a blunt
  trailing edge, ``x`` is scaled on each surface so that the bumps vanish at its trailing-edge point: the base does
  not move, and a sharp trailing edge stays sharp.
- **Pure and linear.** `with_design_parameters(d, a)` always adds the bumps to the baseline, so it depends on `a`
  only. The points are linear in `a`, so the surface velocity is exactly the bump, and ForwardDiff differentiates
  through the points:

  ```@example hh
  v = surface_velocity(d, 3, :top)            # the upper bump at h = 0.5
  v(0.5), v(0.25), surface_velocity(d, 3, :bottom)(0.5)
  ```

- **Any frame.** The bumps live in the design frame: chord, position and pitch of the baseline do not matter, and
  the points that a design vector does not move stay exactly where they are.
- **Bounds.** `default_bounds(d; amplitude = 0.01)`: every amplitude within ±1 % of the chord.

The bumps of the two surfaces can cross: keep the airfoil thick enough with a [thickness penalty](airfoils.md), whose
gradient ForwardDiff gives through the design:

```julia
using ForwardDiff
g = ForwardDiff.gradient(a -> thickness_penalty(airfoil_points(with_design_parameters(d, a))), design_parameters(d))
```

## Hicks–Henne, CST or RBF?

| | CST | RBF | Hicks–Henne |
|:--|:----|:----|:------------|
| Parameters | the weights of a class-shape function | the `y` of control points | the amplitudes of bumps |
| Baseline | fitted, by least squares | kept, and morphed | kept, and bumps added |
| Reach of a parameter | the whole surface | the support radius | the width of the bump |
| `surface_velocity` | ``C(x)\,B_i(x)`` | the morph of a unit move | ``b_i(x)`` |
| `default_bounds` | a box at the nose, an absolute box elsewhere | VMSAdjoint's rule | ±0.01 chord |

All three are linear in their parameters, keep the leading and the trailing edge, and follow the
[design interface](designs.md).
