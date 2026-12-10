# Airfoil points

`AirfoilPoints` is the point set that the rest of the package works on: the parametrizations produce it, and the
mesh and the solver read it. It holds two surfaces, both from the leading edge (LE) to the trailing edge (TE):

- `xu`, `yu`: the upper surface;
- `xl`, `yl`: the lower surface;
- `name`: the airfoil name, possibly empty.

Both surfaces start at the same LE point. That point is the only split between the upper and the lower surface:
nothing else decides which side a point is on. A sharp TE is the last point of both surfaces. A blunt TE has two
distinct last points, and the segment between them is the **base**.

## From a contour

Airfoil files list the outline as one closed contour, in Selig order: from the TE over the upper surface to the LE,
then back along the lower surface. `AirfoilPoints(x, y)` splits such a contour:

```@example points
using AirfoilTools

x, y = naca4("2412")                # a NACA 4-digit airfoil, in Selig order
ap = AirfoilPoints(x, y; name = "NACA 2412")
```

```@example points
leading_edge(ap), trailing_edge(ap), chord(ap), is_sharp(ap)
```

The split takes four steps:

1. **Closing point.** If the last point is within `closing_tol` (default 0.5 %) of the chord from the first one, it
   closes the outline and is dropped. So a TE gap thinner than that is read as a sharp TE.
2. **Trailing edge.** The TE is blunt if the two end points are the corners of a base. Otherwise it is sharp, at the
   first point.
3. **Orientation.** A clockwise contour is reversed.
4. **Leading edge.** The LE is the point farthest from the TE midpoint, as in XFOIL. Give its index with `i_le` to
   override this.

None of these steps depends on the orientation of the chord. So a contour that is scaled, moved or pitched by the
angle of attack splits at the same points:

```@example points
pitched = AirfoilPoints(rotate(x, y, -deg2rad(8))...)
pitched.xu ≈ rotate(ap, -deg2rad(8)).xu
```

## Files

`read_airfoil` reads a two-column CSV file (with or without a header) as a contour. `dat_to_csv` converts a Selig or
Lednicer `.dat` file, and `from_url_to_csv` downloads one, for example from the UIUC database.

```@example points
file = write_airfoil_csv(joinpath(mktempdir(), "naca2412.csv"), ap)
AirfoilPoints(read_airfoil(file)...) == AirfoilPoints(x, y)
```

`selig` goes back from the two surfaces to one contour. It returns the coordinates and the index of the LE, and
`write_airfoil_csv(file, ap)` writes that contour.

```@example points
xs, ys, i_le = selig(ap)
length(xs), i_le
```

## The design frame

The parametrizations work on a unit chord, with the LE at (0, 0) and the TE midpoint at (1, 0). `DesignFrame(ap)`
is the similarity transform (scale, rotation, translation) between the coordinates of `ap` and that frame:

```@example points
x0, y0 = naca4("0012")
ap2 = AirfoilPoints(rotate(2 .* x0 .+ 0.5, 2 .* y0, -deg2rad(5))...)   # chord 2, moved, pitched up by 5°
f = DesignFrame(ap2)
f.chord, rad2deg(f.angle)
```

```@example points
to_design(f, ap2) ≈ AirfoilPoints(x0, y0)
```

`to_design` and `to_physical` map points, coordinate vectors or whole airfoils between the two frames. With
`vector = true` they map displacements, which are rotated and scaled but not moved. `rotate(p, α)` turns points
counterclockwise by `α` radians, so an airfoil at the angle of attack `aoa` (degrees) is
`rotate(ap, -deg2rad(aoa))`.
