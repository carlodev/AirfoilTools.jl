# AirfoilTools.jl release notes

## Unreleased

An integration refactor is in progress. Every breaking rename is listed here as **old name → new name**, so that downstream packages can follow it.

### Changed
- Julia 1.12 or later is required (`julia = "1.12"`); CI runs Julia 1.12.6 on Ubuntu and Windows.
- Removed the unused dependencies Revise, Plots, XLSX, FileIO and Dierckx. None of their names was re-exported.
- Removed CSV and DataFrames. Coordinate files are read with the standard library only, and `Downloads` (a standard library) is a new dependency.
- Documentation with Documenter (`docs/`): home page and API reference, with the package logo. The README shows the logo too.
- The examples have their own environment (`examples/Project.toml`, with Plots). The unfinished `examples/CST/EX3.jl` moved to `examples/legacy/`.

### Breaking: `AirfoilPoints`
- `AirfoilPoints` is now `AirfoilPoints{T<:Real}`, with the fields `xu, yu, xl, yl` and `name`.
- The constructor takes the coordinates surface by surface: `AirfoilPoints(xu, xl, yu, yl)` → `AirfoilPoints(xu, yu, xl, yl; name = "")`.
- The point layout changed:
  - **before:** `xu` ran from the trailing edge to the leading edge, and the leading-edge point belonged to the lower surface only;
  - **now:** both surfaces run from the leading edge to the trailing edge and start at the same leading-edge point. A sharp trailing edge is the last point of both surfaces.
- The constructor checks the layout: equal lengths of x and y, at least 3 points per surface, and the same first point on both surfaces.
- `AirfoilPoints(v)` and `AirfoilPoints(xu, xl)` are removed. `AirfoilPoints(x, y)` now builds an airfoil from a closed contour, in Selig order or reversed (see below).
- `Base.similar(::AirfoilPoints)` is removed.

### Changed behaviour
- **Reading a file.** The upper and lower surfaces are now split by the trailing-edge and leading-edge detection ported from AirfoilGmsh, instead of at the point with the smallest `|x|`:
  - the leading edge is the contour point farthest from the trailing-edge midpoint (XFOIL's definition), so the split also works on a contour that is rotated, scaled or translated;
  - the keyword `i_le` sets the leading edge by hand.
- **Closing point.** A last point closer than 0.5 % of the chord to the first point is taken as the closing point of the contour and dropped. A blunt trailing edge thinner than that is therefore read as sharp, as in AirfoilGmsh: `n0012.csv` (gap 0.25 % of the chord) is now sharp. Pass `closing_tol = 0` to keep such a trailing edge blunt.
- **`airfoil_from_cst(cst, N)`** (and `AirfoilCSTDesign(cst, N)`):
  - `N` must be even and at least 4; otherwise it throws an `ArgumentError`;
  - each surface gets `N/2 + 1` points from the leading edge (before: the upper surface had `N/2` points and no leading edge).
- `airfoil_from_cst(cst, x::Vector)` no longer overwrites `x`.
- An RBF design keeps the leading-edge point of the original airfoil exactly.

### Added
- `AirfoilPoints(x, y; i_le = nothing, name = "", closing_tol = 5e-3)`: an airfoil from a closed contour.
- Accessors: `selig` (back to one contour, in Selig order), `surface(ap, :top | :bottom)`, `leading_edge`, `trailing_edge` (one point if sharp, two if blunt), `te_midpoint`, `chord`, `is_sharp`, `airfoil_name`. `is_clockwise` is public but not exported.
- Coordinate files, ported from AirfoilGmsh with the same names and behaviour:
  - `read_airfoil`, `write_airfoil_csv` (also for an `AirfoilPoints`), `dat_to_csv`, `from_url_to_csv`, `naca4`;
  - public but not exported: `read_coordinates`, `parse_dat`, `airfoil_name_from_url`.
- `DesignFrame`, `to_design` and `to_physical`: the map between the physical frame and the unit-chord design frame (leading edge at (0, 0), trailing-edge midpoint at (1, 0)). `rotate` turns points counterclockwise by an angle in radians.

### Renamed
- `get_airfoil_coordinates(file)` → `AirfoilPoints(read_airfoil(file)...)`. The old name still works for one release; it warns when Julia runs with `--depwarn=yes`, as `Pkg.test` does.
