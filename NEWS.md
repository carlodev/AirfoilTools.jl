# AirfoilTools.jl release notes

## Unreleased

An integration refactor is in progress. Every breaking rename is listed here as **old name → new name**, so that downstream packages can follow it.

### Changed
- Julia 1.12 or later is required (`julia = "1.12"`); CI runs Julia 1.12.6 on Ubuntu and Windows.
- Removed the unused dependencies Revise, Plots, XLSX, FileIO and Dierckx. None of their names was re-exported.
- Removed CSV and DataFrames. Coordinate files are read with the standard library only, and `Downloads` (a standard library) is a new dependency.
- Removed Optimization and OptimizationBBO: the CST fit is a linear least-squares problem (see below).
- Documentation with Documenter (`docs/`): a home page, guides on airfoil points and CST airfoils, and the API reference, with the package logo. The README shows the logo too.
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

### Breaking: CST
- `CSTDesign` replaces `AirfoilCSTDesign`, `CSTGeometry` and `CSTweights`. Its fields are the weights `wu` and `wl`, half the trailing-edge thickness `dz`, the class exponents `N1` and `N2`, and the points `ap`:
  - `AirfoilCSTDesign(CSTGeometry(cstw = CSTweights(wu, wl), dz, N1, N2), N)` → `CSTDesign(wu, wl, N; dz, N1, N2)`;
  - `airfoil_from_cst(cst, xu, xl)` and `airfoil_from_cst(ap, cst)` → `CSTDesign(wu, wl, xu, xl; dz, N1, N2).ap`, at the given stations.
- **The fit.** `CSTGeometry(ap, cst0; maxiters, maxtime)`, a bounded global search (BBO), → `CSTDesign(ap, nu, nl = nu; N1, N2)`, an exact linear least-squares fit:
  - on DU89 with 15 weights per surface, the largest error drops from 0.04–0.09 chord to 1e-4 chord, in milliseconds instead of seconds;
  - `dz` is half the thickness of the trailing edge (before: the whole thickness, which doubled it). The keyword `dz` closes the trailing edge (`dz = 0`) or sets its thickness;
  - the upper and lower surfaces may have different numbers of weights (before: the sides were told apart by the sign of the initial weights, and `CSTweights(w)` required an even count);
  - the fit is done in the design frame of the airfoil, so its chord, position and pitch do not matter.
- **Stations.** `create_AirfoilDesign` and `perturb_DesignParameter` evaluate the new weights at the stations of the design. Before, `perturb_DesignParameter` rebuilt the airfoil on a cosine grid, so it disagreed with `create_AirfoilDesign` on any other stations.
- **Cosine grid.** `CSTDesign(wu, wl, N)` puts `N/2 + 1` points on each surface, from the leading edge (before: the upper surface had `N/2` points and no leading edge). `N` must be even and at least 4. Both surfaces have the same stations, with x = 0, 0.5 and 1 exact.
- Removed:
  - `NACA00(x; t)` → `naca4`;
  - `CST_NACA0012(N)` → `CSTDesign(AirfoilPoints(naca4("0012")...), N)` (on the sharp NACA 0012 of `naca4`, its 6-weight table is 1e-3 chord off, and the 6-weight fit 1.7e-4);
  - `Base.ones(::Vector)` and `Base.zeros(::Vector)`, which changed `ones` and `zeros` for every vector (type piracy);
  - the internal `ClassFunction`, `ShapeFunction`, `compute_airfoil_y` and `compute_error` → `cst_basis`.

### Changed behaviour
- **Reading a file.** The upper and lower surfaces are now split by the trailing-edge and leading-edge detection ported from AirfoilGmsh, instead of at the point with the smallest `|x|`:
  - the leading edge is the contour point farthest from the trailing-edge midpoint (XFOIL's definition), so the split also works on a contour that is rotated, scaled or translated;
  - the keyword `i_le` sets the leading edge by hand.
- **Closing point.** A last point closer than 0.5 % of the chord to the first point is taken as the closing point of the contour and dropped. A blunt trailing edge thinner than that is therefore read as sharp, as in AirfoilGmsh: `n0012.csv` (gap 0.25 % of the chord) is now sharp. Pass `closing_tol = 0` to keep such a trailing edge blunt.
- An RBF design keeps the leading-edge point of the original airfoil exactly.

### Added
- `AirfoilPoints(x, y; i_le = nothing, name = "", closing_tol = 5e-3)`: an airfoil from a closed contour.
- Accessors: `selig` (back to one contour, in Selig order), `surface(ap, :top | :bottom)`, `leading_edge`, `trailing_edge` (one point if sharp, two if blunt), `te_midpoint`, `chord`, `is_sharp`, `airfoil_name`. `is_clockwise` is public but not exported.
- Coordinate files, ported from AirfoilGmsh with the same names and behaviour:
  - `read_airfoil`, `write_airfoil_csv` (also for an `AirfoilPoints`), `dat_to_csv`, `from_url_to_csv`, `naca4`;
  - public but not exported: `read_coordinates`, `parse_dat`, `airfoil_name_from_url`.
- `DesignFrame`, `to_design` and `to_physical`: the map between the physical frame and the unit-chord design frame (leading edge at (0, 0), trailing-edge midpoint at (1, 0)). `rotate` turns points counterclockwise by an angle in radians.
- `CSTDesign`: from weights at given stations or on a cosine grid, fitted to an airfoil, or resampled (`CSTDesign(d, N)`). Its points are generic in the element type of the weights, so ForwardDiff differentiates through them.
- `cst_fit(x, y, n; dz, N1, N2)`: the least-squares weights of one surface, ported from AirfoilGmsh. `cst_basis(x, n, N1, N2)` (public, not exported): the CST basis matrix, so that `y = cst_basis(x, n) * w .+ dz .* x`.
- **Trailing edge of a CST design.** The trailing edge is the pair of points `(1, ±dz)`: sharp with `dz = 0`, blunt with `dz > 0`. From weights the default is sharp; a fit keeps the trailing edge of the airfoil unless `dz` is given. `dz` is chosen when the design is built and is not a design parameter, so the weights move neither the leading edge nor the trailing edge, and a sharp trailing edge stays sharp.
- The design interface v2, for CST designs so far: `design_parameters(d)`, `with_design_parameters(d, w)` (a pure function of `w`, at the stations of `d`) and `airfoil_points(d)`.
- `get_DesignParameters`, `create_AirfoilDesign` and `perturb_DesignParameter(d, i, δ)` work for every design that implements the v2 interface. Their fallbacks used to raise an error, and `perturb_DesignParameter` took the wrong number of arguments. RBF designs keep their own methods for now.

### Renamed
- `get_airfoil_coordinates(file)` → `AirfoilPoints(read_airfoil(file)...)`. The old name still works for one release; it warns when Julia runs with `--depwarn=yes`, as `Pkg.test` does.
- `AirfoilCSTDesign` → `CSTDesign`. The old name is a deprecated alias for one release, and `AirfoilCSTDesign(CSTGeometry(...), N)` still builds the design, with a deprecation warning. `CSTGeometry` and `CSTweights` are kept for that call only.
- `vcat(CSTweights(n, f))` → `[fill(f, n); fill(-f, n)]` (deprecated).
- `get_DesignParameters(d)` → `design_parameters(d)`, `create_AirfoilDesign(d, w)` → `with_design_parameters(d, w)`, `d.ap` → `airfoil_points(d)`. The old names still work.
