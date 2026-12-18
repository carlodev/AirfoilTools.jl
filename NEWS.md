# AirfoilTools.jl release notes

## Unreleased

An integration refactor is in progress. Every breaking rename is listed here as **old name → new name**, so that downstream packages can follow it.

### Changed
- Julia 1.12 or later is required (`julia = "1.12"`); CI runs Julia 1.12.6 on Ubuntu and Windows.
- Removed the unused dependencies Revise, Plots, XLSX, FileIO and Dierckx. None of their names was re-exported.
- Removed CSV and DataFrames. Coordinate files are read with the standard library only, and `Downloads` (a standard library) is a new dependency.
- Removed Optimization and OptimizationBBO: the CST fit is a linear least-squares problem (see below).
- Removed IterativeSolvers (the RBF solve is direct, see below) and Parameters (unused). The dependencies are LinearAlgebra and Downloads, both standard libraries.
- Documentation with Documenter (`docs/`): a home page, guides on airfoil points, CST airfoils, RBF morphing, Hicks–Henne bumps and the design interface, and the API reference, with the package logo. The README shows the logo too.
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

### Breaking: RBF
- **History-free designs.** `RBFDesign(d, w)` and `create_AirfoilDesign(d, w)` applied `w - w(d)` to the *current* design, so the shape depended on the path taken. `with_design_parameters(d, w)` always morphs the baseline that `d` was built from: it depends on `w` only.
- **One morph.** On each surface every control point is a node, the unmoved ones with zero displacement, as `create_AirfoilDesign` did. `perturb_DesignParameter(d, i, δ)` used control point `i` alone, so the two disagreed (by 4.5e-4 for a 0.01 move); now they agree.
- **Nodes.**
  - The control node is the surface station nearest to the control `x`. Before, it sat at the control `x` with the `y` of that station, off the surface, so the station did not move by exactly `δ`. Now it does, and the design parameters are the `y` of their stations for any `w`.
  - The fixed nodes are the other surface and, for a blunt trailing edge, the own trailing-edge point. The extra nodes (0, 0) and (1, 0), which duplicated the leading and the trailing edge, are gone.
  - So the leading edge and both trailing-edge points never move.
  - For a 0.01 move on a 41-point CST airfoil (`RBF_CP4`, `R = 0.5`, 3 + 3 control points), the shapes change by up to 3.4e-4 chord from `create_AirfoilDesign`, and 7.9e-4 from `perturb_DesignParameter`.
- **Placement.** A control point whose nearest station is the leading or the trailing edge, or two control points of a surface on one station, throw an `ArgumentError`. Before they were accepted: `x = 0.99` on DU89 moved the trailing edge.
- **Design frame.** The control `x` and the parameters `y` are in the design frame (unit chord, leading edge at (0, 0)), and the control stations move vertically in it. This is the physical frame of an airfoil already normalized, as most coordinate files are.
- **Direct solve.** The RBF systems are solved by LU instead of `gmres`, which stopped at residual 2.4e-7 on the duplicate nodes (the morph was off by 2.4e-6). `MorphRBF` throws an `ArgumentError` on duplicate nodes. On DU89 with 10 + 10 control points, `with_design_parameters` takes 7 µs (`create_AirfoilDesign` took 40 ms): `RBFDesign(rbfg, ap)` builds the morph once (5 ms), then a design is a matrix-vector product.
- **Kernels.** The names stay those of de Boer, van der Schoot and Bijl (2007), now cited in the docstrings.
  - `RBF_CTPS1(0)` is 1, its limit (before: `NaN`, on the diagonal of the RBF matrix).
  - The kernels keep the float type of their argument, and `fRBF` outside the support returns a float zero (before: the integer `0`).
  - `RBFFunctionLocalSupport{F}` and `RBFFunctionGlobalSupport{F}` are typed on the kernel; the support radius must be positive.
- **`ControlPoints`** is an `AbstractVector`, of any real element type. Indexing, `length` and `vcat` work as before; iterating yields the values (before: `("upper", w)` tuples); `setindex!` is removed, since a design changes only through `with_design_parameters`.
- Removed: `perturb_DesignParameter(d, ix::Vector, δx::Vector)`, the positional constructor `RBFDesign(rbfg, cy, ap)`, and the internal `getsurface`, `find_cpoints_idx`, `find_ap_y_idx`, `get_fixnodes`, `add_le_te_nodes`, `get_surface_model`, `compute_morph_shift`, `allocate_RBF_matrix`, `allocate_RBF_rhs`, `solveRBF`, `get_rbf_function`.

### Changed behaviour
- **Reading a file.** The upper and lower surfaces are now split by the trailing-edge and leading-edge detection ported from AirfoilGmsh, instead of at the point with the smallest `|x|`:
  - the leading edge is the contour point farthest from the trailing-edge midpoint (XFOIL's definition), so the split also works on a contour that is rotated, scaled or translated;
  - the keyword `i_le` sets the leading edge by hand.
- **Closing point.** A last point closer than 0.5 % of the chord to the first point is taken as the closing point of the contour and dropped. A blunt trailing edge thinner than that is therefore read as sharp, as in AirfoilGmsh: `n0012.csv` (gap 0.25 % of the chord) is now sharp. Pass `closing_tol = 0` to keep such a trailing edge blunt.
- Every design keeps the leading edge and the trailing edge of its airfoil exactly.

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
- **The design interface v2**, for CST and RBF designs (guide: "Design interface"):
  - `design_parameters(d)`, `with_design_parameters(d, w)` (a pure function of `w`, at the stations of `d`) and `airfoil_points(d)`;
  - `design_frame(d)`: the unit-chord frame of the parametrization (default: from the points);
  - `default_bounds(d; kwargs...) -> (lb, ub)`: after VMSAdjoint's `bounds_w`. RBF: its rule and defaults. CST: the three nose weights of each surface stay within `±Δnose` (0.03) of the weights of `d`, so the leading edge changes little; the others keep `bounds_w`'s absolute box (`[-cross, upper]` upper, `[lower, cross]` lower). The lower surface mirrors the upper one (`bounds_w` gave its first weight the upper bound `+nose`, against its own docstring), and the nose box replaces the absolute minimum `nose` (0.08), which excluded the fitted NACA 2412;
  - `parameter_side(d, i)`: `:top` or `:bottom`;
  - `surface_velocity(d, i, side)`, with `side` one of `:top`, `:bottom`, `:base`: ``∂y/∂w_i`` in the design frame, as a function of the chordwise station (of `η ∈ [0, 1]` along the base). Exact for CST (column `i` of `cst_basis`) and RBF (the morph of a unit move); a central finite difference for any other design.
  - `test/test_conformance.jl` checks the contract for every design, on a sharp and a blunt trailing edge.
- `chordwise_interpolant(x, y)`: a piecewise-linear interpolant of one surface, flat outside its stations.
- **Hicks–Henne designs** (new module `AirfoilHH`, after Hicks and Henne, 1978): `HicksHenneDesign(ap0, n, nl = n; t = 3)` or `HicksHenneDesign(ap0, h_top, h_bottom; t)` adds bumps `sin(π x^m)^t`, `m = ln 0.5 / ln h`, to the baseline `ap0`, vertically in its design frame. The parameters are the amplitudes, upper surface first; the leading and the trailing edge (both points of a blunt one) never move; `surface_velocity` is exactly the bump; `default_bounds(d; amplitude = 0.01)`. `hicks_henne_bump(x, h, t)` and `hicks_henne_peaks(n)` (a cosine distribution of peaks) are public.
- **Thickness and camber**, in the design frame (fractions of the chord): `thickness(ap, x)`, `camber(ap, x)`, `max_thickness(ap) -> (t, x)`, and `thickness_penalty(ap; min_thickness = 0.005, weight = 1000, n = 201, margin = 0.01)`, ported from VMSAdjoint's `thickness_penalty_default` (`tmin`, `α`). Unlike that one, it works in the design frame, so it does not depend on the angle of attack; it prints nothing, and it is generic in the element type, so ForwardDiff differentiates it through any design.
- RBF kernels are callable, `f(r)`. `fRBF` and `support_radius(f)` are public (not exported).
- **Design records**, to store a design in a results file (guide: "Design interface", "Saving a design"):
  - `design_record(d) -> Dict{String,Any}`: the design as plain values (numbers, strings, vectors, nested `Dict`s, no Julia struct), with the keys `"type"`, `"format_version"` (1), `"w"` (`design_parameters(d)`) and `"settings"` (what the type needs to rebuild the design from `"w"`). For `CSTDesign`, `HicksHenneDesign` and `RBFDesign`;
  - `design_from_record(r)`: the same design again, exactly (points, design parameters, surface velocities). It reads every earlier format version, and names what is wrong with a bad record. An RBF kernel is recorded by name; a kernel outside AirfoilTools is recorded with its module, but cannot be rebuilt;
  - `airfoil_record(ap)` and `AirfoilPoints(r::AbstractDict)`: the same for an airfoil (`xu`, `yu`, `xl`, `yl`, `name`);
  - a design type outside AirfoilTools becomes recordable with a method of `design_record` and one of `design_from_record(::Val{:MyDesign}, r)`.

### Renamed
- `get_airfoil_coordinates(file)` → `AirfoilPoints(read_airfoil(file)...)`. The old name still works for one release; it warns when Julia runs with `--depwarn=yes`, as `Pkg.test` does.
- `AirfoilCSTDesign` → `CSTDesign`. The old name is a deprecated alias for one release, and `AirfoilCSTDesign(CSTGeometry(...), N)` still builds the design, with a deprecation warning. `CSTGeometry` and `CSTweights` are kept for that call only.
- `vcat(CSTweights(n, f))` → `[fill(f, n); fill(-f, n)]` (deprecated).
- Deprecated for one release (they warn with `--depwarn=yes`):
  - `get_DesignParameters(d)` → `design_parameters(d)`;
  - `create_AirfoilDesign(d, w)` and `RBFDesign(d, w)` → `with_design_parameters(d, w)`;
  - `perturb_DesignParameter(d, i, δ)` → `w = design_parameters(d); w[i] += δ; with_design_parameters(d, w)`.
- `d.ap` → `airfoil_points(d)`. The field stays.
