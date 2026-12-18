# The CST design: weights, trailing-edge offset, class exponents, and the points they give at fixed stations

"""
    CSTDesign{T} <: AirfoilDesign

A CST airfoil (Kulfan) in the design frame (unit chord, LE at (0, 0)). Fields:
- `wu`, `wl`: the weights of the upper and the lower surface;
- `dz`: half the thickness of the trailing edge (TE), `+dz` on the upper and `-dz` on the lower surface;
- `N1`, `N2`: the class function exponents;
- `ap`: the points, an `AirfoilPoints` whose x values are the stations of the design.

Each surface is `y(x) = C(x) Σᵢ wᵢ Bᵢ(x) ± dz x`, see [`cst_basis`](@ref).

**Trailing edge.** The TE points are `(1, ±dz)`: `dz = 0` gives a sharp TE, `dz > 0` a blunt one, `2dz` thick. `dz`
is chosen when the design is built and is not a design parameter: the design vector is
`design_parameters(d) == [wu; wl]`, and [`with_design_parameters`](@ref) evaluates new weights at the same stations
with the same `dz`. So the LE and the TE points never move, and the TE stays sharp or blunt.

Constructors:
- `CSTDesign(wu, wl, xu, xl; dz = 0, N1 = 0.5, N2 = 1, name = "")`: at the stations `xu`, `xl`, from 0 to 1;
- `CSTDesign(wu, wl, N = 200; dz, N1, N2, name)`: on a cosine grid of `N + 1` contour points (`N` even), so
  `N/2 + 1` points per surface;
- `CSTDesign(ap::AirfoilPoints, nu, nl = nu; dz = nothing, N1, N2)`: fitted to the airfoil `ap` by least squares
  ([`cst_fit`](@ref)), with `nu` upper and `nl` lower weights, at the stations of `ap`. The fit is done in the design
  frame of `ap` ([`DesignFrame`](@ref)). `dz = nothing` keeps the TE of `ap` (half its thickness there), `dz = 0`
  closes it, and a number sets it;
- `CSTDesign(d::CSTDesign, N)`: the same airfoil on a cosine grid of `N + 1` points, for example to refine a fit.

```julia
d = CSTDesign([0.17, 0.20, 0.22], [-0.17, -0.10, -0.12], 100)              # sharp TE
b = CSTDesign([0.17, 0.20, 0.22], [-0.17, -0.10, -0.12], 100; dz = 0.0025) # TE 0.5 % of the chord thick
f = CSTDesign(AirfoilPoints(read_airfoil("e387.csv")...), 8)              # 8 + 8 weights, the TE of the file
s = CSTDesign(AirfoilPoints(read_airfoil("e387.csv")...), 8; dz = 0)      # the same, with a sharp TE
fine = CSTDesign(f, 400)
```
"""
struct CSTDesign{T<:Real} <: AirfoilDesign
    wu::Vector{T}
    wl::Vector{T}
    dz::T
    N1::Float64
    N2::Float64
    ap::AirfoilPoints{T}
end

function CSTDesign(wu::AbstractVector{<:Real}, wl::AbstractVector{<:Real},
                   xu::AbstractVector{<:Real}, xl::AbstractVector{<:Real};
                   dz::Real = 0, N1::Real = 0.5, N2::Real = 1, name::AbstractString = "")
    dz >= 0 || throw(ArgumentError("dz is half the thickness of the trailing edge, so dz ≥ 0, got $dz"))
    yu = cst_basis(xu, length(wu), N1, N2) * wu .+ dz .* xu
    yl = cst_basis(xl, length(wl), N1, N2) * wl .- dz .* xl
    ap = AirfoilPoints(xu, yu, xl, yl; name)
    T = eltype(ap.xu)
    return CSTDesign{T}(Vector{T}(wu), Vector{T}(wl), T(dz), N1, N2, ap)
end

function CSTDesign(wu::AbstractVector{<:Real}, wl::AbstractVector{<:Real}, N::Integer = 200; kwargs...)
    (N >= 4 && iseven(N)) || throw(ArgumentError("N must be even and at least 4, got $N"))
    x = cosine_stations(N ÷ 2)
    return CSTDesign(wu, wl, x, x; kwargs...)
end

function CSTDesign(ap::AirfoilPoints, nu::Integer, nl::Integer = nu;
                   dz::Union{Real,Nothing} = nothing, N1::Real = 0.5, N2::Real = 1)
    a = to_design(DesignFrame(ap), ap)
    dz = something(dz, (a.yu[end] - a.yl[end]) / 2)
    xu, xl = [a.xu[1:end-1]; 1], [a.xl[1:end-1]; 1]        # the CST TE is at x = 1
    wu = cst_fit(xu, a.yu, nu; dz, N1, N2)
    wl = cst_fit(xl, a.yl, nl; dz = -dz, N1, N2)
    return CSTDesign(wu, wl, xu, xl; dz, N1, N2, name = a.name)
end

CSTDesign(d::CSTDesign, N::Integer) = CSTDesign(d.wu, d.wl, N; d.dz, d.N1, d.N2, name = d.ap.name)

Base.show(io::IO, d::CSTDesign) =
    print(io, "CSTDesign(", length(d.wu), " + ", length(d.wl), " weights, dz = ", d.dz, ", ", d.ap, ")")

# design interface

design_parameters(d::CSTDesign) = [d.wu; d.wl]
airfoil_points(d::CSTDesign) = d.ap

function with_design_parameters(d::CSTDesign, w::AbstractVector{<:Real})
    nu, nl = length(d.wu), length(d.wl)
    length(w) == nu + nl || throw(DimensionMismatch("the design has $nu + $nl weights, got $(length(w))"))
    return CSTDesign(w[1:nu], w[nu+1:end], d.ap.xu, d.ap.xl; d.dz, d.N1, d.N2, name = d.ap.name)
end

function parameter_side(d::CSTDesign, i::Integer)
    checkbounds(1:length(d.wu)+length(d.wl), i)
    return i <= length(d.wu) ? :top : :bottom
end

"""
    surface_velocity(d::CSTDesign, i, side)

Exact: weight `i` moves its surface by `C(x)·Bᵢ(x)` (column `i` of [`cst_basis`](@ref)), and nothing else. `dz` is
fixed, so the base does not move.
"""
function surface_velocity(d::CSTDesign{T}, i::Integer, side::Symbol) where {T}
    check_side(side)
    s = parameter_side(d, i)
    side === s || return Returns(zero(T))
    n, j = s === :top ? (length(d.wu), i - 1) : (length(d.wl), i - 1 - length(d.wu))
    k, a, b = binomial(n - 1, j), d.N1 + j, d.N2 + n - 1 - j
    return x -> (x = clamp(x, 0, 1); k * x^a * (1 - x)^b)
end

"""
    default_bounds(d::CSTDesign; Δnose = 0.03, upper = 0.5, lower = -0.5, cross = 0.15) -> (lb, ub)

Bounds on the weights, after VMSAdjoint's `bounds_w`, with the lower surface mirroring the upper one:
- at the nose, the first three weights of each surface stay within `±Δnose` of their values in `d`, so the leading
  edge changes little (the first weight sets its radius, `w₁²/2`);
- the other weights lie in `[-cross, upper]` on the upper surface and in `[lower, cross]` on the lower one: they may
  cross zero, by `cross`.

The nose box contains `d`; check the other weights with `all(lb .<= design_parameters(d) .<= ub)`.
"""
function default_bounds(d::CSTDesign; Δnose::Real = 0.03, upper::Real = 0.5, lower::Real = -0.5, cross::Real = 0.15)
    w, (nu, nl) = design_parameters(d), (length(d.wu), length(d.wl))
    lb, ub = [fill(-cross, nu); fill(lower, nl)], [fill(upper, nu); fill(cross, nl)]
    nose = [1:min(3, nu); nu .+ (1:min(3, nl))]       # the first three weights of each surface
    lb[nose], ub[nose] = w[nose] .- Δnose, w[nose] .+ Δnose
    all(lb .< ub) || throw(ArgumentError("empty bounds: check Δnose > 0, upper > 0 > lower and cross > 0"))
    return float.(lb), float.(ub)
end

# record: the weights (the design parameters), the stations and the fixed settings

design_record(d::CSTDesign) =
    make_record("CSTDesign", design_parameters(d),
                Dict{String,Any}("xu" => float_vector(d.ap.xu), "xl" => float_vector(d.ap.xl),
                                 "nu" => length(d.wu), "nl" => length(d.wl), "dz" => Float64(d.dz),
                                 "N1" => Float64(d.N1), "N2" => Float64(d.N2), "name" => String(d.ap.name)))

function design_from_record(::Val{:CSTDesign}, r::AbstractDict)
    w, s = record_floats(r, "w"), record_entry(r, "settings", AbstractDict)
    nu, nl = record_entry(s, "nu", Integer), record_entry(s, "nl", Integer)
    (nu >= 1 && nl >= 1 && nu + nl == length(w)) ||
        throw(ArgumentError("the CST record has $nu + $nl weights, and $(length(w)) design parameters"))
    return CSTDesign(w[1:nu], w[nu+1:end], record_floats(s, "xu"), record_floats(s, "xl");
                     dz = record_entry(s, "dz", Real), N1 = record_entry(s, "N1", Real),
                     N2 = record_entry(s, "N2", Real), name = record_entry(s, "name", AbstractString))
end
