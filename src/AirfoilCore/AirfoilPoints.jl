# The airfoil point set: upper and lower surface, split at the leading edge

"""
    AirfoilPoints{T<:Real}

The points of an airfoil, split at the leading edge (LE) into the upper (`:top`) and the lower (`:bottom`) surface.
- `xu`, `yu`: the upper surface, from the LE to the trailing edge (TE);
- `xl`, `yl`: the lower surface, from the LE to the TE;
- `name`: the airfoil name (may be empty).

Invariants, checked on construction:
- both surfaces start at the same LE point: `xu[1] == xl[1]` and `yu[1] == yl[1]`;
- each surface has at least 3 points.

A sharp TE has the same last point on both surfaces. A blunt TE has two distinct last points, and the **base** is the
segment between them.

The LE point is the only upper/lower split: no geometric side classifier is needed.

Constructors:
- `AirfoilPoints(xu, yu, xl, yl; name = "")` from the two surfaces;
- `AirfoilPoints(x, y; i_le = nothing, name = "", closing_tol = 5e-3)` from a closed contour (see below).

The vectors are copied, and converted to a common floating-point type `T`.
"""
struct AirfoilPoints{T<:Real}
    xu::Vector{T}
    yu::Vector{T}
    xl::Vector{T}
    yl::Vector{T}
    name::String

    function AirfoilPoints{T}(xu::AbstractVector{<:Real}, yu::AbstractVector{<:Real},
                              xl::AbstractVector{<:Real}, yl::AbstractVector{<:Real},
                              name::AbstractString) where {T<:Real}
        length(xu) == length(yu) ||
            throw(DimensionMismatch("upper surface: xu has $(length(xu)) points, yu has $(length(yu))"))
        length(xl) == length(yl) ||
            throw(DimensionMismatch("lower surface: xl has $(length(xl)) points, yl has $(length(yl))"))
        (length(xu) >= 3 && length(xl) >= 3) ||
            throw(ArgumentError("each surface needs at least 3 points, got $(length(xu)) upper and $(length(xl)) lower"))
        (xu[1] == xl[1] && yu[1] == yl[1]) ||
            throw(ArgumentError("both surfaces must start at the same leading-edge point, got " *
                                "($(xu[1]), $(yu[1])) on the upper and ($(xl[1]), $(yl[1])) on the lower surface"))
        return new{T}(Vector{T}(xu), Vector{T}(yu), Vector{T}(xl), Vector{T}(yl), String(name))
    end
end

function AirfoilPoints(xu::AbstractVector{<:Real}, yu::AbstractVector{<:Real},
                       xl::AbstractVector{<:Real}, yl::AbstractVector{<:Real}; name::AbstractString = "")
    T = float(promote_type(eltype(xu), eltype(yu), eltype(xl), eltype(yl)))
    return AirfoilPoints{T}(xu, yu, xl, yl, name)
end

"""
    AirfoilPoints(x, y; i_le = nothing, name = "", closing_tol = 5e-3)

The airfoil through the closed contour `x`, `y`. The contour starts at the trailing edge (TE) and runs in Selig
order (over the upper surface to the LE, then back along the lower surface) or in the reverse order. The steps are:
1. **Closing point.** A last point within `closing_tol` chords of the first one closes the outline, and is dropped.
   So a TE gap thinner than that becomes a sharp TE.
2. **TE.** The TE is blunt when the two end points are the corners of a base: at the same distance along the chord
   from the dropped closing point, within 10 % of the distance between them; or, when no point was dropped, when
   the segment between them is within 60° of perpendicular to the chord. Otherwise the TE is sharp: the first point.
3. **Orientation.** A clockwise contour is reversed, keeping the TE first.
4. **LE.** The point farthest from the TE midpoint, unless its index `i_le` in `x`, `y` is given. This definition
   does not depend on the orientation of the chord, so it also holds for an airfoil pitched by the angle of attack.

These rules reproduce those of AirfoilGmsh for files with the TE at x = chord, and hold for rotated contours.
`selig` is the inverse: `AirfoilPoints(selig(ap)[1:2]...) == ap`, unless `ap` has a blunt TE thinner than
`closing_tol` chords (then pass `closing_tol = 0`).
"""
function AirfoilPoints(x::AbstractVector{<:Real}, y::AbstractVector{<:Real};
                       i_le::Union{Nothing,Integer} = nothing, name::AbstractString = "", closing_tol::Real = 5e-3)
    xu, yu, xl, yl = split_contour(x, y; i_le, closing_tol)
    return AirfoilPoints(xu, yu, xl, yl; name)
end

Base.:(==)(a::AirfoilPoints, b::AirfoilPoints) =
    a.xu == b.xu && a.yu == b.yu && a.xl == b.xl && a.yl == b.yl && a.name == b.name

Base.hash(a::AirfoilPoints, h::UInt) = hash((a.xu, a.yu, a.xl, a.yl, a.name), hash(:AirfoilPoints, h))

"""
    isapprox(a::AirfoilPoints, b::AirfoilPoints; kwargs...)

Whether the two airfoils have the same number of points per surface, and approximately the same coordinates
(`kwargs` as for arrays). The names are not compared.
"""
function Base.isapprox(a::AirfoilPoints, b::AirfoilPoints; kwargs...)
    length(a.xu) == length(b.xu) && length(a.xl) == length(b.xl) || return false
    return isapprox([a.xu; a.yu; a.xl; a.yl], [b.xu; b.yu; b.xl; b.yl]; kwargs...)
end

function Base.show(io::IO, ap::AirfoilPoints{T}) where {T}
    print(io, "AirfoilPoints{", T, "}(")
    isempty(ap.name) || print(io, repr(ap.name), ", ")
    print(io, length(ap.xu), " upper + ", length(ap.xl), " lower points, ", is_sharp(ap) ? "sharp" : "blunt", " TE)")
end

"""
    selig(ap) -> (x, y, i_le)

The contour of the airfoil in Selig order: from the upper TE over the upper surface to the LE, then along the lower
surface to the lower TE, with the LE listed once, at index `i_le`. For a sharp TE the first and the last point are
both the TE point (a closed contour).
"""
function selig(ap::AirfoilPoints)
    x = [reverse(ap.xu); ap.xl[2:end]]
    y = [reverse(ap.yu); ap.yl[2:end]]
    return x, y, length(ap.xu)
end

"""
    surface(ap, side) -> (x, y)

The points of one surface, from the LE to the TE: `side` is `:top` (upper) or `:bottom` (lower).
"""
function surface(ap::AirfoilPoints, side::Symbol)
    side === :top && return ap.xu, ap.yu
    side === :bottom && return ap.xl, ap.yl
    throw(ArgumentError("side must be :top or :bottom, got :$side"))
end

"The leading-edge point `(x, y)`, the first point of both surfaces."
leading_edge(ap::AirfoilPoints) = (ap.xu[1], ap.yu[1])

"The midpoint `(x, y)` of the trailing edge: the TE point if it is sharp, the middle of the base if it is blunt."
te_midpoint(ap::AirfoilPoints) = ((ap.xu[end] + ap.xl[end]) / 2, (ap.yu[end] + ap.yl[end]) / 2)

"""
    trailing_edge(ap) -> Vector{NTuple{2}}

The trailing-edge points: one point `(x, y)` if the TE is sharp, the two corners of the base (upper, then lower) if
it is blunt, see [`is_sharp`](@ref).
"""
function trailing_edge(ap::AirfoilPoints)
    upper, lower = (ap.xu[end], ap.yu[end]), (ap.xl[end], ap.yl[end])
    return is_sharp(ap) ? [upper] : [upper, lower]
end

"The chord: the distance from the LE to the TE midpoint."
function chord(ap::AirfoilPoints)
    (xle, yle), (xte, yte) = leading_edge(ap), te_midpoint(ap)
    return hypot(xte - xle, yte - yle)
end

"""
    is_sharp(ap; rtol = 1e-8)

Whether the trailing edge is sharp: the last points of the two surfaces are within `rtol` chords of each other.
"""
function is_sharp(ap::AirfoilPoints; rtol::Real = 1e-8)
    return hypot(ap.xu[end] - ap.xl[end], ap.yu[end] - ap.yl[end]) <= rtol * chord(ap)
end

"The airfoil name (may be empty)."
airfoil_name(ap::AirfoilPoints) = ap.name

"""
    airfoil_record(ap) -> Dict{String,Any}

The points of `ap` as plain values, to store in a results file (JLD2, for example) and replot later: `"xu"`, `"yu"`,
`"xl"`, `"yl"` (each a `Vector{Float64}`) and `"name"` (a `String`). `AirfoilPoints(r)` reads them back.

```julia
r = airfoil_record(airfoil_points(d))     # store r
ap = AirfoilPoints(r)                     # the same points
x, y = selig(ap)                          # the contour, to plot
```
"""
airfoil_record(ap::AirfoilPoints) =
    Dict{String,Any}("xu" => collect(Float64, ap.xu), "yu" => collect(Float64, ap.yu),
                     "xl" => collect(Float64, ap.xl), "yl" => collect(Float64, ap.yl), "name" => String(ap.name))

"""
    AirfoilPoints(r::AbstractDict)

The airfoil of the record `r` of [`airfoil_record`](@ref): the keys `"xu"`, `"yu"`, `"xl"`, `"yl"`, and optionally
`"name"`.
"""
function AirfoilPoints(r::AbstractDict)
    for key in ("xu", "yu", "xl", "yl")
        haskey(r, key) || throw(ArgumentError("the airfoil record has no key \"$key\""))
    end
    v(key) = collect(Float64, r[key])       # any vector of numbers, such as a Vector{Any} read from a file
    return AirfoilPoints(v("xu"), v("yu"), v("xl"), v("yl"); name = get(r, "name", ""))
end
