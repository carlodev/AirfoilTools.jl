# Geometry: the design frame (unit chord, LE at the origin) and rotations

"""
    rotate(p, α)
    rotate(x, y, α) -> (xr, yr)
    rotate(ap::AirfoilPoints, α)

Rotate counterclockwise by the angle `α` (radians) about the origin: a point `p` (a tuple `(x, y)` or a 2-vector),
the coordinate vectors `x`, `y`, or an airfoil. An airfoil pitched nose up by the angle of attack `aoa` (degrees) is
`rotate(ap, -deg2rad(aoa))`.
"""
function rotate(p::Tuple{Real,Real}, α::Real)
    s, c = sincos(α)
    return (c * p[1] - s * p[2], s * p[1] + c * p[2])
end

function rotate(p::AbstractVector{<:Real}, α::Real)
    length(p) == 2 || throw(DimensionMismatch("a point has 2 coordinates, got $(length(p))"))
    return collect(rotate((p[1], p[2]), α))
end

function rotate(x::AbstractVector{<:Real}, y::AbstractVector{<:Real}, α::Real)
    length(x) == length(y) || throw(DimensionMismatch("x has $(length(x)) points, y has $(length(y))"))
    s, c = sincos(α)
    return c .* x .- s .* y, s .* x .+ c .* y
end

function rotate(ap::AirfoilPoints, α::Real)
    xu, yu = rotate(ap.xu, ap.yu, α)
    xl, yl = rotate(ap.xl, ap.yl, α)
    return AirfoilPoints(xu, yu, xl, yl; name = ap.name)
end

"""
    DesignFrame(ap::AirfoilPoints)
    DesignFrame(le, chord, angle)

The similarity transform (scale, rotation, translation) between the physical coordinates and the **design frame**,
where the airfoil has a unit chord, the LE at (0, 0) and the TE midpoint at (1, 0). All the parametrizations live in
the design frame.
- `le`: the LE in physical coordinates, a tuple `(x, y)`;
- `chord`: the chord length;
- `angle`: the angle (radians, counterclockwise) of the chord line, from the LE to the TE midpoint, to the physical
  x axis. An airfoil pitched nose up by the angle of attack has a negative `angle`.

See [`to_design`](@ref) and [`to_physical`](@ref).
"""
struct DesignFrame{T<:Real}
    le::NTuple{2,T}
    chord::T
    angle::T
    function DesignFrame{T}(le::Tuple{Real,Real}, chord::Real, angle::Real) where {T<:Real}
        chord > 0 || throw(ArgumentError("the chord must be positive, got $chord"))
        return new{T}((T(le[1]), T(le[2])), T(chord), T(angle))
    end
end

function DesignFrame(le::Tuple{Real,Real}, chord::Real, angle::Real)
    T = float(promote_type(typeof(le[1]), typeof(le[2]), typeof(chord), typeof(angle)))
    return DesignFrame{T}(le, chord, angle)
end

function DesignFrame(ap::AirfoilPoints)
    (xle, yle), (xte, yte) = leading_edge(ap), te_midpoint(ap)
    return DesignFrame((xle, yle), hypot(xte - xle, yte - yle), atan(yte - yle, xte - xle))
end

"""
    to_design(f::DesignFrame, p; vector = false)
    to_design(f::DesignFrame, x, y; vector = false) -> (xd, yd)

Map a physical point `p` (a tuple `(x, y)` or a 2-vector), or the coordinate vectors `x`, `y`, to the design frame
`f`. With `vector = true` they are displacement vectors: rotated and scaled, not translated.
"""
function to_design(f::DesignFrame, p::Tuple{Real,Real}; vector::Bool = false)
    dx, dy = vector ? (p[1], p[2]) : (p[1] - f.le[1], p[2] - f.le[2])
    s, c = sincos(f.angle)
    return ((c * dx + s * dy) / f.chord, (c * dy - s * dx) / f.chord)
end

"""
    to_physical(f::DesignFrame, q; vector = false)
    to_physical(f::DesignFrame, xd, yd; vector = false) -> (x, y)

The inverse of [`to_design`](@ref): map a point `q` of the design frame `f` (a tuple or a 2-vector), or the
coordinate vectors `xd`, `yd`, to physical coordinates. With `vector = true` they are displacement vectors.
"""
function to_physical(f::DesignFrame, q::Tuple{Real,Real}; vector::Bool = false)
    s, c = sincos(f.angle)
    dx, dy = f.chord * (c * q[1] - s * q[2]), f.chord * (s * q[1] + c * q[2])
    return vector ? (dx, dy) : (f.le[1] + dx, f.le[2] + dy)
end

for fun in (:to_design, :to_physical)
    @eval begin
        function $fun(f::DesignFrame, p::AbstractVector{<:Real}; vector::Bool = false)
            length(p) == 2 || throw(DimensionMismatch("a point has 2 coordinates, got $(length(p))"))
            return collect($fun(f, (p[1], p[2]); vector))
        end
        function $fun(f::DesignFrame, x::AbstractVector{<:Real}, y::AbstractVector{<:Real}; vector::Bool = false)
            length(x) == length(y) || throw(DimensionMismatch("x has $(length(x)) points, y has $(length(y))"))
            pts = [$fun(f, (xi, yi); vector) for (xi, yi) in zip(x, y)]
            return first.(pts), last.(pts)
        end
    end
end

"""
    to_design(f::DesignFrame, ap::AirfoilPoints)
    to_physical(f::DesignFrame, ap::AirfoilPoints)

The airfoil `ap` mapped to the design frame, or back to physical coordinates. `to_design(DesignFrame(ap), ap)` has
the LE at (0, 0) and the TE midpoint at (1, 0).
"""
function to_design(f::DesignFrame, ap::AirfoilPoints)
    xu, yu = to_design(f, ap.xu, ap.yu)
    xl, yl = to_design(f, ap.xl, ap.yl)
    return AirfoilPoints(xu, yu, xl, yl; name = ap.name)
end

function to_physical(f::DesignFrame, ap::AirfoilPoints)
    xu, yu = to_physical(f, ap.xu, ap.yu)
    xl, yl = to_physical(f, ap.xl, ap.yl)
    return AirfoilPoints(xu, yu, xl, yl; name = ap.name)
end

"""
    chordwise_interpolant(x, y; tol = 1e-12) -> f

The piecewise-linear function `f(xq)` through the points `(x[k], y[k])` of one surface. The stations `x` are sorted,
and a station within `tol` of the previous one is dropped. Beyond the first and the last station `f` is flat, so
points marginally outside the sampled chord (mesh nodes at a rounded LE) take the value of the nearest station.
"""
function chordwise_interpolant(x::AbstractVector{<:Real}, y::AbstractVector{<:Real}; tol::Real = 1e-12)
    length(x) == length(y) || throw(DimensionMismatch("x has $(length(x)) stations, y has $(length(y)) values"))
    p = sortperm(x)
    keep = p[1:1]
    for k in p[2:end]
        x[k] > x[keep[end]] + tol && push!(keep, k)
    end
    length(keep) >= 2 || throw(ArgumentError("a surface needs 2 distinct chordwise stations, got $(length(keep))"))
    xs, ys = x[keep], y[keep]
    return function (xq::Real)
        k = clamp(searchsortedlast(xs, xq), 1, length(xs) - 1)
        t = clamp((xq - xs[k]) / (xs[k+1] - xs[k]), 0, 1)
        return (1 - t) * ys[k] + t * ys[k+1]
    end
end
