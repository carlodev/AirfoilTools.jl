# Features of a closed airfoil contour: orientation, trailing edge (sharp or blunt), leading edge

"""
    is_clockwise(x, y)
    is_clockwise(P)

Whether the closed outline through the points runs clockwise (negative signed area): from the trailing edge along the
lower surface first. `P` holds the points as rows (x, y, ...).
"""
function is_clockwise(x::AbstractVector{<:Real}, y::AbstractVector{<:Real})
    n = length(x)
    return sum(x[i] * y[mod1(i + 1, n)] - x[mod1(i + 1, n)] * y[i] for i in 1:n) < 0
end
is_clockwise(P::AbstractMatrix{<:Real}) = is_clockwise(view(P, :, 1), view(P, :, 2))

# A blunt base, after a closing point was dropped: the two end points are at the same distance along the chord from
# the closing point, within this fraction of the distance between them.
const BLUNT_RTOL = 0.1
# A blunt base, when no closing point was dropped: the base is within 60° of perpendicular to the chord.
const BLUNT_OPEN_COS = 0.5
# A corner of the contour (the TE): its two neighbours seen from it at less than 120°.
const TE_CORNER_COS = -0.5

"""
    split_contour(x, y; i_le = nothing, closing_tol = 5e-3) -> (xu, yu, xl, yl)

Split the closed contour `x`, `y` (from the trailing edge, in Selig order or reversed) at the leading edge, see
[`AirfoilPoints(x, y)`](@ref AirfoilPoints). The steps follow those of AirfoilGmsh, with rotation-invariant tests
in place of its test x = chord.
"""
function split_contour(x::AbstractVector{<:Real}, y::AbstractVector{<:Real};
                       i_le::Union{Nothing,Integer} = nothing, closing_tol::Real = 5e-3)
    length(x) == length(y) || throw(DimensionMismatch("x has $(length(x)) points, y has $(length(y))"))
    length(x) >= 5 || throw(ArgumentError("an airfoil contour needs at least 5 points, got $(length(x))"))
    T = float(promote_type(eltype(x), eltype(y)))
    px, py = Vector{T}(x), Vector{T}(y)
    idx = collect(eachindex(x))   # the indices in x, y, for i_le
    dist(i, j) = hypot(px[i] - px[j], py[i] - py[j])
    # whether point i is a corner between its neighbours j and k (or coincides with one of them)
    function corner(i, j, k)
        ux, uy, vx, vy = px[j] - px[i], py[j] - py[i], px[k] - px[i], py[k] - py[i]
        nu, nv = hypot(ux, uy), hypot(vx, vy)
        return iszero(nu) || iszero(nv) || ux * vx + uy * vy >= TE_CORNER_COS * nu * nv
    end

    # 1. orientation: counterclockwise from the (upper) TE. A clockwise contour that ends at the TE (the TE itself,
    #    a corner of a blunt base, or a point closing the outline) is reversed; otherwise all but its first point.
    n = length(px)
    if is_clockwise(px, py)
        p = corner(n, n - 1, 1) ? collect(n:-1:1) : [1; n:-1:2]
        px, py, idx = px[p], py[p], idx[p]
    end

    # 2. closing point: a last point within closing_tol chords of the first one
    scale = maximum(dist(1, i) for i in 2:n)
    closed = dist(1, n) < closing_tol * scale
    rx, ry = px[n], py[n]   # the closing point, the reference for the TE test
    if closed
        pop!(px); pop!(py); pop!(idx)
        n -= 1
    end

    # the first point must be a corner (the TE), not a point along the surface
    corner(1, 2, n) ||
        throw(ArgumentError("the contour must start (or, reversed, end) at the trailing edge: order the points from " *
                            "the trailing edge over the upper surface to the leading edge and back along the lower surface"))

    # 3. trailing edge. After a closing point: blunt when both end points are at the same chordwise distance from it.
    #    Otherwise: blunt when the segment between the end points is across the chord (within 60° of perpendicular).
    mx, my = (px[1] + px[n]) / 2, (py[1] + py[n]) / 2
    k = argmax(i -> hypot(px[i] - mx, py[i] - my), 1:n)       # an estimate of the LE, for the chord direction
    ex, ey = mx - px[k], my - py[k]
    ex, ey = ex / hypot(ex, ey), ey / hypot(ex, ey)
    along(i, ax, ay) = abs(ex * (px[i] - ax) + ey * (py[i] - ay))   # chordwise distance of point i from (ax, ay)
    base = dist(1, n)
    blunt = base > 0 && (closed ? abs(along(1, rx, ry) - along(n, rx, ry)) <= BLUNT_RTOL * base :
                                  along(n, px[1], py[1]) <= BLUNT_OPEN_COS * base)

    # 4. leading edge: the point farthest from the TE midpoint
    tx, ty = blunt ? ((px[1] + px[n]) / 2, (py[1] + py[n]) / 2) : (px[1], py[1])
    if i_le === nothing
        ile = argmax(i -> hypot(px[i] - tx, py[i] - ty), 1:n)
    else
        ile = findfirst(==(i_le), idx)
        ile === nothing && throw(ArgumentError("i_le = $i_le is not a point of the contour (a closing point is dropped)"))
    end
    nlower = n - ile + 1 + !blunt
    (ile >= 3 && nlower >= 3) ||
        throw(ArgumentError("the leading edge (point $(idx[ile])) leaves $ile upper and $nlower lower points: " *
                            "each surface needs at least 3"))

    xu, yu = px[ile:-1:1], py[ile:-1:1]
    xl, yl = px[ile:n], py[ile:n]
    if !blunt   # the lower surface ends at the TE point too
        push!(xl, px[1]); push!(yl, py[1])
    end
    return xu, yu, xl, yl
end
