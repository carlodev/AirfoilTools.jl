# AirfoilPoints to and from the point list of MorphRBF

"""
    AirfoilPoints2vv(ap) -> Vector{Vector}

The points of `ap` as `[x, y]` vectors, the format of [`MorphRBF`](@ref): the upper surface, then the lower one (the
LE is in both).
"""
AirfoilPoints2vv(ap::AirfoilPoints) = [[x, y] for (x, y) in zip([ap.xu; ap.xl], [ap.yu; ap.yl])]

"""
    vv2AirfoilPoints(v, ap0) -> AirfoilPoints

The inverse of [`AirfoilPoints2vv`](@ref): the points `v` split as the surfaces of `ap0`.
"""
function vv2AirfoilPoints(v::AbstractVector{<:AbstractVector{<:Real}}, ap0::AirfoilPoints)
    n = length(ap0.xu)
    length(v) == n + length(ap0.xl) ||
        throw(DimensionMismatch("$(length(v)) points, the airfoil has $n + $(length(ap0.xl))"))
    x, y = first.(v), last.(v)
    return AirfoilPoints(x[1:n], y[1:n], x[n+1:end], y[n+1:end]; name = ap0.name)
end
