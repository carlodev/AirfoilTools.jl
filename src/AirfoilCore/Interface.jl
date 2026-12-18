# The design interface (v2), its generic fallbacks, and the deprecated v1 names

abstract type AirfoilDesign end
abstract type DesignParameters end

"""
    design_parameters(d::AirfoilDesign) -> Vector

The design vector `w` of the design `d`: the values an optimizer changes. It is a new vector, free to modify.
"""
function design_parameters end

"""
    with_design_parameters(d::AirfoilDesign, w) -> AirfoilDesign

The design `d` with the design vector `w`. It is a pure function of `w`: the result does not depend on the design
vector `d` had, so `with_design_parameters(with_design_parameters(d, w1), w2) == with_design_parameters(d, w2)`. The
points are evaluated at the stations of `d`, and the leading and trailing edges do not move. `w` may have any real
element type, such as `ForwardDiff.Dual`.
"""
function with_design_parameters end

"""
    airfoil_points(d::AirfoilDesign) -> AirfoilPoints

The points of the design `d`, in physical coordinates.
"""
function airfoil_points end

"""
    design_frame(d::AirfoilDesign) -> DesignFrame

The frame in which the design `d` is parametrized: unit chord, the LE at (0, 0), the TE midpoint at (1, 0). A
design does not move its LE or its TE, so its frame does not depend on the design parameters. Defaults to
`DesignFrame(airfoil_points(d))`.
"""
design_frame(d::AirfoilDesign) = DesignFrame(airfoil_points(d))

"""
    default_bounds(d::AirfoilDesign; kwargs...) -> (lb, ub)

Default bounds `lb .<= design_parameters(d) .<= ub` for an optimizer; each design type documents its rule and
keywords. The bounds are absolute, so check that the design itself is inside them.
"""
function default_bounds end

"""
    parameter_side(d::AirfoilDesign, i) -> Symbol

The surface that the design parameter `i` moves: `:top`, `:bottom` or `:both`.
"""
function parameter_side end

"""
    surface_velocity(d::AirfoilDesign, i, side) -> f

The surface velocity of the design parameter `i`, as a function `f`, in the design frame (see [`design_frame`](@ref)):
- `side = :top` or `:bottom`: `f(xd)` is ``∂y/∂w_i`` on that surface at the fixed chordwise station `xd ∈ [0, 1]`
  (the surface moves vertically in the design frame);
- `side = :base`: `f(η)`, `η ∈ [0, 1]` from the upper to the lower TE point, is the vertical velocity along the base
  of a blunt TE: the linear interpolation of the velocities of the two TE points.

The generic method is a central finite difference of [`with_design_parameters`](@ref) with step `h`, at the stations
of `d`, interpolated linearly in between (see [`chordwise_interpolant`](@ref)). It needs no mesh, so it is cheap.
Design types define exact methods.
"""
function surface_velocity(d::AirfoilDesign, i::Integer, side::Symbol; h::Real = 1e-6)
    check_side(side)
    w = design_parameters(d)
    checkbounds(w, i)
    f = design_frame(d)
    a0 = to_design(f, airfoil_points(d))
    ap, am = (to_design(f, airfoil_points(with_design_parameters(d, w .+ s .* h .* (eachindex(w) .== i)))) for s in (1, -1))
    side === :top && return chordwise_interpolant(a0.xu, (ap.yu - am.yu) / 2h)
    side === :bottom && return chordwise_interpolant(a0.xl, (ap.yl - am.yl) / 2h)
    vu, vl = (ap.yu[end] - am.yu[end]) / 2h, (ap.yl[end] - am.yl[end]) / 2h
    return η -> (1 - η) * vu + η * vl
end

check_side(side::Symbol) =
    side in (:top, :bottom, :base) || throw(ArgumentError("the side is :top, :bottom or :base, got :$side"))

# Deprecated names, kept one release

Base.@deprecate get_DesignParameters(d::AirfoilDesign) design_parameters(d)
Base.@deprecate create_AirfoilDesign(d::AirfoilDesign, w::AbstractVector{<:Real}) with_design_parameters(d, w)

function perturb_DesignParameter(d::AirfoilDesign, i::Integer, δ::Real)
    Base.depwarn("`perturb_DesignParameter(d, i, δ)` is deprecated, use `with_design_parameters(d, w)` with " *
                 "`w = design_parameters(d); w[i] += δ`.", :perturb_DesignParameter)
    w = design_parameters(d)
    w[i] += δ
    return with_design_parameters(d, w)
end

Base.@deprecate get_airfoil_coordinates(filename::AbstractString) AirfoilPoints(read_airfoil(filename)...)
