# The design interface: v2 (phase 3 starts it, phase 4 completes it), the v1 names on top of it, deprecated names

abstract type AirfoilDesign end
abstract type DesignParameters end

"""
    design_parameters(d::AirfoilDesign) -> Vector

The design vector `w` of the design `d`: the values an optimizer changes.
"""
function design_parameters end

"""
    with_design_parameters(d::AirfoilDesign, w) -> AirfoilDesign

The design `d` with the design vector `w`. It is a pure function of `w`: the result does not depend on the design
vector `d` had, so `with_design_parameters(with_design_parameters(d, w1), w2) == with_design_parameters(d, w2)`. The
points are evaluated at the stations of `d`. `w` may have any real element type, such as `ForwardDiff.Dual`.
"""
function with_design_parameters end

"""
    airfoil_points(d::AirfoilDesign) -> AirfoilPoints

The points of the design `d`.
"""
function airfoil_points end

# v1 names (they become deprecations in phase 4); a design type can still define its own methods
get_DesignParameters(d::AirfoilDesign) = design_parameters(d)
create_AirfoilDesign(d::AirfoilDesign, w::AbstractVector{<:Real}) = with_design_parameters(d, w)

function perturb_DesignParameter(d::AirfoilDesign, i::Integer, δ::Real)
    w = design_parameters(d)
    w[i] += δ
    return with_design_parameters(d, w)
end

# Deprecated names, kept one release

Base.@deprecate get_airfoil_coordinates(filename::AbstractString) AirfoilPoints(read_airfoil(filename)...)
