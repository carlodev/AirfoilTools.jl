# The design interface: v2 (phase 3 starts it, phase 4 completes it), the v1 names on top of it, deprecated names

abstract type AirfoilDesign end
abstract type DesignParameters end

"""
    parameters(d::AirfoilDesign) -> Vector

The design vector `w` of the design `d`.
"""
function parameters end

"The length of the design vector of `d`."
nparameters(d::AirfoilDesign) = length(parameters(d))

"""
    with_parameters(d::AirfoilDesign, w) -> AirfoilDesign

The design `d` with the design vector `w`. It is a pure function of `w`: the result does not depend on the parameters
`d` had, so `with_parameters(with_parameters(d, w1), w2) == with_parameters(d, w2)`. The points are evaluated at the
stations of `d`. `w` may have any real element type, such as `ForwardDiff.Dual`.
"""
function with_parameters end

"""
    airfoil_points(d::AirfoilDesign) -> AirfoilPoints

The points of the design `d`.
"""
function airfoil_points end

# v1 names (they become deprecations in phase 4); a design type can still define its own methods
get_DesignParameters(d::AirfoilDesign) = parameters(d)
create_AirfoilDesign(d::AirfoilDesign, w::AbstractVector{<:Real}) = with_parameters(d, w)

function perturb_DesignParameter(d::AirfoilDesign, i::Integer, δ::Real)
    w = parameters(d)
    w[i] += δ
    return with_parameters(d, w)
end

# Deprecated names, kept one release

Base.@deprecate get_airfoil_coordinates(filename::AbstractString) AirfoilPoints(read_airfoil(filename)...)
