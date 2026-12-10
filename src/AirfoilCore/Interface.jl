# The design interface (v1 today; v2 arrives in phase 4) and the deprecated names

abstract type AirfoilDesign end
abstract type DesignParameters end

function get_DesignParameters(x)
    error("No method defined for object of type $(typeof(x))")
end

function perturb_DesignParameter(x)
    error("No method defined for object of type $(typeof(x))")
end

function create_AirfoilDesign(x,b::Vector{Float64})
    error("No method defined for object of type $(typeof(x))")

end

# Deprecated names, kept one release

Base.@deprecate get_airfoil_coordinates(filename::AbstractString) AirfoilPoints(read_airfoil(filename)...)
