module AirfoilCST

# CST (class-shape transformation) airfoils: B. M. Kulfan, "Universal Parametric Geometry Representation Method",
# J. Aircraft 45(1), 2008, doi:10.2514/1.29958

using ..AirfoilCore
import ..AirfoilCore: design_parameters, with_design_parameters, airfoil_points, default_bounds, parameter_side,
                      surface_velocity, check_side, design_record, design_from_record
using ..AirfoilCore: make_record, float_vector, record_entry, record_floats

export CSTDesign, cst_fit
public cst_basis
export circle

# deprecated
export CSTweights, CSTGeometry

include("CST.jl")
include("CSTDesign.jl")
include("GeometryShapes.jl")
include("Deprecated.jl")

end
