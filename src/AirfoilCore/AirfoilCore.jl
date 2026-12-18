module AirfoilCore

using LinearAlgebra
using Downloads

# airfoil points and their features
export AirfoilPoints
export selig, surface, leading_edge, trailing_edge, te_midpoint, chord, is_sharp, airfoil_name
public is_clockwise

# coordinate I/O and NACA airfoils
export read_airfoil, write_airfoil_csv, dat_to_csv, from_url_to_csv, naca4
public read_coordinates, parse_dat, airfoil_name_from_url

# design frame and geometry
export DesignFrame, to_design, to_physical, rotate, chordwise_interpolant
export thickness, camber, max_thickness, thickness_penalty

# design interface (v2)
export AirfoilDesign, DesignParameters, design_parameters, with_design_parameters, airfoil_points
export design_frame, default_bounds, parameter_side, surface_velocity

# records: designs as plain values, and back
export design_record, design_from_record, airfoil_record

# deprecated
export get_DesignParameters, perturb_DesignParameter, create_AirfoilDesign, get_airfoil_coordinates

include("AirfoilPoints.jl")
include("Features.jl")
include("IO.jl")
include("Geometry.jl")
include("Interface.jl")
include("Records.jl")

end
