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

# design frame
export DesignFrame, to_design, to_physical, rotate

# design interface (v2), and the v1 names
export AirfoilDesign, DesignParameters, design_parameters, with_design_parameters, airfoil_points
export get_DesignParameters, perturb_DesignParameter, create_AirfoilDesign

include("AirfoilPoints.jl")
include("Features.jl")
include("IO.jl")
include("Geometry.jl")
include("Interface.jl")

end
