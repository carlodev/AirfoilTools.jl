module AirfoilRBF

# Radial basis function (RBF) morphing of airfoils. The kernels, and their names, follow A. de Boer,
# M. S. van der Schoot and H. Bijl, "Mesh deformation based on radial basis function interpolation",
# Computers & Structures 85(11-14), 784-795, 2007, doi:10.1016/j.compstruc.2007.01.013

using LinearAlgebra
using ..AirfoilCore
import ..AirfoilCore: design_parameters, with_design_parameters, airfoil_points, design_frame, default_bounds,
                      parameter_side, surface_velocity, check_side, move_surfaces, design_record, design_from_record
using ..AirfoilCore: make_record, float_vector, record_entry, record_floats

export RBFFunction, RBFFunctionGlobalSupport, RBFFunctionLocalSupport
export RBF_CP0, RBF_CP2, RBF_CP4, RBF_CP6, RBF_CTPS0, RBF_CTPS1, RBF_IQB, RBF_GAUSS
public fRBF, support_radius
export MorphRBF, MorphRBF!, AirfoilPoints2vv, vv2AirfoilPoints
export ControlPoints, RBFGeometry, RBFDesign

include("RBF_Functions.jl")
include("RBF_Morphing.jl")
include("RBF_Interface.jl")
include("RBFDesign.jl")

end
