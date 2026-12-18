module AirfoilHH

# Hicks-Henne bump functions: R. M. Hicks and P. A. Henne, "Wing design by numerical optimization",
# Journal of Aircraft 15(7), 407-412, 1978, doi:10.2514/3.58379

using ..AirfoilCore
import ..AirfoilCore: design_parameters, with_design_parameters, airfoil_points, design_frame, default_bounds,
                      parameter_side, surface_velocity, check_side, move_surfaces, design_record, design_from_record
using ..AirfoilCore: make_record, float_vector, record_entry, record_floats

export HicksHenneDesign
public hicks_henne_bump, hicks_henne_peaks

include("HicksHenne.jl")

end
