module AirfoilTools

include(joinpath("AirfoilCore","AirfoilCore.jl"))

include(joinpath("AirfoilCST","AirfoilCST.jl"))

include(joinpath("AirfoilRBF","AirfoilRBF.jl"))

include(joinpath("AirfoilHH","AirfoilHH.jl"))



# Re-export everything from submodules
include("Export.jl")

end
