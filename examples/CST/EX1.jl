# Fit a CST parametrization to the DU89 airfoil and plot it against the original.
# Run from the repository root: julia --project=examples examples/CST/EX1.jl
using AirfoilTools
using Plots

fname = "DU89.csv" #"n0012.csv"
NW = 15 # CST weights per surface

ap0 = AirfoilPoints(read_airfoil(joinpath(@__DIR__, "..", fname))...)
d = CSTDesign(ap0, NW)            # least-squares fit, at the points of ap0
ap1 = airfoil_points(d)

Plots.default(linewidth=2)
plot(ap0.xu, ap0.yu, label="original", linecolor=:black, aspect_ratio = 1)
plot!(ap0.xl, ap0.yl, label=false, linecolor=:black)

plot!(ap1.xu, ap1.yu, label="CST approximation",linecolor=:red)
plot!(ap1.xl, ap1.yl, label=false, linecolor=:red)

@show maximum(abs.(ap1.yu - ap0.yu))
@show maximum(abs.(ap1.yl - ap0.yl))
