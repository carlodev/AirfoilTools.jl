# RBF design with 10 control points per side on the DU89 airfoil.
# Run from the repository root: julia --project=examples examples/RBF/EX2.jl
using AirfoilTools
using Plots




"""
In this example we move 5 of the 20 control points of an RBF design of the DU89 airfoil.
"""

fname = "DU89.csv" #airfoil coordinates to load

ap0 = AirfoilPoints(read_airfoil(joinpath(@__DIR__, "..", fname))...)

control_px = collect(LinRange(0.05, 0.95, 10))   # the LE and TE stations do not move: keep away from them

control_points = ControlPoints(control_px,control_px)


R = 0.25 #support radius. If is bigger, the deformation radius increases, try increasing it
RBFfun = RBFFunctionLocalSupport(RBF_CP4, R)

rbfg = RBFGeometry(control_points,RBFfun)
rbfd = RBFDesign(rbfg, ap0)

w0 = design_parameters(rbfd)   # the y of the control stations

w1 = copy(w0)
idx_change = [2,3,4,6,15]
w1[idx_change] = w1[idx_change] .+ 0.05.*rand(length(idx_change))

rbfd2 = with_design_parameters(rbfd, w1)   # always a morph of the baseline rbfd: pure in w1


using Plots
Plots.default(linewidth=2, aspect_ratio = 1)

plot(rbfd.ap.xu,rbfd.ap.yu,linecolor=:black)
plot!(rbfd.ap.xl,rbfd.ap.yl,linecolor=:black)
plot!(rbfd2.ap.xu,rbfd2.ap.yu,linecolor=:red)
plot!(rbfd2.ap.xl,rbfd2.ap.yl,linecolor=:red)