# Plot the DU89 airfoil inside a ±δ ribbon, with its CST approximation.
# Run from the repository root: julia --project=examples examples/CST/EX2.jl
using AirfoilTools
using Plots

fname = "DU89.csv" #"n0012.csv"
NW = 20 # CST weights per surface

ap0 = AirfoilPoints(read_airfoil(joinpath(@__DIR__, "..",fname))...)

# CST approximation of the airfoil: least-squares fit, at the points of ap0
ap1 = airfoil_points(CSTDesign(ap0, NW))

function offset_ribbon(x, y, δ)
    n = length(x)
    x = collect(x)
    y = collect(y)

    # Compute tangents using central differences
    dx = similar(x)
    dy = similar(y)

    dx[1]   = x[2] - x[1]
    dy[1]   = y[2] - y[1]
    dx[end] = x[end] - x[end-1]
    dy[end] = y[end] - y[end-1]

    for i in 2:n-1
        dx[i] = x[i+1] - x[i-1]
        dy[i] = y[i+1] - y[i-1]
    end

    # Compute normals (perpendicular to tangents)
    nx = -dy
    ny = dx

    # Normalize normals
    norms = sqrt.(nx.^2 + ny.^2)
    nx ./= norms
    ny ./= norms

    # Offset coordinates by ±δ along normals
    x_plus  = x .+ δ .* nx
    y_plus  = y .+ δ .* ny
    x_minus = x .- δ .* nx
    y_minus = y .- δ .* ny

    return (x_plus, y_plus, x_minus, y_minus)
end
# The closed contour, in Selig order (TE -> upper surface -> LE -> lower surface -> TE)
x_all, y_all, _ = selig(ap0)

# Compute offset ribbon
δ = 0.005
x_plus, y_plus, x_minus, y_minus = offset_ribbon(x_all, y_all, δ)

function plot_airfoil_with_ribbon(x, y, x_plus, y_plus, x_minus, y_minus; δ=0.01)
    # Construct ribbon as a closed polygon (outer + reversed inner)
    xr = vcat(x_plus, reverse(x_minus))
    yr = vcat(y_plus, reverse(y_minus))
    
    # Plot ribbon as filled area
    ribbon_shape = Shape(xr, yr)
    plot(ribbon_shape, c=:lightblue, label="±δ = $δ",linecolor=:transparent, legend=:outertopright)

    # Plot original airfoil on top
    plot!(x, y, color=:black, linewidth=2, label="Airfoil")
    
    # Formatting
    plot!(aspect_ratio=:equal, xlabel="x", ylabel="y", title="Airfoil with ±δ Ribbon")
end


plot_airfoil_with_ribbon(x_all, y_all, x_plus, y_plus, x_minus, y_minus; δ=δ)
plot!(ap1.xu, ap1.yu, label="CST approximation",linecolor=:red)
plot!(ap1.xl, ap1.yl, label=false, linecolor=:red)