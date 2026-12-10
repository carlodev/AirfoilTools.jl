# Characterization tests: behaviour that the integration phases must keep.

@testset "design types" begin
    @test AirfoilCSTDesign <: AirfoilDesign
    @test RBFDesign <: AirfoilDesign
end

@testset "read n0012 (blunt TE)" begin
    file = joinpath(DATA, "n0012.csv")
    lines = readlines(file)[2:end]
    x = [parse(Float64, split(l, ',')[1]) for l in lines]
    y = [parse(Float64, split(l, ',')[2]) for l in lines]

    ap = get_airfoil_coordinates(file)
    # every point of the file is on exactly one of the two surfaces
    @test length(ap.xu) + length(ap.xl) == length(x)
    @test Set(zip([ap.xu; ap.xl], [ap.yu; ap.yl])) == Set(zip(x, y))
    # NACA0012 is symmetric: the upper surface is above the chord, the lower below
    @test all(>=(0), ap.yu) && all(<=(0), ap.yl)
    @test maximum(ap.yu) ≈ 0.06 atol = 1e-3
    @test minimum(ap.yl) ≈ -0.06 atol = 1e-3
    # blunt trailing edge
    @test (1.0, 0.00126) in zip(ap.xu, ap.yu)
    @test (1.0, -0.00126) in zip(ap.xl, ap.yl)
end

@testset "circle" begin
    @test circle([0.0, 0.25, 0.5, 1.0]) ≈ [0.0, sqrt(3) / 4, 0.5, 0.0]
    @test circle([1.0]; diameter = 2.0) ≈ [1.0]
    x = collect(range(0, 2, length = 21))
    @test (x .- 1) .^ 2 .+ circle(x; diameter = 2.0) .^ 2 ≈ ones(21)
end
