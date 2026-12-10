using ForwardDiff

@testset "thickness and camber" begin
    ap = AirfoilPoints(naca4("0012")...)
    @test thickness(ap, 0.3) ≈ 0.12 atol = 1e-4                  # NACA 0012: 12 % at 30 % of the chord
    @test thickness(ap, [0.0, 1.0]) ≈ [0.0, 0.0] atol = 1e-15     # sharp TE
    @test all(abs.(camber(ap, range(0, 1, length = 11))) .< 1e-15) # symmetric
    t, x = max_thickness(ap)
    @test t ≈ 0.12 atol = 1e-4
    @test x ≈ 0.3 atol = 0.01

    # NACA 2412: 2 % camber at 40 % of the chord, measured from the chord of the design frame, whose LE (the point
    # farthest from the TE) is slightly off (0, 0) for naca4's cambered points
    c = AirfoilPoints(naca4("2412")...)
    @test camber(c, 0.4) ≈ 0.02 atol = 2e-3
    @test thickness(c, 0.3) ≈ 0.12 atol = 1e-3

    # the design frame: chord, position and pitch do not matter
    F = DesignFrame((0.3, -0.2), 2.0, deg2rad(-10))
    xs = range(0, 1, length = 21)
    @test thickness(to_physical(F, c), xs) ≈ thickness(c, xs) atol = 1e-14
    @test camber(to_physical(F, c), xs) ≈ camber(c, xs) atol = 1e-14
    @test all(max_thickness(to_physical(F, c)) .≈ max_thickness(c))

    # blunt TE: the thickness at the TE is the base
    b = CSTDesign([0.17, 0.20, 0.22], [-0.17, -0.10, -0.12], 40; dz = 0.0025).ap
    @test thickness(b, 1.0) ≈ 0.005
end

@testset "thickness penalty" begin
    # a thick airfoil with a blunt TE: at least 0.5 % thick from 1 % to 99 % of the chord
    d = CSTDesign([0.17, 0.20, 0.22], [-0.17, -0.10, -0.12], 100; dz = 0.003)
    @test minimum(thickness(d.ap, range(0.01, 0.99, length = 201))) > 0.005
    @test thickness_penalty(d.ap) == 0

    # the definition: weight Σ max(min_thickness - t, 0)² on n stations
    x = range(0.01, 0.99, length = 201)
    v = max.(0.02 .- thickness(d.ap, x), 0)
    @test thickness_penalty(d.ap; min_thickness = 0.02) ≈ 1000 * sum(abs2, v)
    @test thickness_penalty(d.ap; min_thickness = 0.02, weight = 1) ≈ sum(abs2, v)
    @test thickness_penalty(d.ap; min_thickness = 0.02, n = 11, margin = 0.1) ≈
          1000 * sum(abs2, max.(0.02 .- thickness(d.ap, range(0.1, 0.9, length = 11)), 0))

    # independent of the angle of attack (VMSAdjoint computed it on rotated points)
    F = DesignFrame((0.0, 0.0), 1.0, deg2rad(-8))
    @test thickness_penalty(to_physical(F, d.ap); min_thickness = 0.02) ≈ thickness_penalty(d.ap; min_thickness = 0.02)

    # ForwardDiff through the design: CST and Hicks-Henne (exit of phase 5)
    for dd in (d, HicksHenneDesign(d.ap, 5))
        w = design_parameters(dd)
        f(w) = thickness_penalty(airfoil_points(with_design_parameters(dd, w)); min_thickness = 0.02)
        g = ForwardDiff.gradient(f, w)
        h = 1e-7
        fd = [(f(w .+ h .* (eachindex(w) .== k)) - f(w .- h .* (eachindex(w) .== k))) / 2h for k in eachindex(w)]
        @test f(w) > 0 && any(!iszero, g)
        @test g ≈ fd rtol = 1e-6
    end
end
