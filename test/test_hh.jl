using ForwardDiff
using AirfoilTools: hicks_henne_bump, hicks_henne_peaks

@testset "bump" begin
    for h in (0.1, 0.3, 0.5, 0.8), t in (2, 3, 5)
        @test hicks_henne_bump(h, h, t) ≈ 1                       # the peak
        @test hicks_henne_bump(0.0, h, t) == 0 && hicks_henne_bump(1.0, h, t) == 0
        x = range(0, 1, length = 401)
        @test all(0 .<= hicks_henne_bump.(x, h, t) .<= 1)
        @test x[argmax(hicks_henne_bump.(x, h, t))] ≈ h atol = 1 / 400
    end
    # m = ln 0.5 / ln h: at h = 0.5 the bump is sin(πx)^t
    @test hicks_henne_bump(0.2, 0.5, 3) ≈ sinpi(0.2)^3
    # the larger t, the narrower the bump
    @test hicks_henne_bump(0.3, 0.5, 5) < hicks_henne_bump(0.3, 0.5, 3) < hicks_henne_bump(0.3, 0.5, 2)
    @test hicks_henne_bump(0.3f0, 0.5f0, 3) isa Float32
    @test hicks_henne_peaks(3) ≈ [(1 - cospi(1 / 4)) / 2, 0.5, (1 + cospi(1 / 4)) / 2]
end

@testset "Hicks-Henne design" begin
    ap = AirfoilPoints(naca4("0012")...)
    d = HicksHenneDesign(ap, 5, 4)
    @test d isa AirfoilDesign
    @test d.ap === ap && design_parameters(d) == zeros(9)
    @test d.h_top == hicks_henne_peaks(5) && d.h_bottom == hicks_henne_peaks(4) && d.t == 3
    @test sprint(show, d) == "HicksHenneDesign(5 + 4 bumps, t = 3.0, $(ap))"

    # the amplitude of the upper bump at 0.5: a move of 0.01 there
    a = [0, 0, 0.01, 0, 0, 0, -0.005, 0, 0]
    d2 = @inferred with_design_parameters(d, a)
    @test design_parameters(d2) == a
    @test maximum(d2.ap.yu - ap.yu) ≈ 0.01 atol = 1e-4
    @test d2.ap.yu - ap.yu ≈ 0.01 .* hicks_henne_bump.(ap.xu, 0.5) atol = 1e-15
    @test d2.ap.yl - ap.yl ≈ -0.005 .* hicks_henne_bump.(ap.xl, d.h_bottom[2]) atol = 1e-15
    @test d2.ap.xu == ap.xu && d2.ap.xl == ap.xl
    @test leading_edge(d2.ap) == leading_edge(ap) && trailing_edge(d2.ap) == trailing_edge(ap)

    # the velocity is the bump, and equals the finite difference to 1e-8 (exit of phase 5)
    @test parameter_side.(Ref(d), 1:9) == [fill(:top, 5); fill(:bottom, 4)]
    for i in 1:9, side in (:top, :bottom, :base)
        v = surface_velocity(d, i, side)
        fd = invoke(surface_velocity, Tuple{AirfoilDesign,Integer,Symbol}, d, i, side)
        x = side === :base ? [0.0, 0.5, 1.0] : side === :top ? ap.xu : ap.xl
        @test v.(x) ≈ fd.(x) atol = 1e-8
    end
    @test surface_velocity(d, 3, :top)(0.5) ≈ 1
    @test surface_velocity(d, 3, :top).([-0.01, 1.01]) == [0, 0]     # flat outside the chord

    # the width exponent and given peaks
    dt = HicksHenneDesign(ap, [0.2, 0.6], [0.4]; t = 2)
    @test dt.h_top == [0.2, 0.6] && dt.h_bottom == [0.4] && dt.t == 2
    @test with_design_parameters(dt, [0.01, 0, 0]).ap.yu ≈ ap.yu .+ 0.01 .* hicks_henne_bump.(ap.xu, 0.2, 2)

    # bounds
    @test default_bounds(d) == (fill(-0.01, 9), fill(0.01, 9))
    @test default_bounds(d; amplitude = 0.02)[2] == fill(0.02, 9)

    # errors
    @test_throws DimensionMismatch with_design_parameters(d, zeros(8))
    @test_throws ArgumentError HicksHenneDesign(ap, [0.0, 0.5])
    @test_throws ArgumentError HicksHenneDesign(ap, [0.5, 1.0])
    @test_throws ArgumentError HicksHenneDesign(ap, 3; t = 0)
    @test_throws ArgumentError default_bounds(d; amplitude = 0)
end

@testset "Hicks-Henne: blunt TE, any frame, ForwardDiff" begin
    apb = AirfoilPoints(read_airfoil(joinpath(DATA, "NACA6422.csv"))...)
    @test !is_sharp(apb)
    d = HicksHenneDesign(apb, 4, 3)
    a = 0.01 .* sin.(1:7)
    d2 = with_design_parameters(d, a)
    @test trailing_edge(d2.ap) == trailing_edge(apb) && leading_edge(d2.ap) == leading_edge(apb)

    # the bumps live in the design frame: moving, scaling and pitching the baseline changes nothing
    F = DesignFrame((0.3, -0.2), 2.0, deg2rad(-10))
    dF = HicksHenneDesign(to_physical(F, apb), 4, 3)
    aF, b = to_design(F, with_design_parameters(dF, a).ap), d2.ap
    @test [aF.xu; aF.yu; aF.xl; aF.yl] ≈ [b.xu; b.yu; b.xl; b.yl] atol = 1e-13

    # linear in a: the Jacobian is the bumps
    f = design_frame(d)
    J = ForwardDiff.jacobian(a -> to_design(f, airfoil_points(with_design_parameters(d, a))).yu, zeros(7))
    x = to_design(f, apb).xu
    @test J[:, 1:4] ≈ [surface_velocity(d, i, :top)(xk) for xk in x, i in 1:4] atol = 1e-15
    @test iszero(J[:, 5:7])
end
