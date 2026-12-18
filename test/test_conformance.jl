# The design interface contract, for every design type, on a sharp and on a blunt airfoil

flat(a::AirfoilPoints) = [a.xu; a.yu; a.xl; a.yl]

function test_conformance(d::AirfoilDesign; h = 1e-6)
    ap, w = airfoil_points(d), design_parameters(d)
    n = length(w)
    f = design_frame(d)

    # the design reproduces itself, and is pure in w
    @test flat(airfoil_points(with_design_parameters(d, w))) ≈ flat(ap) atol = 1e-12
    w1, w2 = w .+ 0.01 .* sin.(1:n), w .- 0.005 .* cos.(1:n)
    d1 = with_design_parameters(d, w1)
    @test design_parameters(d1) == w1
    @test flat(airfoil_points(with_design_parameters(d1, w2))) ≈ flat(airfoil_points(with_design_parameters(d, w2))) atol = 1e-12

    # same points, same LE index, same number of parameters; the LE, the TE and so the frame stay
    a1 = airfoil_points(d1)
    @test length(a1.xu) == length(ap.xu) && length(a1.xl) == length(ap.xl)
    @test length(design_parameters(d1)) == n
    @test leading_edge(a1) == leading_edge(ap)
    @test is_sharp(a1) == is_sharp(ap)
    @test reduce(vcat, collect.(trailing_edge(a1))) ≈ reduce(vcat, collect.(trailing_edge(ap))) atol = 1e-12
    f1 = design_frame(d1)
    @test [f1.le..., f1.chord, f1.angle] ≈ [f.le..., f.chord, f.angle] atol = 1e-12

    # surface velocities: the central finite difference of with_design_parameters, in the design frame
    a0 = to_design(f, ap)
    for i in 1:n
        @test parameter_side(d, i) in (:top, :bottom, :both)
        e = h .* (1:n .== i)
        ap_, am_ = to_design(f, airfoil_points(with_design_parameters(d, w + e))), to_design(f, airfoil_points(with_design_parameters(d, w - e)))
        fd = Dict(:top => (a0.xu, (ap_.yu - am_.yu) / 2h), :bottom => (a0.xl, (ap_.yl - am_.yl) / 2h),
                  :base => ([0.0, 1.0], [ap_.yu[end] - am_.yu[end], ap_.yl[end] - am_.yl[end]] / 2h))
        for (side, (x, v)) in fd
            @test surface_velocity(d, i, side).(x) ≈ v atol = 1e-6
        end
    end

    lb, ub = default_bounds(d)
    @test length(lb) == length(ub) == n
    @test all(lb .< ub)

    test_record(d)
    test_record(d1)
end

# The record of a design: plain values that rebuild the same design, exactly
function test_record(d::AirfoilDesign)
    r = design_record(d)
    @test isplain(r)
    @test r["type"] == string(nameof(typeof(d))) && r["format_version"] == 1 && r["w"] == design_parameters(d)
    e = design_from_record(r)
    @test nameof(typeof(e)) == nameof(typeof(d))
    @test airfoil_points(e) == airfoil_points(d)
    @test airfoil_name(airfoil_points(e)) == airfoil_name(airfoil_points(d))
    @test design_parameters(e) == design_parameters(d)
    fe, fd = design_frame(e), design_frame(d)
    @test (fe.le, fe.chord, fe.angle) == (fd.le, fd.chord, fd.angle)
    @test default_bounds(e) == default_bounds(d)
    for i in eachindex(design_parameters(d)), side in (:top, :bottom, :base)
        @test parameter_side(e, i) == parameter_side(d, i)
        @test surface_velocity(e, i, side).(0:0.05:1) == surface_velocity(d, i, side).(0:0.05:1)
    end
end

# A design with the three required functions only: the upper surface scaled by 1 + w[1], the lower by 1 + w[2]
struct ScaledDesign{T} <: AirfoilDesign
    ap0::AirfoilPoints{Float64}
    w::Vector{T}
end
AirfoilTools.design_parameters(d::ScaledDesign) = copy(d.w)
AirfoilTools.with_design_parameters(d::ScaledDesign, w::AbstractVector{<:Real}) = ScaledDesign(d.ap0, collect(w))
AirfoilTools.airfoil_points(d::ScaledDesign) =
    AirfoilPoints(d.ap0.xu, (1 + d.w[1]) * d.ap0.yu, d.ap0.xl, (1 + d.w[2]) * d.ap0.yl)

naca = AirfoilPoints(naca4("2412"; n = 40)...)                    # sharp TE
n6422 = AirfoilPoints(read_airfoil(joinpath(DATA, "NACA6422.csv"))...)   # blunt TE
rbfg = RBFGeometry(ControlPoints([0.1, 0.3, 0.5, 0.7, 0.9], [0.15, 0.4, 0.75]), RBFFunctionLocalSupport(RBF_CP4, 0.5))

@testset "$name" for (name, d) in [
        "CST, sharp TE" => CSTDesign(naca, 6, 4),
        "CST, blunt TE" => CSTDesign(n6422, 8),
        "RBF, sharp TE, moved frame" => RBFDesign(rbfg, to_physical(DesignFrame((0.3, -0.2), 2.0, deg2rad(-10)), naca)),
        "RBF, blunt TE" => RBFDesign(rbfg, n6422),
        "Hicks-Henne, sharp TE, moved frame" => HicksHenneDesign(to_physical(DesignFrame((0.3, -0.2), 2.0, deg2rad(-10)), naca), 5, 4),
        "Hicks-Henne, blunt TE" => HicksHenneDesign(n6422, 6; t = 2)]
    @test is_sharp(airfoil_points(d)) == occursin("sharp", name)
    test_conformance(d)
end

@testset "generic fallbacks" begin
    d = ScaledDesign(CSTDesign([0.17, 0.2, 0.22], [-0.17, -0.1], 40).ap, [0.0, 0.0])
    ap = airfoil_points(d)
    @test design_frame(d).chord == 1 && design_frame(d).le == (0, 0)
    # the finite-difference velocity: ∂yu/∂w₁ = yu, exact at the stations and linear in between
    v = surface_velocity(d, 1, :top)
    @test v.(ap.xu) ≈ ap.yu atol = 1e-9
    @test v((ap.xu[3] + ap.xu[4]) / 2) ≈ (ap.yu[3] + ap.yu[4]) / 2 atol = 1e-9
    @test v(-0.1) ≈ ap.yu[1] atol = 1e-9                             # flat outside
    @test v(1.1) ≈ ap.yu[end] atol = 1e-9
    @test maximum(abs, surface_velocity(d, 1, :bottom).(ap.xl)) < 1e-9
    @test surface_velocity(d, 2, :base)(0.5) ≈ 0 atol = 1e-9
    @test_throws BoundsError surface_velocity(d, 3, :top)
    @test_throws ArgumentError surface_velocity(d, 1, :side)
    @test_throws MethodError default_bounds(d)                    # no generic bounds
    @test_throws MethodError design_record(d)                     # no generic record

    # chordwise_interpolant sorts the stations and drops repeated ones
    g = chordwise_interpolant([1.0, 0.0, 0.5, 0.5], [2.0, 0.0, 1.0, 1.0])
    @test g(0.25) ≈ 0.5 && g(0.75) ≈ 1.5 && g(-1) == 0 && g(2) == 2
    @test_throws ArgumentError chordwise_interpolant([0.5, 0.5], [1.0, 1.0])
end
