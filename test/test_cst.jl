# CST: basis, cosine grid, least-squares fit, design interface. Ported in part from AirfoilGmsh's test_cst.jl.

using AirfoilTools: cst_basis
using ForwardDiff

# Independent Kulfan CST: y(x) = x^N1 (1-x)^N2 Σᵢ wᵢ C(n,i) xⁱ (1-x)ⁿ⁻ⁱ + x·dz
bernstein(n, i, x) = binomial(n, i) * x^i * (1 - x)^(n - i)
ref_cst(w, x, N1, N2, dz) =
    [xi^N1 * (1 - xi)^N2 * sum(w[i+1] * bernstein(length(w) - 1, i, xi) for i in 0:length(w)-1) + xi * dz for xi in x]

const WU = [0.17, 0.20, 0.22, 0.18, 0.20, 0.15]
const WL = [-0.17, -0.10, -0.12, -0.05]
const XS = [0.0, 0.01, 0.1, 0.3, 0.5, 0.8, 1.0]

@testset "basis" begin
    x = collect(range(0, 1, length = 11))
    C = @. sqrt(x) * (1 - x)
    @test vec(sum(cst_basis(x, 6), dims = 2)) ≈ C           # the Bernstein polynomials add up to one
    @test cst_basis(x, 2) ≈ [C .* (1 .- x) C .* x]
    @test cst_basis(x, 3, 1, 1) ≈ (x .* (1 .- x)) .* [(1 .- x) .^ 2 2x .* (1 .- x) x .^ 2]
    @test_throws ArgumentError cst_basis(x, 0)
    @test_throws ArgumentError cst_basis(x, 3, 0, 1)
end

@testset "coordinates (characterization)" begin
    d = CSTDesign(WU, WL, XS, XS; dz = 0.003)
    yu, yl = d.ap.yu, d.ap.yl
    @test yu ≈ ref_cst(WU, XS, 0.5, 1.0, 0.003) atol = 1e-15
    @test yl ≈ ref_cst(WL, XS, 0.5, 1.0, -0.003) atol = 1e-15
    @test CSTDesign(WU, WU, XS, XS; N2 = 0.5).ap.yu ≈ ref_cst(WU, XS, 0.5, 0.5, 0.0) atol = 1e-15

    # frozen values (2026-12-10)
    @test yu ≈ [0.0, 0.017007461337342, 0.05254801164082553, 0.07695405954018442,
                0.07132679464217158, 0.034694975254171034, 0.003] atol = 1e-14
    @test yl ≈ [0.0, -0.01665475518, -0.043423347996184164, -0.04937782811966722,
                -0.04039087296526012, -0.017183092612846607, -0.003] atol = 1e-14

    # LE at the origin; dz is half the thickness of the TE, ±dz per side
    @test leading_edge(d.ap) == (0.0, 0.0)
    @test !is_sharp(d.ap) && trailing_edge(d.ap) == [(1.0, 0.003), (1.0, -0.003)]
end

@testset "cosine grid" begin
    d = CSTDesign(WU, WL, 100)
    @test length(d.ap.xu) == length(d.ap.xl) == 51 && d.ap.xu == d.ap.xl
    x, y, ile = selig(d.ap)                                 # the closed contour: N + 1 points
    @test length(x) == 101 && ile == 51
    @test x[1] == 1 && x[51] == 0 && x[end] == 1
    @test y[1] == 0 && y[51] == 0 && y[end] == 0            # sharp TE, nose at the origin
    @test all(y[2:50] .> 0) && all(y[52:end-1] .< 0)        # upper, then lower surface
    @test issorted(d.ap.xu) && d.ap.xu[26] == 0.5

    b = CSTDesign(WU, WL, 100; dz = 0.004)
    @test b.ap.xu == d.ap.xu && b.ap.yu[end] ≈ 0.004 && b.ap.yl[end] ≈ -0.004
    @test length(CSTDesign(WU, WL).ap.xu) == 101            # N = 200 by default
    @test_throws ArgumentError CSTDesign(WU, WL, 101)
    @test_throws ArgumentError CSTDesign(WU, WL, 2)
    @test_throws ArgumentError CSTDesign(WU, WL, [0.1, 0.5, 1.0], [0.0, 0.5, 1.0])   # no common LE
end

@testset "least-squares fit" begin
    # the fit recovers the weights of a CST airfoil exactly
    d = CSTDesign(WU, WL, 200; dz = 0.003)
    @test cst_fit(d.ap.xu, d.ap.yu, 6; dz = 0.003) ≈ WU atol = 1e-10
    @test cst_fit(d.ap.xl, d.ap.yl, 4; dz = -0.003) ≈ WL atol = 1e-10
    @test_throws ArgumentError cst_fit([0.0, 1.0], [0.0, 0.0], 3)
    @test_throws DimensionMismatch cst_fit(d.ap.xu, d.ap.yu[1:end-1], 3)

    # ... and so does the design fit, with dz = half the TE thickness
    f = CSTDesign(d.ap, 6, 4)
    @test design_parameters(f) ≈ [WU; WL] atol = 1e-10
    @test f.dz ≈ 0.003
    @test f.ap ≈ d.ap atol = 1e-14

    # in the design frame: the same weights for the airfoil scaled, pitched and moved
    frame = DesignFrame((0.3, -0.2), 2.0, deg2rad(-10))
    g = CSTDesign(to_physical(frame, d.ap), 6, 4)
    @test design_parameters(g) ≈ [WU; WL] atol = 1e-9
    @test g.dz ≈ 0.003
    @test g.ap ≈ d.ap atol = 1e-12

    # NACA 0012 (sharp TE): 1.7e-4 chord with 6 weights per side, at the nose; 7e-5 with 10
    ap = AirfoilPoints(naca4("0012")...)
    for (n, tol) in ((6, 2e-4), (10, 1e-4))
        f = CSTDesign(ap, n)
        @test f.dz == 0                                     # the stations of ap, in its design frame (≈ the same)
        @test f.ap.xu ≈ ap.xu atol = 1e-15
        @test f.ap.xl ≈ ap.xl atol = 1e-15
        @test maximum(abs, f.ap.yu - ap.yu) < tol && maximum(abs, f.ap.yl - ap.yl) < tol
    end

    # a blunt file (closing_tol = 0 keeps its 0.25 % TE)
    n12 = AirfoilPoints(read_airfoil(joinpath(DATA, "n0012.csv"))...; closing_tol = 0)
    f = CSTDesign(n12, 8)
    @test f.dz ≈ 0.00126 rtol = 1e-3
    @test maximum(abs, [f.ap.yu - n12.yu; f.ap.yl - n12.yl]) < 2e-4
end

@testset "sharp or blunt trailing edge" begin
    # from weights: dz = 0 is sharp; dz > 0 is blunt, with the TE points at (1, ±dz)
    @test is_sharp(CSTDesign(WU, WL, 100).ap)
    @test trailing_edge(CSTDesign(WU, WL, 100; dz = 0.0025).ap) == [(1.0, 0.0025), (1.0, -0.0025)]
    @test_throws ArgumentError CSTDesign(WU, WL, 100; dz = -0.001)

    # from a blunt airfoil with a slanted base (NACA 6422, 0.45 % thick): keep, close or set its TE
    ap = AirfoilPoints(read_airfoil(joinpath(DATA, "NACA6422.csv"))...)
    a = to_design(DesignFrame(ap), ap)
    keep = CSTDesign(ap, 8)
    @test keep.dz ≈ (a.yu[end] - a.yl[end]) / 2
    @test keep.dz ≈ 0.002265 rtol = 1e-3
    @test trailing_edge(keep.ap) == [(1.0, keep.dz), (1.0, -keep.dz)]
    shut = CSTDesign(ap, 8; dz = 0)
    @test is_sharp(shut.ap) && trailing_edge(shut.ap) == [(1.0, 0.0)]
    set = CSTDesign(ap, 8; dz = 0.004)
    @test trailing_edge(set.ap) == [(1.0, 0.004), (1.0, -0.004)]
    # the fit follows the data behind the nose, and closing the TE changes the front 80 % by less than 2.5e-4
    back, front = a.xu .>= 0.5, a.xu .< 0.8
    @test maximum(abs, keep.ap.yu[back] - a.yu[back]) < 2e-4
    @test maximum(abs, shut.ap.yu[front] - keep.ap.yu[front]) < 2.5e-4

    # the weights move neither the LE nor the TE: the TE stays sharp or blunt
    for d in (keep, shut)
        dw = with_design_parameters(d, design_parameters(d) .+ 0.05)
        @test leading_edge(dw.ap) == leading_edge(d.ap) == (0.0, 0.0)
        @test trailing_edge(dw.ap) == trailing_edge(d.ap)
    end
end

@testset "refine a coarse airfoil" begin
    # 31 points of a NACA 2412, fitted and resampled at 301
    coarse = AirfoilPoints(naca4("2412"; n = 15)...; name = "naca2412")
    fine = CSTDesign(CSTDesign(coarse, 6, 4), 300)
    @test length(fine.ap.xu) == 151 && length(fine.wu) == 6 && length(fine.wl) == 4
    @test airfoil_name(fine.ap) == "naca2412"
    # close to the exact airfoil at points the fit did not see
    exact = AirfoilPoints(naca4("2412"; n = 80)...)
    e = CSTDesign(fine.wu, fine.wl, exact.xu, exact.xl).ap
    err = [e.yu - exact.yu; e.yl - exact.yl]
    @test maximum(abs, err) < 3e-3                          # 0.3 % of the chord, at the nose
    @test sqrt(sum(abs2, err) / length(err)) < 5e-4
end

mktempdir() do dir
    @testset "CSV files" begin
        # a TE thicker than closing_tol (0.5 % of the chord) stays blunt in the file
        for (dz, sharp) in ((0.0, true), (0.004, false))
            d = CSTDesign(WU, WL, 200; dz)
            f = write_airfoil_csv(joinpath(dir, "cst.csv"), d.ap)
            ap = AirfoilPoints(read_airfoil(f)...)
            @test is_sharp(ap) == sharp && ap == d.ap
        end
    end
end

@testset "design interface" begin
    # a fitted design: its stations are those of the airfoil, not a cosine grid
    d = CSTDesign(AirfoilPoints(naca4("2412"; n = 40)...), 6, 4)
    w0 = design_parameters(d)
    @test d isa AirfoilDesign && length(w0) == 10
    @test w0 == [d.wu; d.wl] && airfoil_points(d) === d.ap
    @test (@inferred with_design_parameters(d, w0)).ap == d.ap
    @test_throws DimensionMismatch with_design_parameters(d, w0[1:9])

    # pure in w, and at the stations of the design
    w1, w2 = w0 .+ 0.01, w0 .- 0.02
    @test with_design_parameters(with_design_parameters(d, w1), w2).ap == with_design_parameters(d, w2).ap
    @test with_design_parameters(d, w1).ap.xu == d.ap.xu && with_design_parameters(d, w1).ap.xl == d.ap.xl

    # y is linear in the weights: ∂y/∂wᵢ is column i of the basis on the side of wᵢ, 0 on the other
    Au, Al = cst_basis(d.ap.xu, 6), cst_basis(d.ap.xl, 4)
    δ = 1e-3
    for i in (1, 3, 6, 7, 10)
        w = copy(w0)
        w[i] += δ
        di = with_design_parameters(d, w)
        if i <= 6
            @test di.ap.yu - d.ap.yu ≈ δ .* Au[:, i] atol = 1e-15
            @test di.ap.yl == d.ap.yl
        else
            @test di.ap.yl - d.ap.yl ≈ δ .* Al[:, i-6] atol = 1e-15
            @test di.ap.yu == d.ap.yu
        end

        # the deprecated v1 names give the same designs
        @test (@test_deprecated get_DesignParameters(di)) == w
        @test (@test_deprecated create_AirfoilDesign(d, w)).ap == di.ap
        @test (@test_deprecated perturb_DesignParameter(d, i, δ)).ap == di.ap

        # the surface velocity is that column, exactly
        side = i <= 6 ? :top : :bottom
        @test parameter_side(d, i) == side
        @test surface_velocity(d, i, side).(side === :top ? d.ap.xu : d.ap.xl) ≈ (i <= 6 ? Au[:, i] : Al[:, i-6]) atol = 1e-15
        @test surface_velocity(d, i, side === :top ? :bottom : :top)(0.3) == 0
        @test surface_velocity(d, i, :base)(0.5) == 0           # dz is fixed: the base does not move
    end
    @test surface_velocity(d, 1, :top)(-1e-17) == 0             # flat outside the chord
    @test_throws BoundsError parameter_side(d, 11)

    # ForwardDiff through the points: the Jacobian is the basis
    J = ForwardDiff.jacobian(w -> (ap = airfoil_points(with_design_parameters(d, w)); [ap.yu; ap.yl]), w0)
    nu = length(d.ap.xu)
    @test J[1:nu, 1:6] ≈ Au && J[nu+1:end, 7:10] ≈ Al
    @test iszero(J[1:nu, 7:10]) && iszero(J[nu+1:end, 1:6])
    # and of a scalar: the area of the airfoil (trapezoids), linear in w
    area(ap) = sum((ap.xu[2:end] - ap.xu[1:end-1]) .* (ap.yu[2:end] + ap.yu[1:end-1])) / 2 -
               sum((ap.xl[2:end] - ap.xl[1:end-1]) .* (ap.yl[2:end] + ap.yl[1:end-1])) / 2
    g = ForwardDiff.gradient(w -> area(airfoil_points(with_design_parameters(d, w))), w0)
    @test g ≈ [(area(with_design_parameters(d, w0 .+ 1e-6 .* (1:10 .== i)).ap) - area(d.ap)) / 1e-6 for i in 1:10] rtol = 1e-6

    # bounds: a narrow box at the nose, VMSAdjoint's absolute box elsewhere (lower surface mirrored)
    lb, ub = default_bounds(d)
    nose, rest = [1, 2, 3, 7, 8, 9], [4, 5, 6, 10]
    @test lb[nose] ≈ w0[nose] .- 0.03 && ub[nose] ≈ w0[nose] .+ 0.03
    @test lb[rest] == [-0.15, -0.15, -0.15, -0.5] && ub[rest] == [0.5, 0.5, 0.5, 0.15]
    @test all(lb .< w0 .< ub)                                                  # the NACA 2412 fit is inside
    @test default_bounds(d; Δnose = 0.01)[2][nose] ≈ w0[nose] .+ 0.01
    @test length.(default_bounds(CSTDesign([0.2, 0.2], [-0.2], 40))) == (3, 3)   # fewer than 3 weights per side
    @test_throws ArgumentError default_bounds(d; Δnose = 0)
end

@testset "many weights, other element types" begin
    # 30 weights per side: binomial(29, j) does not overflow (factorial(29) did). Equal weights f give y = f C(x)
    d = CSTDesign(fill(0.2, 30), fill(-0.2, 30), 200)
    @test d.ap.yu ≈ @.(0.2 * sqrt(d.ap.xu) * (1 - d.ap.xu)) atol = 1e-15
    @test d.ap.yl ≈ -d.ap.yu atol = 1e-15

    b = CSTDesign(big.(WU), big.(WL), 40)
    @test b isa CSTDesign{BigFloat}
    @test b.ap.yu ≈ CSTDesign(WU, WL, 40).ap.yu atol = 1e-15
    @test CSTDesign(Float32.(WU), Float32.(WL), Float32.(XS), Float32.(XS)) isa CSTDesign{Float32}
end

@testset "deprecated v1 types" begin
    d = CSTDesign(WU, WL, 40; dz = 0.002)
    old = @test_deprecated AirfoilCSTDesign(CSTGeometry(cstw = CSTweights(WU, WL), dz = 0.002), 40)
    @test old isa AirfoilCSTDesign && old.ap == d.ap && design_parameters(old) == [WU; WL]
    @test (@test_deprecated vcat(CSTweights(3, 0.1))) == [0.1, 0.1, 0.1, -0.1, -0.1, -0.1]
end

@testset "circle" begin
    @test circle([0.0, 0.25, 0.5, 1.0]) ≈ [0.0, sqrt(3) / 4, 0.5, 0.0]
    @test circle([1.0]; diameter = 2.0) ≈ [1.0]
    x = collect(range(0, 2, length = 21))
    @test (x .- 1) .^ 2 .+ circle(x; diameter = 2.0) .^ 2 ≈ ones(21)
end
