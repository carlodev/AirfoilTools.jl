# Characterization tests: behaviour that the integration phases must keep.

const AC = AirfoilTools.AirfoilCST

# Independent Kulfan CST: y(x) = x^N1 (1-x)^N2 Σᵢ wᵢ C(n,i) xⁱ (1-x)ⁿ⁻ⁱ + x·dz
bernstein(n, i, x) = binomial(n, i) * x^i * (1 - x)^(n - i)
ref_cst(w, x, N1, N2, dz) =
    [xi^N1 * (1 - xi)^N2 * sum(w[i+1] * bernstein(length(w) - 1, i, xi) for i in 0:length(w)-1) + xi * dz for xi in x]

const WU = [0.17, 0.20, 0.22, 0.18, 0.20, 0.15]
const WL = [-0.17, -0.10, -0.12, -0.05]
const XS = [0.0, 0.01, 0.1, 0.3, 0.5, 0.8, 1.0]

@testset "CST coordinates" begin
    yu = AC.compute_airfoil_y(WU, XS, 0.5, 1.0, 0.003)
    yl = AC.compute_airfoil_y(WL, XS, 0.5, 1.0, -0.003)
    @test yu ≈ ref_cst(WU, XS, 0.5, 1.0, 0.003) atol = 1e-15
    @test yl ≈ ref_cst(WL, XS, 0.5, 1.0, -0.003) atol = 1e-15
    @test AC.compute_airfoil_y(WU, XS, 0.5, 0.5, 0.0) ≈ ref_cst(WU, XS, 0.5, 0.5, 0.0) atol = 1e-15

    # frozen values (2026-12-10)
    @test yu ≈ [0.0, 0.017007461337342, 0.05254801164082553, 0.07695405954018442,
                0.07132679464217158, 0.034694975254171034, 0.003] atol = 1e-14
    @test yl ≈ [0.0, -0.01665475518, -0.043423347996184164, -0.04937782811966722,
                -0.04039087296526012, -0.017183092612846607, -0.003] atol = 1e-14

    # LE at the origin; dz is the half thickness of the trailing edge, ±dz per side
    @test yu[1] == 0 && yl[1] == 0
    @test yu[end] ≈ 0.003 && yl[end] ≈ -0.003

    # the same values through CSTGeometry, side by side (both surfaces from the LE)
    cstg = CSTGeometry(cstw = CSTweights(WU, WL), dz = 0.003)
    ap = airfoil_from_cst(cstg, XS, XS)
    @test ap.yu ≈ yu atol = 1e-15
    @test ap.yl ≈ yl atol = 1e-15
    @test !is_sharp(ap) && trailing_edge(ap) == [(1.0, 0.003), (1.0, -0.003)]
end

@testset "CST design" begin
    wl = [-0.17, -0.10, -0.12, -0.05, -0.08, -0.06]
    cstg = CSTGeometry(cstw = CSTweights(WU, wl))
    d = AirfoilCSTDesign(cstg, 40)
    @test d isa AirfoilDesign
    ap = d.ap
    # 41 contour points on a cosine grid: 21 per surface, both from the LE (x = 0) to the TE (x = 1)
    @test length(ap.xu) == length(ap.xl) == 21
    @test leading_edge(ap) == (0.0, 0.0) && ap.xu[end] == ap.xl[end] == 1
    @test is_sharp(ap)
    @test_throws ArgumentError airfoil_from_cst(cstg, 41)

    w0 = get_DesignParameters(d)
    @test w0 == [WU; wl]
    @test length(w0) == 12

    # the baseline parameters reproduce the baseline points
    d0 = create_AirfoilDesign(d, w0)
    @test d0.ap.xu == ap.xu && d0.ap.xl == ap.xl
    @test d0.ap.yu ≈ ap.yu atol = 1e-15
    @test d0.ap.yl ≈ ap.yl atol = 1e-15

    # y is linear in the weights: ∂y/∂wᵢ = C(x)·Bᵢ(x) on the side of wᵢ, 0 on the other
    δ = 1e-3
    C(x) = sqrt(x) * (1 - x)
    for i in (1, 3, 6, 7, 12)
        w = copy(w0)
        w[i] += δ
        di = create_AirfoilDesign(d, w)
        @test di.ap.xu == ap.xu && di.ap.xl == ap.xl
        if i <= 6
            @test di.ap.yu - ap.yu ≈ δ .* C.(ap.xu) .* bernstein.(5, i - 1, ap.xu) atol = 1e-15
            @test di.ap.yl == ap.yl
        else
            @test di.ap.yl - ap.yl ≈ δ .* C.(ap.xl) .* bernstein.(5, i - 7, ap.xl) atol = 1e-15
            @test di.ap.yu == ap.yu
        end
        @test get_DesignParameters(di) == w

        # on a cosine-grid design, perturbing equals rebuilding with the shifted weights
        dp = perturb_DesignParameter(d, i, δ)
        @test dp.ap.xu == di.ap.xu && dp.ap.xl == di.ap.xl
        @test dp.ap.yu ≈ di.ap.yu atol = 1e-15
        @test dp.ap.yl ≈ di.ap.yl atol = 1e-15
    end
end

@testset "circle" begin
    @test circle([0.0, 0.25, 0.5, 1.0]) ≈ [0.0, sqrt(3) / 4, 0.5, 0.0]
    @test circle([1.0]; diameter = 2.0) ≈ [1.0]
    x = collect(range(0, 2, length = 21))
    @test (x .- 1) .^ 2 .+ circle(x; diameter = 2.0) .^ 2 ≈ ones(21)
end
