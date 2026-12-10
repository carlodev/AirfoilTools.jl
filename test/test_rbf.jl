# Characterization tests: behaviour that the integration phases must keep.
#
# `ref_morph` is an exact solve. Today the morph uses `gmres`, which stops early on the
# rank-deficient matrix (duplicate LE/TE nodes): on the airfoil below it is off by 2.4e-6
# for a 0.01 displacement. Hence `MORPH_ATOL`; phase 4 (direct solve, no duplicate
# nodes) must tighten it to 1e-12.
const MORPH_ATOL = 1e-5

const AR = AirfoilTools.AirfoilRBF

wendland_c2(r) = r >= 1 ? 0.0 : (1 - r)^4 * (4r + 1)
wendland_c4(r) = r >= 1 ? 0.0 : (1 - r)^6 * (35 / 3 * r^2 + 6r + 1)

# Independent RBF interpolation of vertical displacements dy at the nodes b,
# evaluated at the points p: duplicate nodes are merged (they carry the same value).
function ref_morph(p, b, dy, φ, R)
    keep = [i for i in eachindex(b) if all(j -> norm(b[i] - b[j]) > 1e-12, 1:i-1)]
    b, dy = b[keep], dy[keep]
    α = [φ(norm(bi - bj) / R) for bi in b, bj in b] \ dy
    return [sum(φ(norm(q - b[k]) / R) * α[k] for k in eachindex(b)) for q in p]
end

@testset "kernels" begin
    for f in (RBF_CP0, RBF_CP2, RBF_CP4, RBF_CP6, RBF_CTPS0)
        @test f(0.0) == 1
        @test f(1.0) == 0
    end
    @test RBF_CP2(0.3) ≈ wendland_c2(0.3)
    @test RBF_CP4(0.3) ≈ wendland_c4(0.3)
    @test RBF_IQB(0.0) == 1 && RBF_GAUSS(0.0) == 1
    # compact support: zero beyond the radius
    f = RBFFunctionLocalSupport(RBF_CP4, 0.5)
    @test AR.fRBF([0.0, 0.25, 0.5, 0.75], f) ≈ [1.0, wendland_c4(0.5), 0.0, 0.0]
end

@testset "MorphRBF, one node on a line" begin
    grid = [[x, 0.0] for x in 0:0.1:1]
    move = [[0.5, 0.0]]
    fix = [[0.0, 0.0], [1.0, 0.0]]
    f = RBFFunctionLocalSupport(RBF_CP2, 1.0)
    m = MorphRBF(grid, move, fix, [[0.0, 0.1]], f)
    dy = getindex.(m, 2)

    @test getindex.(m, 1) == getindex.(grid, 1)           # vertical displacement only
    @test dy[6] ≈ 0.1 atol = 1e-12                        # the moved node
    @test abs(dy[1]) < 1e-12 && abs(dy[end]) < 1e-12      # the fixed nodes
    @test dy ≈ reverse(dy) atol = 1e-12                   # symmetric case
    @test dy ≈ ref_morph(grid, [move; fix], [0.1, 0, 0], wendland_c2, 1.0) atol = 1e-12
    # frozen values (2026-12-10)
    @test dy[2:5] ≈ [0.017709983193277316, 0.04181189915966386, 0.06803011764705884, 0.0902496806722689] atol = 1e-12

    m! = deepcopy(grid)
    MorphRBF!(m!, move, fix, [[0.0, 0.1]], f)
    @test m! ≈ m
end

@testset "RBF design on a CST airfoil" begin
    wu = [0.17, 0.20, 0.22, 0.18, 0.20, 0.15]
    wl = [-0.17, -0.10, -0.12, -0.05, -0.08, -0.06]
    ap = AirfoilCSTDesign(CSTGeometry(cstw = CSTweights(wu, wl)), 40).ap
    xc = [0.2, 0.5, 0.8]
    R = 0.5
    rbfg = RBFGeometry(ControlPoints(xc, xc), RBFFunctionLocalSupport(RBF_CP4, R))
    d = RBFDesign(rbfg, ap)
    @test d isa AirfoilDesign

    # the parameters are the surface y at the points nearest to the control x
    w0 = get_DesignParameters(d)
    @test length(w0) == 6
    @test w0[1:3] == [ap.yu[argmin(abs.(ap.xu .- x))] for x in xc]
    @test w0[4:6] == [ap.yl[argmin(abs.(ap.xl .- x))] for x in xc]

    d0 = create_AirfoilDesign(d, w0)
    @test d0.ap.xu == ap.xu && d0.ap.xl == ap.xl
    @test d0.ap.yu ≈ ap.yu atol = 1e-14
    @test d0.ap.yl ≈ ap.yl atol = 1e-14

    upper = [[x, y] for (x, y) in zip(ap.xu, ap.yu)]
    lower = [[x, y] for (x, y) in zip(ap.xl, ap.yl)]
    le_te = [[0.0, 0.0], [1.0, 0.0]]
    δ = 0.01
    for i in (2, 5)
        w = copy(w0)
        w[i] += i <= 3 ? δ : -δ
        di = create_AirfoilDesign(d, w)
        @test get_DesignParameters(di) ≈ w atol = 1e-15
        @test di.ap.xu == ap.xu && di.ap.xl == ap.xl
        # the morph of the moved side: every control point of that side is a node
        # (unmoved ones with zero displacement); the other side, the LE and the TE are fixed
        side, other, j = i <= 3 ? (upper, lower, i) : (lower, upper, i - 3)
        nodes = [[[x, w0[k]] for (k, x) in zip(i <= 3 ? (1:3) : (4:6), xc)]; other; le_te]
        dyc = zeros(length(nodes)); dyc[j] = w[i] - w0[i]
        ref = ref_morph(side, nodes, dyc, wendland_c4, R)
        if i <= 3
            @test di.ap.yu - ap.yu ≈ ref atol = MORPH_ATOL
            @test di.ap.yl == ap.yl
            @test leading_edge(di.ap) == leading_edge(ap)             # the LE stays exactly
            @test abs(di.ap.yu[end] - ap.yu[end]) < MORPH_ATOL     # TE
        else
            @test di.ap.yl - ap.yl ≈ ref atol = MORPH_ATOL
            @test di.ap.yu == ap.yu
            @test leading_edge(di.ap) == leading_edge(ap)             # the LE stays exactly
            @test abs(di.ap.yl[end] - ap.yl[end]) < MORPH_ATOL     # TE
        end

        # perturbing moves the control point by δ and leaves the other side alone
        dp = perturb_DesignParameter(d, i, w[i] - w0[i])
        @test get_DesignParameters(dp) ≈ w atol = 1e-15
        if i <= 3
            k = argmin(abs.(ap.xu .- xc[j]))
            @test dp.ap.yu[k] - ap.yu[k] ≈ δ atol = MORPH_ATOL
            @test dp.ap.yl == ap.yl
        else
            k = argmin(abs.(ap.xl .- xc[j]))
            @test dp.ap.yl[k] - ap.yl[k] ≈ -δ atol = MORPH_ATOL
            @test dp.ap.yu == ap.yu
        end
    end
end
