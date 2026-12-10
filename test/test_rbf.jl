using ForwardDiff

# `ref_morph` is an independent exact solve: the morph must match it to MORPH_ATOL
const MORPH_ATOL = 1e-12

const AR = AirfoilTools.AirfoilRBF

wendland_c2(r) = r >= 1 ? 0.0 : (1 - r)^4 * (4r + 1)
wendland_c4(r) = r >= 1 ? 0.0 : (1 - r)^6 * (35 / 3 * r^2 + 6r + 1)

# RBF interpolation of vertical displacements dy at the nodes b, evaluated at the points p
function ref_morph(p, b, dy, φ, R)
    α = [φ(norm(bi - bj) / R) for bi in b, bj in b] \ dy
    return [sum(φ(norm(q - b[k]) / R) * α[k] for k in eachindex(b)) for q in p]
end

@testset "kernels" begin
    for f in (RBF_CP0, RBF_CP2, RBF_CP4, RBF_CP6, RBF_CTPS0, RBF_CTPS1)
        @test f(0.0) == 1                                   # CTPS1 too: the limit of ξ² log ξ is 0
        @test abs(f(1.0)) < 1e-14
        @test f(0.3f0) isa Float32                          # the kernels keep the float type
    end
    @test RBF_CP2(0.3) ≈ wendland_c2(0.3)
    @test RBF_CP4(0.3) ≈ wendland_c4(0.3)
    @test RBF_IQB(0.0) == 1 && RBF_GAUSS(0.0) == 1
    # compact support: zero beyond the radius, of the same type
    f = RBFFunctionLocalSupport(RBF_CP4, 0.5)
    @test AR.fRBF([0.0, 0.25, 0.5, 0.75], f) ≈ [1.0, wendland_c4(0.5), 0.0, 0.0]
    @test AR.fRBF(0.75, 0.5, RBF_CP4) === 0.0
    @test f(0.25) == AR.fRBF(0.25, 0.5, RBF_CP4)            # callable
    @test AirfoilTools.support_radius(f) == 0.5
    @test AirfoilTools.support_radius(RBFFunctionGlobalSupport(RBF_GAUSS)) == Inf
    @test sprint(show, f) == "RBFFunctionLocalSupport(RBF_CP4, 0.5)"
    @test_throws ArgumentError RBFFunctionLocalSupport(RBF_CP4, 0)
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

    # the affine term reproduces a rigid translation (it needs nodes that are not collinear)
    tri = [[0.0, 0.0], [1.0, 0.0], [0.5, 0.3]]
    t = MorphRBF(grid, tri, [], fill([0.02, -0.03], 3), f; use_affine = true)
    @test t ≈ [p + [0.02, -0.03] for p in grid] atol = 1e-12
    @test_throws SingularException MorphRBF(grid, [move; fix], [], fill([0.02, -0.03], 3), f; use_affine = true)
    # duplicate nodes are an error, not a singular solve
    @test_throws ArgumentError MorphRBF(grid, move, [fix; [[0.5, 0.0]]], [[0.0, 0.1]], f)
end

const WU6 = [0.17, 0.20, 0.22, 0.18, 0.20, 0.15]
const WL6 = [-0.17, -0.10, -0.12, -0.05, -0.08, -0.06]

@testset "RBF design on a CST airfoil" begin
    ap = CSTDesign(WU6, WL6, 40).ap
    xc = [0.2, 0.5, 0.8]
    R = 0.5
    rbfg = RBFGeometry(ControlPoints(xc, xc), RBFFunctionLocalSupport(RBF_CP4, R))
    d = RBFDesign(rbfg, ap)
    @test d isa AirfoilDesign
    @test sprint(show, d) == "RBFDesign(3 + 3 control points, RBFFunctionLocalSupport(RBF_CP4, 0.5), $(ap))"

    # the parameters are the surface y at the stations nearest to the control x
    iu = [argmin(abs.(ap.xu .- x)) for x in xc]
    il = [argmin(abs.(ap.xl .- x)) for x in xc]
    w0 = design_parameters(d)
    @test w0 == [ap.yu[iu]; ap.yl[il]]
    @test w0 == collect(d.cy) && d.cy[2] == w0[2] && d.cy[5] == w0[5]
    @test parameter_side.(Ref(d), 1:6) == [:top, :top, :top, :bottom, :bottom, :bottom]

    d0 = with_design_parameters(d, w0)
    @test d0.ap == ap

    upper = [[x, y] for (x, y) in zip(ap.xu, ap.yu)]
    lower = [[x, y] for (x, y) in zip(ap.xl, ap.yl)]
    δ = 0.01
    for i in (2, 5)
        w = copy(w0)
        w[i] += i <= 3 ? δ : -δ
        di = @inferred with_design_parameters(d, w)
        @test design_parameters(di) == w
        @test di.ap.xu == ap.xu && di.ap.xl == ap.xl
        # the morph of the moved side: every control station of that side is a node (the unmoved ones with zero
        # displacement); the other side (with the LE and the sharp TE) is fixed
        side, other, ic, j = i <= 3 ? (upper, lower, iu, i) : (lower, upper, il, i - 3)
        nodes = [side[ic]; other]
        dyc = zeros(length(nodes)); dyc[j] = w[i] - w0[i]
        ref = ref_morph(side, nodes, dyc, wendland_c4, R)
        (moved, base, fixed) = i <= 3 ? (di.ap.yu, ap.yu, di.ap.yl == ap.yl) : (di.ap.yl, ap.yl, di.ap.yu == ap.yu)
        @test moved - base ≈ ref atol = MORPH_ATOL
        @test fixed
        @test moved[ic[j]] == w[i]                                # the control station moves by exactly δ
        @test leading_edge(di.ap) == leading_edge(ap)             # the LE and the TE stay, exactly
        @test trailing_edge(di.ap) == trailing_edge(ap)
    end

    # linear in w, so ForwardDiff gives the surface velocities
    J = ForwardDiff.jacobian(w -> (a = airfoil_points(with_design_parameters(d, w)); [a.yu; a.yl]), w0)
    n = length(ap.xu)
    @test J[1:n, 1:3] ≈ [surface_velocity(d, i, :top)(x) for x in ap.xu, i in 1:3] atol = 1e-14
    @test J[n+1:end, 4:6] ≈ [surface_velocity(d, i, :bottom)(x) for x in ap.xl, i in 4:6] atol = 1e-14
    @test iszero(J[1:n, 4:6]) && iszero(J[n+1:end, 1:3])

    # bounds, VMSAdjoint's rule
    lb, ub = default_bounds(d)
    @test lb == [0.005, -0.005, -0.005, -0.5, -0.5, -0.5]
    @test ub == [0.5, 0.5, 0.5, -0.005, 0.005, 0.005]
    @test all(lb .<= w0 .<= ub)

    # errors
    @test_throws DimensionMismatch with_design_parameters(d, w0[1:5])
    @test_throws ArgumentError RBFDesign(RBFGeometry(ControlPoints([0.0, 0.5], xc), rbfg.RBFfun), ap)  # the LE
    @test_throws ArgumentError RBFDesign(RBFGeometry(ControlPoints(xc, [0.5, 1.0]), rbfg.RBFfun), ap)  # the TE
    @test_throws ArgumentError RBFDesign(RBFGeometry(ControlPoints([0.5, 0.501], xc), rbfg.RBFfun), ap) # one station
    @test_throws BoundsError parameter_side(d, 7)
    @test_throws ArgumentError surface_velocity(d, 1, :upper)

    # deprecated
    w = w0 .+ 0.01
    @test (@test_deprecated RBFDesign(d, w)).ap == with_design_parameters(d, w).ap
end

@testset "RBF design: blunt TE, any frame, other element types" begin
    apb = CSTDesign(WU6, WL6[1:4], 60; dz = 0.0025).ap
    rbfg = RBFGeometry(ControlPoints([0.2, 0.5, 0.8], [0.3, 0.6]), RBFFunctionLocalSupport(RBF_CP2, 0.4))
    d = RBFDesign(rbfg, apb)
    w = design_parameters(d) .+ 0.01 .* sin.(1:5)
    a = with_design_parameters(d, w).ap
    @test trailing_edge(a) == trailing_edge(apb)                  # both TE points stay
    @test leading_edge(a) == leading_edge(apb)

    # the design lives in the design frame: a moved, scaled and rotated baseline gives the same parameters and shapes
    F = DesignFrame((0.3, -0.2), 2.0, deg2rad(-10))
    dF = RBFDesign(rbfg, to_physical(F, apb))
    @test design_parameters(dF) ≈ design_parameters(d) atol = 1e-15
    @test design_frame(dF).chord ≈ 2
    aF = to_design(F, with_design_parameters(dF, w).ap)
    @test [aF.xu; aF.yu; aF.xl; aF.yl] ≈ [a.xu; a.yu; a.xl; a.yl] atol = 1e-14
    # the points that do not move stay exactly, in any frame
    wu = [w[1:3]; design_parameters(dF)[4:5]]
    pF, pu = dF.ap, with_design_parameters(dF, wu).ap
    @test pu.xl == pF.xl && pu.yl == pF.yl
    @test trailing_edge(pu) == trailing_edge(pF) && leading_edge(pu) == leading_edge(pF)
    @test with_design_parameters(dF, design_parameters(dF)).ap == pF

    # Float32 and BigFloat points
    for T in (Float32, BigFloat)
        dT = RBFDesign(rbfg, AirfoilPoints(T.(apb.xu), T.(apb.yu), T.(apb.xl), T.(apb.yl)))
        aT = with_design_parameters(dT, T.(w)).ap
        @test aT isa AirfoilPoints{T}
        @test aT.yu ≈ a.yu atol = 10eps(Float32)
    end
end
