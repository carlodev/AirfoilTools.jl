# AirfoilPoints: the contract other packages rely on (upper/lower split at the LE), contour features, design frame.
# The file tests are ported from AirfoilGmsh (test/test_airfoil.jl); AirfoilGmsh gives the same TE and points.

using AirfoilTools: is_clockwise

const FILES = ("sd7003s", "NACA6422", "n0012", "E387", "c141a", "e1098", "n0009sm", "DU89")
file_points(name) = AirfoilPoints(read_airfoil(joinpath(DATA, "$name.csv"))...; name)

# a blunt airfoil from its two surfaces: LE at the origin, base from (1, 0.01) to (1, -0.01)
blunt_surfaces() = ([0.0, 0.1, 0.5, 1.0], [0.0, 0.05, 0.06, 0.01], [0.0, 0.1, 0.5, 1.0], [0.0, -0.04, -0.03, -0.01])

@testset "constructor from the two surfaces" begin
    xu, yu, xl, yl = blunt_surfaces()
    ap = AirfoilPoints(xu, yu, xl, yl; name = "blunt")
    @test ap isa AirfoilPoints{Float64}
    @test (ap.xu, ap.yu, ap.xl, ap.yl, ap.name) == (xu, yu, xl, yl, "blunt")
    # the vectors are copied
    xu[2] = 0.2
    @test ap.xu[2] == 0.1
    # integer input is converted to floating point
    @test AirfoilPoints([0, 1, 2], [0, 1, 0], [0, 1, 2], [0, -1, 0]) isa AirfoilPoints{Float64}
    # the invariants
    xu, yu, xl, yl = blunt_surfaces()
    @test_throws ArgumentError AirfoilPoints(xu, yu .+ 0.001, xl, yl)          # not the same LE
    @test_throws ArgumentError AirfoilPoints(xu[[1, 4]], yu[[1, 4]], xl, yl)   # fewer than 3 points
    @test_throws DimensionMismatch AirfoilPoints(xu, yu[1:3], xl, yl)
    @test_throws DimensionMismatch AirfoilPoints(xu, yu, xl, yl[1:3])
end

@testset "accessors" begin
    ap = AirfoilPoints(blunt_surfaces()...; name = "blunt")
    @test leading_edge(ap) == (0.0, 0.0)
    @test trailing_edge(ap) == [(1.0, 0.01), (1.0, -0.01)]
    @test te_midpoint(ap) == (1.0, 0.0)
    @test chord(ap) == 1.0
    @test !is_sharp(ap) && is_sharp(ap; rtol = 0.05)
    @test airfoil_name(ap) == "blunt"
    @test surface(ap, :top) == (ap.xu, ap.yu)
    @test surface(ap, :bottom) == (ap.xl, ap.yl)
    @test_throws ArgumentError surface(ap, :upper)
    x, y, i_le = selig(ap)
    @test x == [1.0, 0.5, 0.1, 0.0, 0.1, 0.5, 1.0]
    @test y == [0.01, 0.06, 0.05, 0.0, -0.04, -0.03, -0.01]
    @test i_le == 4
    # sharp: the TE closes the Selig contour
    s = AirfoilPoints(naca4("0012"; n = 20)...)
    @test is_sharp(s) && trailing_edge(s) == [(s.xu[end], s.yu[end])]
    xs, ys, _ = selig(s)
    @test (xs[1], ys[1]) == (xs[end], ys[end])
    # equality, hashing, isapprox, display
    @test AirfoilPoints(blunt_surfaces()...; name = "blunt") == ap
    @test hash(AirfoilPoints(blunt_surfaces()...; name = "blunt")) == hash(ap)
    @test AirfoilPoints(blunt_surfaces()...) != ap                       # the name differs
    xu, yu, xl, yl = blunt_surfaces()
    @test AirfoilPoints(xu, yu .+ [0, 1e-14, 0, 0], xl, yl) ≈ ap
    @test !(AirfoilPoints(xu, yu .+ [0, 1e-3, 0, 0], xl, yl) ≈ ap)
    @test !(s ≈ ap)                                                      # different sizes
    @test sprint(show, ap) == "AirfoilPoints{Float64}(\"blunt\", 4 upper + 4 lower points, blunt TE)"
end

@testset "sharp and blunt trailing edges (files)" begin
    a = file_points("sd7003s")
    @test is_sharp(a) && trailing_edge(a) == [(1.0, 0.0)]
    @test airfoil_name(a) == "sd7003s"
    b = file_points("NACA6422")
    @test !is_sharp(b) && trailing_edge(b) == [(1.000453, 0.002265), (0.999547, -0.002265)]   # the closing point (1, 0) is dropped
    # n0012.csv has a trailing-edge gap of 0.25 % of the chord: below 0.5 % it is closed (sharp)
    c = file_points("n0012")
    @test is_sharp(c) && trailing_edge(c) == [(1.0, 0.00126)]
    # unless closing_tol is smaller
    c0 = AirfoilPoints(read_airfoil(joinpath(DATA, "n0012.csv"))...; closing_tol = 0)
    @test !is_sharp(c0) && trailing_edge(c0) == [(1.0, 0.00126), (1.0, -0.00126)]
    for name in FILES
        ap = file_points(name)
        x, y = read_airfoil(joinpath(DATA, "$name.csv"))
        n = length(x) - (hypot(x[end] - x[1], y[end] - y[1]) < 5e-3)    # without the closing point
        @test length(ap.xu) + length(ap.xl) == n + 1 + is_sharp(ap)      # the LE (and a sharp TE) on both surfaces
        @test Set(zip([ap.xu; ap.xl], [ap.yu; ap.yl])) == Set(zip(x[1:n], y[1:n]))
        @test 0.98 < chord(ap) < 1.01
        @test all(<(0.01), ap.xu[1:2]) && ap.xl[2] < 0.01                 # the LE is at the nose
        @test minimum(ap.yu[2:end-1]) > maximum(ap.yl[2:end-1]) - 0.1     # upper above lower
        @test sum(ap.yu) / length(ap.yu) > sum(ap.yl) / length(ap.yl)
    end
end

@testset "n0012: points of the file (characterization)" begin
    ap = file_points("n0012")
    # NACA0012 is symmetric: the upper surface is above the chord, the lower below (but the TE point)
    @test all(>=(0), ap.yu) && all(<=(0), ap.yl[1:end-1])
    @test maximum(ap.yu) ≈ 0.06 atol = 1e-3
    @test minimum(ap.yl) ≈ -0.06 atol = 1e-3
    @test leading_edge(ap) == (0.0, 0.0)
    # the deprecated reader gives the same airfoil (without a name)
    @test (@test_deprecated get_airfoil_coordinates(joinpath(DATA, "n0012.csv"))) ==
          AirfoilPoints(read_airfoil(joinpath(DATA, "n0012.csv"))...)
end

mktempdir() do dir
    @testset "orientation" begin
        x, y = read_airfoil(joinpath(DATA, "sd7003s.csv"))
        ref = AirfoilPoints(x, y)
        @test !is_clockwise(x, y) && is_clockwise(reverse(x), reverse(y))
        @test is_clockwise([reverse(x) reverse(y)])
        # clockwise points are reversed: ending at the trailing edge
        @test AirfoilPoints(reverse(x), reverse(y)) == ref
        # or starting there, along the lower surface first
        k = [1; length(x):-1:2]
        @test AirfoilPoints(x[k], y[k]) == ref
        # a closed outline, both ways round
        xn, yn = naca4("2412"; n = 40)
        a = AirfoilPoints(xn, yn)
        @test AirfoilPoints(reverse(xn), reverse(yn)) == a
        @test is_sharp(a) && a.xu[end] == 1 && a.yu[2] > 0
        # blunt, both ways round (NACA6422 also has a closing point)
        xb, yb = read_airfoil(joinpath(DATA, "NACA6422.csv"))
        @test AirfoilPoints(reverse(xb), reverse(yb)) == AirfoilPoints(xb, yb)
        # the outline must start (or end) at the trailing edge
        k = circshift(1:length(x), 10)
        @test_throws ArgumentError AirfoilPoints(x[k], y[k])
        @test_throws ArgumentError AirfoilPoints(x[1:4], y[1:4])             # too few points
        @test_throws DimensionMismatch AirfoilPoints(x, y[1:end-1])
    end
end

@testset "selig round trip" begin
    for ap in (file_points.(FILES)..., AirfoilPoints(naca4("2412")...; name = "NACA 2412"))
        x, y, i_le = selig(ap)
        # NACA6422's blunt base is thinner than closing_tol (0.5 % of the chord)
        closing_tol = airfoil_name(ap) == "NACA6422" ? 0 : 5e-3
        @test AirfoilPoints(x, y; name = airfoil_name(ap), closing_tol) == ap
        @test (x[i_le], y[i_le]) == leading_edge(ap)
    end
    blunt = AirfoilPoints(blunt_surfaces()...; name = "blunt")      # base 2 % of the chord
    @test AirfoilPoints(selig(blunt)[1:2]...; name = "blunt") == blunt
    # a blunt TE thinner than closing_tol needs closing_tol = 0
    thin = AirfoilPoints(blunt_surfaces()[1], [0.0, 0.05, 0.06, 0.001], blunt_surfaces()[3], [0.0, -0.04, -0.03, -0.001])
    @test AirfoilPoints(selig(thin)[1:2]...; closing_tol = 0) == thin
end

@testset "leading edge, also rotated" begin
    # NACA0012: the LE is the point (0, 0), in the middle of the contour
    x, y = naca4("0012"; n = 50)
    ap = AirfoilPoints(x, y)
    @test leading_edge(ap) == (0.0, 0.0) && length(ap.xu) == length(ap.xl) == 51
    # NACA2412: the point farthest from the TE, next to the nominal LE (0, 0) of the camber line
    x2, y2 = naca4("2412")
    ap2 = AirfoilPoints(x2, y2)
    _, _, i2 = selig(ap2)
    d(i) = hypot(x2[i] - 1, y2[i])
    @test d(i2) == maximum(d, eachindex(x2))
    @test i2 == 100 && hypot(leading_edge(ap2)...) < 5e-3
    # a blunt airfoil: here the LE is the point of minimum x
    xb, yb = read_airfoil(joinpath(DATA, "NACA6422.csv"))
    apb = AirfoilPoints(xb, yb)
    @test leading_edge(apb) == (xb[argmin(xb)], yb[argmin(xb)])
    # rotated by ±10°, scaled and moved: the same points split in the same way
    for (xs, ys, a) in ((x, y, ap), (x2, y2, ap2), (xb, yb, apb)), deg in (10, -10)
        xr, yr = rotate(xs, ys, deg2rad(deg))
        r = AirfoilPoints(3 .* xr .+ 1, 3 .* yr .- 2)
        @test length(r.xu) == length(a.xu) && length(r.xl) == length(a.xl)
        @test is_sharp(r) == is_sharp(a)
        @test to_design(DesignFrame(r), r) ≈ to_design(DesignFrame(a), a) atol = 1e-12
    end
    # the LE can be given (its index in x, y)
    @test leading_edge(AirfoilPoints(x, y; i_le = 50)) == (x[50], y[50])
    @test_throws ArgumentError AirfoilPoints(x, y; i_le = 2)                  # 2 upper points only
    @test_throws ArgumentError AirfoilPoints(x, y; i_le = length(x))          # the dropped closing point
end

@testset "rotate" begin
    @test collect(rotate((1.0, 0.0), π / 2)) ≈ [0.0, 1.0] atol = 1e-15
    @test rotate([1.0, 0.0], π / 2) ≈ [0.0, 1.0] atol = 1e-15
    @test_throws DimensionMismatch rotate([1.0, 0.0, 0.0], 1.0)
    xr, yr = rotate([1.0, 0.0], [0.0, 1.0], π)
    @test xr ≈ [-1.0, 0.0] atol = 1e-15
    @test yr ≈ [0.0, -1.0] atol = 1e-15
    # VMSAdjoint's rotate_points(v, AoA): clockwise, in degrees
    aoa = 7.0
    va(x, y) = [x * cosd(aoa) + y * sind(aoa), -x * sind(aoa) + y * cosd(aoa)]
    for p in ((0.3, 0.1), (1.0, -0.2))
        @test collect(rotate(p, -deg2rad(aoa))) ≈ va(p...)
    end
    ap = AirfoilPoints(blunt_surfaces()...; name = "blunt")
    r = rotate(ap, 0.3)
    @test r.xu[1] == r.xl[1] && r.yu[1] == r.yl[1] && airfoil_name(r) == "blunt"
    @test rotate(r, -0.3) ≈ ap atol = 1e-15
end

@testset "design frame" begin
    ap = AirfoilPoints(naca4("2412"; n = 40)...)
    f0 = DesignFrame(ap)
    @test f0.le == leading_edge(ap) && f0.chord ≈ chord(ap) && abs(f0.angle) < 1e-3
    # an airfoil at 2 chords, pitched nose up by 8°, moved
    aoa = 8.0
    phys = rotate(ap, -deg2rad(aoa))
    phys = AirfoilPoints(2 .* phys.xu .+ 5, 2 .* phys.yu .- 1, 2 .* phys.xl .+ 5, 2 .* phys.yl .- 1)
    f = DesignFrame(phys)
    @test f.chord ≈ 2 * chord(ap) && f.angle ≈ f0.angle - deg2rad(aoa)
    d = to_design(f, phys)
    @test leading_edge(d) == (0.0, 0.0)
    @test te_midpoint(d)[1] ≈ 1 && abs(te_midpoint(d)[2]) < 1e-14
    @test d ≈ to_design(f0, ap) atol = 1e-13
    @test to_physical(f, d) ≈ phys atol = 1e-13
    # points: tuples, 2-vectors and coordinate vectors
    p = (5.7, -0.9)
    @test collect(to_physical(f, to_design(f, p))) ≈ collect(p)
    @test to_design(f, collect(p)) ≈ collect(to_design(f, p))
    xd, yd = to_design(f, [p[1], 6.0], [p[2], -1.0])
    @test (xd[1], yd[1]) == to_design(f, p)
    @test_throws DimensionMismatch to_design(f, [1.0, 2.0, 3.0])
    # displacement vectors are rotated and scaled, not moved
    v = (0.0, 0.02)
    vd = to_design(f, v; vector = true)
    @test hypot(vd...) ≈ 0.01
    @test collect(to_physical(f, vd; vector = true)) ≈ collect(v) atol = 1e-15
    @test collect(to_design(f, (f.le[1] + v[1], f.le[2] + v[2]))) ≈ collect(vd) atol = 1e-14
    @test_throws ArgumentError DesignFrame((0.0, 0.0), 0.0, 0.0)
end

@testset "generic element type" begin
    x, y = naca4("2412"; n = 20)
    ap = AirfoilPoints(big.(x), big.(y))
    @test ap isa AirfoilPoints{BigFloat}
    @test ap == AirfoilPoints(big.(x), big.(y)) && length(ap.xu) == 21
    @test chord(ap) isa BigFloat && is_sharp(ap)
    f = DesignFrame(ap)
    @test f isa DesignFrame{BigFloat}
    @test to_design(f, ap) isa AirfoilPoints{BigFloat}
    @test rotate(ap, big(0.1)) isa AirfoilPoints{BigFloat}
    @test AirfoilPoints(Float32.(x), Float32.(y)) isa AirfoilPoints{Float32}
end

@testset "airfoil record" begin
    naca = AirfoilPoints(naca4("2412"; n = 40)...; name = "NACA 2412")
    n6422 = AirfoilPoints(read_airfoil(joinpath(DATA, "NACA6422.csv"))...)
    for ap in (naca, n6422, to_physical(DesignFrame((0.3, -0.2), 2.0, deg2rad(-10)), naca),
               airfoil_points(with_design_parameters(HicksHenneDesign(naca, 3), [0.01, 0, 0, 0, -0.01, 0])))
        r = airfoil_record(ap)
        @test r isa Dict{String,Any} && sort!(collect(keys(r))) == ["name", "xl", "xu", "yl", "yu"]
        @test all(r[k] isa Vector{Float64} for k in ("xu", "yu", "xl", "yl")) && r["name"] isa String
        @test AirfoilPoints(r) == ap                                   # the same points and name
        @test AirfoilPoints(Dict{String,Any}(k => (v isa Vector ? Any[v...] : v) for (k, v) in r)) == ap
    end
    r = airfoil_record(naca)
    r["xu"][2] = 99                                                    # a copy
    @test naca.xu[2] != 99
    r = airfoil_record(naca)
    delete!(r, "name")
    @test airfoil_name(AirfoilPoints(r)) == ""                         # the name is optional
    delete!(r, "yl")
    @test_throws ArgumentError AirfoilPoints(r)
    @test AirfoilPoints(airfoil_record(AirfoilPoints(Float32.(naca.xu), Float32.(naca.yu), Float32.(naca.xl),
                                                     Float32.(naca.yl)))) isa AirfoilPoints{Float64}
end
