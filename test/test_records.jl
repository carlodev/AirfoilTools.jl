# Records: airfoils and designs as plain values, and back. test_conformance.jl checks the round trip of every design
# of the contract; here, the format, the errors and the kernels.

# A kernel outside AirfoilTools with the name of one of its kernels: a record must not confuse them
module OtherKernels
RBF_CP4(ξ) = (1 - ξ)^3
end

mykernel(ξ) = (1 - ξ)^4

# A design type outside AirfoilTools, with a record: the airfoil moved up by w[1]
struct LiftedDesign <: AirfoilDesign
    ap0::AirfoilPoints{Float64}
    w::Vector{Float64}
end
AirfoilTools.design_parameters(d::LiftedDesign) = copy(d.w)
AirfoilTools.with_design_parameters(d::LiftedDesign, w::AbstractVector{<:Real}) = LiftedDesign(d.ap0, w)
AirfoilTools.airfoil_points(d::LiftedDesign) =
    AirfoilPoints(d.ap0.xu, d.ap0.yu .+ d.w[1], d.ap0.xl, d.ap0.yl .+ d.w[1]; name = d.ap0.name)
AirfoilTools.design_record(d::LiftedDesign) =
    Dict{String,Any}("type" => "LiftedDesign", "format_version" => 1, "w" => copy(d.w),
                     "settings" => Dict{String,Any}("ap0" => airfoil_record(d.ap0)))
AirfoilTools.design_from_record(::Val{:LiftedDesign}, r::AbstractDict) =
    LiftedDesign(AirfoilPoints(r["settings"]["ap0"]), r["w"])

# A record as it may come back from a file: every vector a Vector{Any}
anyfy(r::AbstractDict) = Dict{String,Any}(k => anyfy(v) for (k, v) in r)
anyfy(v::AbstractVector) = Any[v...]
anyfy(x) = x

naca = AirfoilPoints(naca4("2412"; n = 40)...; name = "NACA 2412")
n6422 = AirfoilPoints(read_airfoil(joinpath(DATA, "NACA6422.csv"))...)

@testset "airfoil records" begin
    for ap in (naca, n6422, to_physical(DesignFrame((0.3, -0.2), 2.0, deg2rad(-10)), naca))
        r = airfoil_record(ap)
        @test isplain(r)
        @test sort!(collect(keys(r))) == ["name", "xl", "xu", "yl", "yu"]
        @test AirfoilPoints(r) == ap                      # names included
        @test AirfoilPoints(anyfy(r)) == ap
    end
    r = airfoil_record(naca)
    r["xu"][2] = 99                                        # a copy: the airfoil does not change
    @test naca.xu[2] != 99
    r = airfoil_record(naca)
    delete!(r, "name")
    @test airfoil_name(AirfoilPoints(r)) == ""             # the name is optional
    @test AirfoilPoints(airfoil_record(AirfoilPoints(Float32.(naca.xu), Float32.(naca.yu), Float32.(naca.xl),
                                                     Float32.(naca.yl)))) isa AirfoilPoints{Float64}
    delete!(r, "yl")
    @test_throws ArgumentError AirfoilPoints(r)            # a missing key
    r = airfoil_record(naca)
    r["xu"] = ["a", "b", "c"]
    @test_throws ArgumentError AirfoilPoints(r)            # not numbers
end

@testset "design records" begin
    rbfg(f) = RBFGeometry(ControlPoints([0.1, 0.3, 0.5, 0.7, 0.9], [0.15, 0.4, 0.75]), f)
    designs = [
        CSTDesign([0.17, 0.2, 0.22], [-0.17, -0.1], 40; dz = 0.002, N1 = 0.5, N2 = 1, name = "cst"),
        HicksHenneDesign(naca, [0.2, 0.5], [0.3]; t = 4),
        RBFDesign(rbfg(RBFFunctionLocalSupport(RBF_CTPS1, 0.4)), naca),
        RBFDesign(rbfg(RBFFunctionGlobalSupport(RBF_GAUSS)), naca),        # global support
        RBFDesign(rbfg(RBFFunctionGlobalSupport(RBF_IQB)), n6422),
    ]
    for d in designs
        test_record(d)
        w = design_parameters(d) .+ 0.002 .* cos.(eachindex(design_parameters(d)))
        d1 = with_design_parameters(d, w)
        test_record(d1)
        # a record that went through a file, as Vector{Any}
        @test airfoil_points(design_from_record(anyfy(design_record(d1)))) == airfoil_points(d1)
        # the record is a copy: changing it does not change the design
        r = design_record(d1)
        r["w"][1] += 1
        @test design_parameters(d1) == w
    end

    # the settings of each type
    c = design_record(designs[1])["settings"]
    @test (c["nu"], c["nl"], c["dz"], c["N1"], c["N2"], c["name"]) == (3, 2, 0.002, 0.5, 1.0, "cst")
    @test c["xu"] == airfoil_points(designs[1]).xu
    h = design_record(designs[2])["settings"]
    @test (h["h_top"], h["h_bottom"], h["t"]) == ([0.2, 0.5], [0.3], 4.0)
    @test AirfoilPoints(h["ap0"]) == naca
    s = design_record(designs[3])["settings"]
    @test (s["kernel"], s["support_radius"]) == ("RBF_CTPS1", 0.4)
    @test (s["cu"], s["cl"]) == ([0.1, 0.3, 0.5, 0.7, 0.9], [0.15, 0.4, 0.75])
    @test design_record(designs[4])["settings"]["support_radius"] == Inf
    @test design_from_record(design_record(designs[4])).rbfg.RBFfun isa RBFFunctionGlobalSupport

    # the baseline of an RBF design is recorded, not its current points
    d1 = with_design_parameters(designs[3], design_parameters(designs[3]) .+ 0.01)
    @test AirfoilPoints(design_record(d1)["settings"]["ap0"]) == naca
end

@testset "kernels outside AirfoilTools" begin
    xc = ControlPoints([0.2, 0.5, 0.8], [0.3, 0.7])
    for (f, name) in [(RBFFunctionLocalSupport(mykernel, 0.5), "Main.mykernel"),
                      (RBFFunctionLocalSupport(OtherKernels.RBF_CP4, 0.5), "Main.OtherKernels.RBF_CP4"),
                      (RBFFunctionGlobalSupport(r -> 1 / (1 + 2r^2)), nothing)]
        d = RBFDesign(RBFGeometry(xc, f), naca)
        r = design_record(d)                                 # recorded by name, with its module
        @test isplain(r)
        name === nothing || @test r["settings"]["kernel"] == name
        @test startswith(r["settings"]["kernel"], "Main.")
        err = try design_from_record(r); nothing catch e; e end
        @test err isa ArgumentError && occursin(r["settings"]["kernel"], err.msg)
    end
end

@testset "bad records" begin
    d = CSTDesign([0.17, 0.2, 0.22], [-0.17, -0.1], 40)
    msg(r) = (try design_from_record(r); "" catch e; e isa ArgumentError ? e.msg : "not an ArgumentError" end)

    r = design_record(d); r["type"] = "BezierDesign"
    @test occursin("unknown design type \"BezierDesign\"", msg(r))
    r = design_record(d); r["format_version"] = 2
    @test occursin("newer", msg(r))
    r = design_record(d); r["format_version"] = 0
    @test occursin("versions 1 to 1", msg(r))
    r = design_record(d); delete!(r, "settings")
    @test occursin("no key \"settings\"", msg(r))
    r = design_record(d); delete!(r["settings"], "dz")
    @test occursin("no key \"dz\"", msg(r))
    r = design_record(d); r["settings"]["nu"] = 3.0
    @test occursin("\"nu\"", msg(r))
    r = design_record(d); r["settings"]["nu"] = 4
    @test occursin("4 + 2 weights", msg(r))
    r = design_record(d); r["format_version"] = "1"
    @test occursin("\"format_version\"", msg(r))
    r = design_record(HicksHenneDesign(naca, 3)); pop!(r["w"])
    @test_throws DimensionMismatch design_from_record(r)
end

@testset "a design type outside AirfoilTools" begin
    d = LiftedDesign(naca, [0.01])
    r = design_record(d)
    @test isplain(r)
    e = design_from_record(r)
    @test e isa LiftedDesign && airfoil_points(e) == airfoil_points(d)
end
