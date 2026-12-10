using AirfoilTools
using LinearAlgebra
using Test

const DATA = joinpath(@__DIR__, "data")

@testset "AirfoilTools.jl" begin
    @testset "AirfoilPoints" include("test_points.jl")
    @testset "Airfoil files" include("test_io.jl")
    @testset "AirfoilCST" include("test_cst.jl")
    @testset "AirfoilRBF" include("test_rbf.jl")
    @testset "AirfoilHH" include("test_hh.jl")
    @testset "Thickness and camber" include("test_geometry.jl")
    @testset "Design interface" include("test_conformance.jl")
end
