using AirfoilTools
using LinearAlgebra
using Test

const DATA = joinpath(@__DIR__, "..", "examples")

@testset "AirfoilTools.jl" begin
    @testset "AirfoilCore" include("test_core.jl")
    @testset "AirfoilCST" include("test_cst.jl")
    @testset "AirfoilRBF" include("test_rbf.jl")
end
