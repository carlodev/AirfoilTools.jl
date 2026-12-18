using AirfoilTools
using LinearAlgebra
using Test

const DATA = joinpath(@__DIR__, "data")

# whether a record holds plain values only: Int, Float64, String, arrays of them, Dict{String,Any} of these
isplain(::Union{Int,Float64,String}) = true
isplain(::Array{<:Union{Int,Float64,String}}) = true
isplain(r::Dict{String,Any}) = all(isplain, values(r))
isplain(_) = false

@testset "AirfoilTools.jl" begin
    @testset "AirfoilPoints" include("test_points.jl")
    @testset "Airfoil files" include("test_io.jl")
    @testset "AirfoilCST" include("test_cst.jl")
    @testset "AirfoilRBF" include("test_rbf.jl")
    @testset "AirfoilHH" include("test_hh.jl")
    @testset "Thickness and camber" include("test_geometry.jl")
    @testset "Design interface" include("test_conformance.jl")
    @testset "Records" include("test_records.jl")
end
