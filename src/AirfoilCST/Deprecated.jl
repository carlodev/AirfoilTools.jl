# Deprecated: the v1 CST types, kept one release (VMSAdjoint uses them). Use CSTDesign.

# CSTweights(wu, wl): the weights of the two surfaces. CSTweights(n, f): n weights f on top, -f at the bottom.
struct CSTweights <: DesignParameters
    wu::Vector{Float64}
    wl::Vector{Float64}
end

function CSTweights(n::Integer, f::Real)
    Base.depwarn("`CSTweights(n, f)` is deprecated, use `[fill(f, n); fill(-f, n)]` instead.", :CSTweights)
    return CSTweights(fill(f, n), fill(-f, n))
end

Base.vcat(c::CSTweights) = [c.wu; c.wl]

# CSTGeometry(; cstw, dz, N1, N2): the weights and the class exponents
Base.@kwdef struct CSTGeometry
    cstw::CSTweights
    dz::Float64 = 0.0
    N1::Float64 = 0.5
    N2::Float64 = 1.0
end

function CSTDesign(g::CSTGeometry, N::Integer)
    Base.depwarn("`AirfoilCSTDesign(CSTGeometry(cstw = CSTweights(wu, wl), dz, N1, N2), N)` is deprecated, " *
                 "use `CSTDesign(wu, wl, N; dz, N1, N2)` instead.", :CSTDesign)
    return CSTDesign(g.cstw.wu, g.cstw.wl, N; g.dz, g.N1, g.N2)
end

Base.@deprecate_binding AirfoilCSTDesign CSTDesign
