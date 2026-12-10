# Kernels: the radial basis functions of de Boer et al. (2007), with their names

"""
    RBFFunction

A radial basis function `φ(r)` of the distance `r`: [`RBFFunctionLocalSupport`](@ref) or
[`RBFFunctionGlobalSupport`](@ref). It is callable: `f(r)`.
"""
abstract type RBFFunction end

"""
    RBFFunctionGlobalSupport(fun)

The kernel `fun(r)` of the distance `r`, with global support: [`RBF_IQB`](@ref), [`RBF_GAUSS`](@ref).
"""
struct RBFFunctionGlobalSupport{F} <: RBFFunction
    fun::F
end

"""
    RBFFunctionLocalSupport(fun, support_radius)

The kernel `fun(r / R)` of the distance `r`, with compact support: 0 from `r = R`, the support radius. `fun` is one
of [`RBF_CP0`](@ref), [`RBF_CP2`](@ref), [`RBF_CP4`](@ref), [`RBF_CP6`](@ref), [`RBF_CTPS0`](@ref),
[`RBF_CTPS1`](@ref), or any function on `[0, 1]` with `fun(1) == 0`.
"""
struct RBFFunctionLocalSupport{F} <: RBFFunction
    fun::F
    support_radius::Float64
    function RBFFunctionLocalSupport(fun::F, support_radius::Real) where {F}
        support_radius > 0 || throw(ArgumentError("the support radius must be positive, got $support_radius"))
        return new{F}(fun, support_radius)
    end
end

(f::RBFFunctionLocalSupport)(r::Real) = fRBF(r, f.support_radius, f.fun)
(f::RBFFunctionGlobalSupport)(r::Real) = f.fun(r)

"The support radius of a kernel: `Inf` for global support."
support_radius(f::RBFFunctionLocalSupport) = f.support_radius
support_radius(::RBFFunctionGlobalSupport) = Inf

"""
    fRBF(r, R, fun)
    fRBF(r, f::RBFFunction)

The kernel at the distance `r` (a number or a vector): `fun(r / R)` inside the support radius `R`, 0 outside.
`fRBF(r, f)` is `f(r)`.
"""
fRBF(r::Real, R::Real, fun) = (ξ = r / R; ξ < 1 ? fun(ξ) : zero(ξ))
fRBF(r::Real, fun) = fun(r)
fRBF(r::Real, f::RBFFunction) = f(r)
fRBF(r::AbstractVector, args...) = [fRBF(ri, args...) for ri in r]

# Compact support, ξ = r / R ∈ [0, 1]: compact polynomials (CP, Wendland's functions) and compact thin plate splines

"The compact polynomial CP C0 of de Boer et al. (2007): `(1 - ξ)²`."
RBF_CP0(ξ) = (1 - ξ)^2

"The compact polynomial CP C2 of de Boer et al. (2007), Wendland's C² function: `(1 - ξ)⁴ (4ξ + 1)`."
RBF_CP2(ξ) = (1 - ξ)^4 * (4ξ + 1)

"The compact polynomial CP C4 of de Boer et al. (2007), Wendland's C⁴ function: `(1 - ξ)⁶ (35ξ²/3 + 6ξ + 1)`."
RBF_CP4(ξ) = (1 - ξ)^6 * (35ξ^2 / 3 + 6ξ + 1)

"The compact polynomial CP C6 of de Boer et al. (2007), Wendland's C⁶ function: `(1 - ξ)⁸ (32ξ³ + 25ξ² + 8ξ + 1)`."
RBF_CP6(ξ) = (1 - ξ)^8 * (32ξ^3 + 25ξ^2 + 8ξ + 1)

"The compact thin plate spline CTPS C0 of de Boer et al. (2007): `(1 - ξ)⁵`."
RBF_CTPS0(ξ) = (1 - ξ)^5

"""
The compact thin plate spline CTPS C1 of de Boer et al. (2007):
`1 + 80ξ²/3 - 40ξ³ + 15ξ⁴ - 8ξ⁵/3 + 20ξ² log ξ`, which is 1 at `ξ = 0` (the limit).
"""
RBF_CTPS1(ξ) = 1 + 80ξ^2 / 3 - 40ξ^3 + 15ξ^4 - 8ξ^5 / 3 + 20 * (ξ > 0 ? ξ^2 * log(ξ) : zero(ξ))

# Global support, of the distance r

"The inverse quadratic biharmonic IQB of de Boer et al. (2007): `1 / (1 + r²)`."
RBF_IQB(r) = 1 / (1 + r^2)

"The Gaussian of de Boer et al. (2007): `exp(-r²)`."
RBF_GAUSS(r) = exp(-r^2)

Base.show(io::IO, f::RBFFunctionLocalSupport) = print(io, "RBFFunctionLocalSupport(", f.fun, ", ", f.support_radius, ")")
Base.show(io::IO, f::RBFFunctionGlobalSupport) = print(io, "RBFFunctionGlobalSupport(", f.fun, ")")
