# CST kernels: the basis, the cosine grid and the least-squares fit
#
# One surface is y(x) = C(x) S(x) + x dz, with the class function C(x) = x^N1 (1 - x)^N2 and the shape function
# S(x) = Σᵢ wᵢ Bᵢ(x), Bᵢ the Bernstein polynomials of degree n - 1 for n weights (Kulfan, doi:10.2514/1.29958).
# y is linear in the weights: y = A w + x dz, with the basis matrix A = cst_basis(x, n, N1, N2).

"""
    cst_basis(x, n, N1 = 0.5, N2 = 1) -> Matrix

The CST basis of one surface with `n` weights at the stations `x` (0 ≤ x ≤ 1): `A[k, i] = C(xₖ) Bᵢ(xₖ)`, with the
class function `C(x) = x^N1 (1 - x)^N2` and the Bernstein polynomials `Bᵢ` of degree `n - 1`. The surface with
weights `w` and trailing-edge offset `dz` is `y = A * w .+ dz .* x`, and column `i` is `∂y/∂wᵢ`.

`N1 = 0.5, N2 = 1` gives a round nose and a pointed tail; `N1 = N2 = 0.5` an ellipse; `N1 = N2 = 1` a biconvex
airfoil.
"""
function cst_basis(x::AbstractVector{<:Real}, n::Integer, N1::Real = 0.5, N2::Real = 1)
    n >= 1 || throw(ArgumentError("a CST surface needs at least one weight, got n = $n"))
    (N1 > 0 && N2 > 0) || throw(ArgumentError("the class function exponents must be positive, got N1 = $N1, N2 = $N2"))
    T = float(eltype(x))
    a, b = T(N1), T(N2)                                     # keep the element type of x (Float32, BigFloat, ...)
    C = [xi^a * (1 - xi)^b for xi in x]
    return [Ci * binomial(n - 1, j) * xi^j * (1 - xi)^(n - 1 - j) for (Ci, xi) in zip(C, x), j in 0:n-1]
end

"Cosine-spaced stations from the LE (x = 0) to the TE (x = 1): `m + 1` points, clustered at both ends."
cosine_stations(m::Integer) = [(1 - cospi(k / m)) / 2 for k in 0:m]

"""
    cst_fit(x, y, n; dz = 0, N1 = 0.5, N2 = 1) -> w

The `n` CST weights of one surface that fit the points `x`, `y` (design frame) best in the least-squares sense. `dz`
is the signed trailing-edge offset of the surface: `+dz` on the upper and `-dz` on the lower surface. The surface is
linear in its weights, so the fit is a linear least-squares problem, solved exactly.
"""
function cst_fit(x::AbstractVector{<:Real}, y::AbstractVector{<:Real}, n::Integer; dz::Real = 0, N1::Real = 0.5, N2::Real = 1)
    length(x) == length(y) || throw(DimensionMismatch("x has $(length(x)) points, y has $(length(y))"))
    count(xi -> 0 < xi < 1, x) >= n ||
        throw(ArgumentError("$n weights need at least $n points strictly between the leading and the trailing edge"))
    return cst_basis(x, n, N1, N2) \ (y .- dz .* x)
end
