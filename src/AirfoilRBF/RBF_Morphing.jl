# RBF interpolation of node displacements: a direct solve on distinct nodes

dist(p, q) = norm(p .- q)
kernel_matrix(f::RBFFunction, p, b) = [f(dist(pi, bj)) for pi in p, bj in b]

# Distinct nodes, else the RBF matrix is singular
function check_nodes(b; rtol::Real = 1e-10)
    scale = maximum(p -> maximum(abs, p), b)
    for j in eachindex(b), i in firstindex(b):j-1
        dist(b[i], b[j]) > rtol * scale ||
            throw(ArgumentError("RBF nodes $i and $j coincide, at $(Tuple(b[j])): give every node once"))
    end
    return b
end

"""
    MorphRBF(points, movenodes, fixnodes, displacement, f::RBFFunction; use_affine = false)

The points (a vector of points, e.g. `[x, y]`) moved by the RBF interpolation of the node displacements: the
`movenodes` move by `displacement` (one vector per node), the `fixnodes` stay. The nodes must be distinct. With
`use_affine = true` the interpolation adds an affine term, so it reproduces rigid translations exactly.
"""
MorphRBF(points::AbstractVector, movenodes::AbstractVector, fixnodes::AbstractVector, displacement::AbstractVector,
         f::RBFFunction; use_affine::Bool = false) =
    points .+ morph_shift(points, movenodes, fixnodes, displacement, f, use_affine)

"""
    MorphRBF!(points, movenodes, fixnodes, displacement, f::RBFFunction; use_affine = false)

[`MorphRBF`](@ref) in place.
"""
MorphRBF!(points::AbstractVector, movenodes::AbstractVector, fixnodes::AbstractVector, displacement::AbstractVector,
          f::RBFFunction; use_affine::Bool = false) =
    points .= points .+ morph_shift(points, movenodes, fixnodes, displacement, f, use_affine)

function morph_shift(p, movenodes, fixnodes, displacement, f::RBFFunction, use_affine::Bool)
    length(movenodes) == length(displacement) ||
        throw(DimensionMismatch("$(length(movenodes)) moving nodes, $(length(displacement)) displacements"))
    b = check_nodes([movenodes; fixnodes])
    nd = length(first(b))
    D = [stack(displacement; dims = 1); zeros(length(fixnodes), nd)]
    A, Φ = kernel_matrix(f, b, b), kernel_matrix(f, p, b)
    if use_affine
        P(x) = [ones(length(x)) stack(x; dims = 1)]
        Pb = P(b)
        S = [Φ P(p)] * ([A Pb; Pb' zeros(nd + 1, nd + 1)] \ [D; zeros(nd + 1, nd)])
    else
        S = Φ * (A \ D)
    end
    return [S[k, :] for k in axes(S, 1)]
end
