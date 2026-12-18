# RBF designs: the y of control points on the surfaces, morphing a fixed baseline

"""
    ControlPoints(cu, cl)

One value per control point of the upper (`cu`) and of the lower (`cl`) surface, as the vector `[cu; cl]`: their
chordwise positions in [`RBFGeometry`](@ref), their `y` (the design parameters) in [`RBFDesign`](@ref).
"""
struct ControlPoints{T<:Real} <: AbstractVector{T}
    cu::Vector{T}
    cl::Vector{T}
    ControlPoints{T}(cu::AbstractVector{<:Real}, cl::AbstractVector{<:Real}) where {T<:Real} = new{T}(cu, cl)
end

ControlPoints(cu::AbstractVector{<:Real}, cl::AbstractVector{<:Real}) =
    ControlPoints{float(promote_type(eltype(cu), eltype(cl)))}(cu, cl)

Base.size(c::ControlPoints) = (length(c.cu) + length(c.cl),)

Base.@propagate_inbounds function Base.getindex(c::ControlPoints, i::Int)
    @boundscheck checkbounds(c, i)
    n = length(c.cu)
    return i <= n ? c.cu[i] : c.cl[i-n]
end

"""
    RBFGeometry(control_points::ControlPoints, RBFfun::RBFFunction)

The chordwise positions `x` of the control points of each surface, in the design frame (fractions of the chord),
and the kernel.
"""
struct RBFGeometry{T<:Real,F<:RBFFunction}
    control_points::ControlPoints{T}
    RBFfun::F
end

# The baseline of an RBF design and its morph, shared by every design made from it. In the design frame, the morph is
# vertical and linear in the design parameters: y = y0 + G (w - w0) on each surface.
struct RBFBaseline{T<:Real}
    frame::DesignFrame{T}
    ap::AirfoilPoints{T}    # the baseline points
    xu::Vector{T}           # their stations in the design frame
    xl::Vector{T}
    w::Vector{T}            # the baseline design parameters
    Gu::Matrix{T}           # ∂yu/∂wu
    Gl::Matrix{T}           # ∂yl/∂wl
end

"""
    RBFDesign(rbfg::RBFGeometry, ap::AirfoilPoints)

A design that morphs the baseline airfoil `ap` with radial basis functions (RBF), after de Boer et al. (2007).

Each control point sits on the station of its surface nearest to its `x` (design frame), and its design parameter is
the `y` of that station. A design vector `w` moves each control station vertically by `w - w0`, from the baseline
`w0`. On each surface, the RBF interpolation of these moves, with the other surface, the LE and the TE as fixed
nodes, moves the other points. So:
- every control point of a surface is a node, the morph is linear in `w`, and
  [`with_design_parameters`](@ref) is pure: it always morphs the baseline;
- the design parameters are the `y` of their stations, for any `w`;
- a parameter moves its own surface only ([`parameter_side`](@ref)), and the LE and the TE never move.

A control station must not be the LE or the TE, and the stations of a surface must be distinct.

Fields: `rbfg`, the geometry; `cy`, the design parameters (a [`ControlPoints`](@ref)); `ap`, the points.

# Examples
```julia
xc = [0.1, 0.3, 0.5, 0.7, 0.9]
d = RBFDesign(RBFGeometry(ControlPoints(xc, xc), RBFFunctionLocalSupport(RBF_CP4, 0.5)), naca4("2412"))
w = design_parameters(d)                        # the y of the 5 + 5 control stations
d2 = with_design_parameters(d, w .+ 0.01)       # every control station 0.01 up
```
"""
struct RBFDesign{T<:Real,G<:RBFGeometry,B<:RBFBaseline} <: AirfoilDesign
    rbfg::G
    cy::ControlPoints{T}
    ap::AirfoilPoints{T}
    base::B
end

function RBFDesign(rbfg::RBFGeometry, ap::AirfoilPoints)
    frame = DesignFrame(ap)
    a = to_design(frame, ap)
    up, lo = tuple.(a.xu, a.yu), tuple.(a.xl, a.yl)
    iu, il = control_stations(a.xu, rbfg.control_points.cu), control_stations(a.xl, rbfg.control_points.cl)
    # fixed nodes: the other surface (with the LE and its TE point), and the own TE point if the TE is blunt
    sharp = is_sharp(a)
    Gu = morph_matrix(rbfg.RBFfun, up, iu, sharp ? lo : [lo; [up[end]]])
    Gl = morph_matrix(rbfg.RBFfun, lo, il, sharp ? up : [up; [lo[end]]])
    cy = ControlPoints(a.yu[iu], a.yl[il])
    return RBFDesign(rbfg, cy, ap, RBFBaseline(frame, ap, a.xu, a.xl, collect(cy), Gu, Gl))
end

# The stations nearest to the control x: inside the surface, one per control point
function control_stations(x::AbstractVector{<:Real}, xc::AbstractVector{<:Real})
    i = [argmin(k -> abs(x[k] - c), eachindex(x)) for c in xc]
    for (c, k) in zip(xc, i)
        1 < k < length(x) ||
            throw(ArgumentError("the control point at x = $c falls on the LE or the TE station, which do not move"))
    end
    allunique(i) || throw(ArgumentError("control points share a station: space them more, or refine the airfoil"))
    return i
end

# ∂y/∂w of the surface s: the morph of a unit vertical move of each control station ic, the fixed nodes staying
function morph_matrix(f::RBFFunction, s::Vector{NTuple{2,T}}, ic::Vector{Int}, fixed) where {T}
    b, m = check_nodes([s[ic]; fixed]), length(ic)
    G = Matrix{T}(kernel_matrix(f, s, b) * (kernel_matrix(f, b, b) \ Matrix{T}(I, length(b), m)))
    G[[1, end], :] .= 0                 # the LE and the TE are fixed nodes: exactly
    G[ic, :] .= Matrix{T}(I, m, m)      # the control stations move by their own parameter: exactly
    return G
end

Base.show(io::IO, d::RBFDesign) = print(io, "RBFDesign(", length(d.cy.cu), " + ", length(d.cy.cl),
                                        " control points, ", d.rbfg.RBFfun, ", ", d.ap, ")")

# design interface

design_parameters(d::RBFDesign) = collect(d.cy)
airfoil_points(d::RBFDesign) = d.ap
design_frame(d::RBFDesign) = d.base.frame

function with_design_parameters(d::RBFDesign, w::AbstractVector{<:Real})
    (; frame, ap, Gu, Gl) = d.base
    nu, nl = size(Gu, 2), size(Gl, 2)
    length(w) == nu + nl || throw(DimensionMismatch("the design has $nu + $nl control points, got $(length(w))"))
    δ = w - d.base.w
    ap1 = move_surfaces(ap, frame, Gu * δ[1:nu], Gl * δ[nu+1:end])
    return RBFDesign(d.rbfg, ControlPoints{eltype(ap1.xu)}(w[1:nu], w[nu+1:end]), ap1, d.base)
end

function parameter_side(d::RBFDesign, i::Integer)
    checkbounds(d.cy, i)
    return i <= length(d.cy.cu) ? :top : :bottom
end

"""
    surface_velocity(d::RBFDesign, i, side)

Exact at the stations of the design: the RBF morph of a unit move of control point `i` (`Φᵀ A⁻¹ eᵢ`), on its own
surface; linear in between. The other surface and the base do not move.
"""
function surface_velocity(d::RBFDesign, i::Integer, side::Symbol)
    check_side(side)
    s = parameter_side(d, i)
    (; xu, xl, Gu, Gl) = d.base
    side === s || return Returns(zero(eltype(Gu)))
    return s === :top ? chordwise_interpolant(xu, Gu[:, i]) : chordwise_interpolant(xl, Gl[:, i-size(Gu, 2)])
end

"""
    default_bounds(d::RBFDesign; upper = 0.5, lower = -0.5, Δy = 0.005) -> (lb, ub)

Bounds on the `y` of the control points, the rule of VMSAdjoint's `bounds_w`: upper surface in `[-Δy, upper]`, lower
surface in `[lower, Δy]`; the first control point of each surface (the nearest to the LE, when they are sorted) stays
on its side of the chord, `Δy` away: `y ≥ Δy` on the upper surface, `y ≤ -Δy` on the lower one.
"""
function default_bounds(d::RBFDesign; upper::Real = 0.5, lower::Real = -0.5, Δy::Real = 0.005)
    nu, nl = length(d.cy.cu), length(d.cy.cl)
    lb = [[k == 1 ? Δy : -Δy for k in 1:nu]; fill(lower, nl)]
    ub = [fill(upper, nu); [k == 1 ? -Δy : Δy for k in 1:nl]]
    all(lb .< ub) || throw(ArgumentError("empty bounds: check upper > Δy > 0 > -Δy > lower"))
    return float.(lb), float.(ub)
end

# record: the control y (the design parameters), the baseline, the control x and the kernel by name

# The kernels of AirfoilTools, which a record names
const RBF_KERNELS = (RBF_CP0, RBF_CP2, RBF_CP4, RBF_CP6, RBF_CTPS0, RBF_CTPS1, RBF_IQB, RBF_GAUSS)

# The name of a kernel: "RBF_CP4" for one of AirfoilTools, with its module ("Main.mykernel") for any other
function kernel_name(fun)
    any(k -> k === fun, RBF_KERNELS) && return string(nameof(fun))
    f = fun isa Function ? fun : typeof(fun)
    return string(parentmodule(f), ".", nameof(f))
end

kernel_record(f::RBFFunctionLocalSupport) = (kernel_name(f.fun), f.support_radius)
kernel_record(f::RBFFunctionGlobalSupport) = (kernel_name(f.fun), Inf)

function design_record(d::RBFDesign)
    kernel, R = kernel_record(d.rbfg.RBFfun)
    cp = d.rbfg.control_points
    return make_record("RBFDesign", design_parameters(d),
                       Dict{String,Any}("ap0" => airfoil_record(d.base.ap), "cu" => float_vector(cp.cu),
                                        "cl" => float_vector(cp.cl), "kernel" => kernel,
                                        "support_radius" => Float64(R)))
end

function design_from_record(::Val{:RBFDesign}, r::AbstractDict)
    w, s = record_floats(r, "w"), record_entry(r, "settings", AbstractDict)
    name, R = record_entry(s, "kernel", AbstractString), record_entry(s, "support_radius", Real)
    i = findfirst(k -> string(nameof(k)) == name, RBF_KERNELS)
    i === nothing &&
        throw(ArgumentError("the RBF kernel \"$name\" is not one of AirfoilTools " *
                            "($(join(nameof.(RBF_KERNELS), ", "))), so the record cannot rebuild the design. Rebuild " *
                            "it with `RBFDesign` and that kernel, from the \"settings\" of the record (\"ap0\", " *
                            "\"cu\", \"cl\", \"support_radius\") and its \"w\""))
    f = isinf(R) ? RBFFunctionGlobalSupport(RBF_KERNELS[i]) : RBFFunctionLocalSupport(RBF_KERNELS[i], R)
    rbfg = RBFGeometry(ControlPoints(record_floats(s, "cu"), record_floats(s, "cl")), f)
    return with_design_parameters(RBFDesign(rbfg, AirfoilPoints(record_entry(s, "ap0", AbstractDict))), w)
end

# Deprecated, kept one release

function RBFDesign(d::RBFDesign, w::AbstractVector{<:Real})
    Base.depwarn("`RBFDesign(d, w)` is deprecated, use `with_design_parameters(d, w)`.", :RBFDesign)
    return with_design_parameters(d, w)
end
