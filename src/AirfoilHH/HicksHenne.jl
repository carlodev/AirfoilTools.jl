# Hicks-Henne designs: bumps added to a baseline airfoil

"""
    hicks_henne_bump(x, h, t = 3)

The Hicks-Henne bump `sin(π x^m)^t`, with `m = ln(0.5) / ln(h)`, on `x ∈ [0, 1]`. It is 0 at `x = 0` and `x = 1`, and
peaks at 1 at `x = h`. The width exponent `t` sets its width: the larger `t`, the narrower the bump.
"""
function hicks_henne_bump(x::Real, h::Real, t::Real = 3)
    m = log(oftype(float(h), 0.5)) / log(h)
    return sinpi(x^m)^t
end

"""
    hicks_henne_peaks(n)

`n` bump peaks inside `(0, 1)`, on a cosine distribution: `(1 - cos(πk / (n + 1))) / 2` for `k = 1, …, n`. They are
denser near the leading and the trailing edge.
"""
hicks_henne_peaks(n::Integer) = [(1 - cospi(k / (n + 1))) / 2 for k in 1:n]

"""
    HicksHenneDesign(ap0::AirfoilPoints, n, nl = n; t = 3)
    HicksHenneDesign(ap0::AirfoilPoints, h_top, h_bottom = h_top; t = 3)

A design that adds Hicks-Henne bumps (Hicks and Henne, 1978) to the baseline airfoil `ap0`. In the design frame
(see [`design_frame`](@ref)), each surface `s` moves vertically by
```math
Δy_s(x) = \\sum_i a_{s,i}\\, b_i(x), \\qquad b_i(x) = \\sin^t(π x^{m_i}), \\quad m_i = \\frac{\\ln 0.5}{\\ln h_i},
```
see [`hicks_henne_bump`](@ref). The bump `bᵢ` peaks at the station `hᵢ`, and vanishes at the leading and the trailing
edge, which therefore do not move. On a blunt trailing edge, `x` is scaled so that the bumps vanish at the trailing-edge
point of each surface.

- `n`, `nl`: the number of bumps on the upper and on the lower surface, with peaks [`hicks_henne_peaks`](@ref);
- `h_top`, `h_bottom`: the peaks, given, inside `(0, 1)`;
- `t`: the width exponent of every bump, 3 by default (2 to 5 is the usual range).

The design parameters are the amplitudes `a`, upper surface first; they start at 0, so the design is `ap0`. The
points are linear in `a`, so [`surface_velocity`](@ref) is exactly `bᵢ`.

Fields: `a`, the amplitudes; `ap`, the points; `ap0`, the baseline; `h_top`, `h_bottom`, `t`.

# Examples
```julia
d = HicksHenneDesign(AirfoilPoints(naca4("0012")...), 5)      # 5 + 5 bumps
d2 = with_design_parameters(d, [0, 0, 0.01, 0, 0, zeros(5)...])  # the upper bump at x = 0.5, 0.01 chord up
```
"""
struct HicksHenneDesign{T<:Real,S<:Real} <: AirfoilDesign
    a::Vector{T}                # the amplitudes, upper surface first: the design parameters
    ap::AirfoilPoints{T}
    ap0::AirfoilPoints{S}
    h_top::Vector{S}
    h_bottom::Vector{S}
    t::S
    frame::DesignFrame{S}
    Bu::Matrix{S}               # the bumps at the upper stations: ∂yu/∂a, design frame
    Bl::Matrix{S}
end

function HicksHenneDesign(ap0::AirfoilPoints{S}, h_top::AbstractVector{<:Real},
                          h_bottom::AbstractVector{<:Real} = h_top; t::Real = 3) where {S}
    all(h -> 0 < h < 1, [h_top; h_bottom]) || throw(ArgumentError("the bump peaks must be inside (0, 1)"))
    t > 0 || throw(ArgumentError("the width exponent t must be positive, got $t"))
    frame = DesignFrame(ap0)
    a = to_design(frame, ap0)
    # the bumps at the stations, with x scaled to vanish at the TE point of each surface
    bumps(x, h) = [hicks_henne_bump(clamp(xk / x[end], 0, 1), hi, t) for xk in x, hi in h]
    Bu, Bl = S.(bumps(a.xu, h_top)), S.(bumps(a.xl, h_bottom))
    return HicksHenneDesign(zeros(S, length(h_top) + length(h_bottom)), ap0, ap0, S.(h_top), S.(h_bottom), S(t),
                            frame, Bu, Bl)
end

HicksHenneDesign(ap0::AirfoilPoints, n::Integer, nl::Integer = n; t::Real = 3) =
    HicksHenneDesign(ap0, hicks_henne_peaks(n), hicks_henne_peaks(nl); t)

Base.show(io::IO, d::HicksHenneDesign) = print(io, "HicksHenneDesign(", length(d.h_top), " + ", length(d.h_bottom),
                                               " bumps, t = ", d.t, ", ", d.ap, ")")

# design interface

design_parameters(d::HicksHenneDesign) = copy(d.a)
airfoil_points(d::HicksHenneDesign) = d.ap
design_frame(d::HicksHenneDesign) = d.frame

function with_design_parameters(d::HicksHenneDesign, a::AbstractVector{<:Real})
    nu, nl = length(d.h_top), length(d.h_bottom)
    length(a) == nu + nl || throw(DimensionMismatch("the design has $nu + $nl bumps, got $(length(a))"))
    ap = move_surfaces(d.ap0, d.frame, d.Bu * a[1:nu], d.Bl * a[nu+1:end])
    return HicksHenneDesign(Vector{eltype(ap.xu)}(a), ap, d.ap0, d.h_top, d.h_bottom, d.t, d.frame, d.Bu, d.Bl)
end

function parameter_side(d::HicksHenneDesign, i::Integer)
    checkbounds(d.a, i)
    return i <= length(d.h_top) ? :top : :bottom
end

"""
    surface_velocity(d::HicksHenneDesign, i, side)

Exact: amplitude `i` moves its surface by the bump `bᵢ(x)`, and nothing else; the base does not move.
"""
function surface_velocity(d::HicksHenneDesign{T,S}, i::Integer, side::Symbol) where {T,S}
    check_side(side)
    s = parameter_side(d, i)
    side === s || return Returns(zero(S))
    nu = length(d.h_top)
    h, te = s === :top ? (d.h_top[i], (d.ap0.xu[end], d.ap0.yu[end])) : (d.h_bottom[i-nu], (d.ap0.xl[end], d.ap0.yl[end]))
    xte = first(to_design(d.frame, te))
    return x -> hicks_henne_bump(clamp(x / xte, 0, 1), h, d.t)
end

"""
    default_bounds(d::HicksHenneDesign; amplitude = 0.01) -> (lb, ub)

Every amplitude in `[-amplitude, amplitude]`, in chords: each bump moves its surface by at most 1 % of the chord.
"""
function default_bounds(d::HicksHenneDesign; amplitude::Real = 0.01)
    amplitude > 0 || throw(ArgumentError("the amplitude bound must be positive, got $amplitude"))
    n = length(d.a)
    return fill(-float(amplitude), n), fill(float(amplitude), n)
end

# record: the amplitudes (the design parameters), the baseline and the bumps

design_record(d::HicksHenneDesign) =
    make_record("HicksHenneDesign", design_parameters(d),
                Dict{String,Any}("ap0" => airfoil_record(d.ap0), "h_top" => float_vector(d.h_top),
                                 "h_bottom" => float_vector(d.h_bottom), "t" => Float64(d.t)))

function design_from_record(::Val{:HicksHenneDesign}, r::AbstractDict)
    w, s = record_floats(r, "w"), record_entry(r, "settings", AbstractDict)
    d0 = HicksHenneDesign(AirfoilPoints(record_entry(s, "ap0", AbstractDict)), record_floats(s, "h_top"),
                          record_floats(s, "h_bottom"); t = record_entry(s, "t", Real))
    return with_design_parameters(d0, w)
end
