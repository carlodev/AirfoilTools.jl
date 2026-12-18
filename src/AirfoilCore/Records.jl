# Records: an airfoil or a design as plain values (numbers, strings, vectors, dictionaries of them), and back.
# A record keeps loading when the Julia types change, so it is what a results file stores (VMSAdjoint writes it with
# JLD2). AirfoilTools itself writes no file here.

# The version of the record format written by design_record. A change to the record of any design type increases
# it, and design_from_record keeps reading every older version.
const RECORD_FORMAT_VERSION = 1

"""
    airfoil_record(ap::AirfoilPoints) -> Dict{String,Any}

The airfoil `ap` as plain values: `"xu"`, `"yu"`, `"xl"`, `"yl"` (each a `Vector{Float64}`) and `"name"` (a
`String`). `AirfoilPoints(r)` is the inverse.
"""
airfoil_record(ap::AirfoilPoints) =
    Dict{String,Any}("xu" => float_vector(ap.xu), "yu" => float_vector(ap.yu),
                     "xl" => float_vector(ap.xl), "yl" => float_vector(ap.yl), "name" => String(ap.name))

"""
    AirfoilPoints(r::AbstractDict)

The airfoil of the record `r` (see [`airfoil_record`](@ref)): the keys `"xu"`, `"yu"`, `"xl"`, `"yl"`, and
optionally `"name"`.
"""
function AirfoilPoints(r::AbstractDict)
    name = haskey(r, "name") ? record_entry(r, "name", AbstractString) : ""
    return AirfoilPoints(record_floats(r, "xu"), record_floats(r, "yu"), record_floats(r, "xl"),
                         record_floats(r, "yl"); name)
end

"""
    design_record(d::AirfoilDesign) -> Dict{String,Any}

The design `d` as plain values, to store it in a results file and rebuild it later with
[`design_from_record`](@ref), whatever changes in the Julia types meanwhile. The keys:
- `"type"`: the design type, such as `"CSTDesign"`;
- `"format_version"`: the version of the record format, an `Int` (1);
- `"w"`: the design parameters, `design_parameters(d)`, a `Vector{Float64}`;
- `"settings"`: a `Dict{String,Any}` with what the type needs to rebuild the design from `"w"`, see below.

Every value is an `Int`, a `Float64`, a `String`, a vector of them, or a `Dict{String,Any}` of these: no Julia
struct. The design parameters and the points must be convertible to `Float64`.

| `"type"` | `"settings"` |
|:---------|:-------------|
| `"CSTDesign"` | the stations `"xu"`, `"xl"`; the weight counts `"nu"`, `"nl"`; `"dz"`, `"N1"`, `"N2"`, `"name"` |
| `"HicksHenneDesign"` | the baseline `"ap0"`; the peaks `"h_top"`, `"h_bottom"`; `"t"` |
| `"RBFDesign"` | the baseline `"ap0"`; the control `x` `"cu"`, `"cl"`; `"kernel"`; `"support_radius"` |

The baselines `"ap0"` are [`airfoil_record`](@ref)s. The kernel of an RBF design is recorded by name: `"RBF_CP4"` for
one of the kernels of AirfoilTools, the name with its module (such as `"Main.mykernel"`) for any other kernel, which
`design_from_record` then cannot rebuild. Its `"support_radius"` is `Inf` for global support.

A design type outside AirfoilTools is recorded if it defines a method of `design_record`, and rebuilt if it defines a
method `design_from_record(::Val{:MyDesign}, r)`.
"""
function design_record end

"""
    design_from_record(r::AbstractDict) -> AirfoilDesign

The design of the record `r` written by [`design_record`](@ref): `airfoil_points`, `design_parameters` and
`surface_velocity` are those of the design that was recorded, exactly (for a design in `Float64`, the usual case).
Records of every earlier format version are read. An `ArgumentError` names what is wrong with a record: an unknown design type, a newer format version, a missing
or mistyped key, or an RBF kernel that is not one of AirfoilTools; a `"w"` of the wrong length is a
`DimensionMismatch`.

```julia
d = HicksHenneDesign(AirfoilPoints(naca4("0012")...), 5)
r = design_record(with_design_parameters(d, 0.002 .* ones(10)))   # plain values: write them to a file
d2 = design_from_record(r)
airfoil_points(d2) == airfoil_points(with_design_parameters(d, 0.002 .* ones(10)))   # true
```
"""
function design_from_record(r::AbstractDict)
    type = record_entry(r, "type", AbstractString)
    version = record_entry(r, "format_version", Integer)
    1 <= version <= RECORD_FORMAT_VERSION ||
        throw(ArgumentError("the design record has format version $version, and this version of AirfoilTools reads " *
                            "versions 1 to $RECORD_FORMAT_VERSION" *
                            (version > RECORD_FORMAT_VERSION ? ": it was written by a newer AirfoilTools" : "")))
    return design_from_record(Val(Symbol(type)), r)
end

design_from_record(::Val{T}, ::AbstractDict) where {T} =
    throw(ArgumentError("unknown design type \"$T\" in the record. AirfoilTools rebuilds CSTDesign, " *
                        "HicksHenneDesign and RBFDesign; another type needs a method " *
                        "`design_from_record(::Val{:$T}, r)`"))

# Helpers for the record methods of the design types

# A new record of a design: its type, the current format version, its parameters and its settings
make_record(type::AbstractString, w::AbstractVector{<:Real}, settings::Dict{String,Any}) =
    Dict{String,Any}("type" => String(type), "format_version" => RECORD_FORMAT_VERSION, "w" => float_vector(w),
                     "settings" => settings)

# A copy of x, a vector of numbers (of any element type), as a Vector{Float64}
float_vector(x::AbstractVector) = collect(Float64, x)

# The entry key of the record r, checked to be a T
function record_entry(r::AbstractDict, key::AbstractString, ::Type{T}) where {T}
    haskey(r, key) ||
        throw(ArgumentError("the record has no key \"$key\"; its keys are " *
                            join(sort!(map(repr, collect(keys(r)))), ", ")))
    v = r[key]
    v isa T || throw(ArgumentError("the record's \"$key\" is a $(typeof(v)), not a $T"))
    return v
end

# The entry key of the record r, a vector of numbers (of any element type, such as Any after a file round trip), as a
# Vector{Float64}
function record_floats(r::AbstractDict, key::AbstractString)
    v = record_entry(r, key, AbstractVector)
    all(x -> x isa Real, v) || throw(ArgumentError("the record's \"$key\" must hold numbers only"))
    return float_vector(v)
end
