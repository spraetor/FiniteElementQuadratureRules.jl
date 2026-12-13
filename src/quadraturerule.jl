using StaticArrays: SVector
using Printf: @sprintf

"""
    QuadratureRule{Ω,T,Point}

A `QuadratureRule` on a given domain Ω is a collection of points {xᵢ} in the associated
reference element and weights {wᵢ}, such that for a given polynomial p the quadrature
formula ∑ᵢ p(xᵢ) wᵢ = ∫p(x) dΩ is exact, up to polynomials of a certain degree.
"""
struct QuadratureRule{Ω<:AbstractDomain, T<:Real, Point<:AbstractVector{T}}
  ref::ReferenceElement{Ω,T,Point}
  degree::Int
  points::Vector{Point}
  weights::Vector{T}
  properties::Vector{Symbol}
end

"""
    QuadratureRule(domain::AbstractDomain, degree::Integer, points::Vector, weights::Vector)

Construct a new `QuadratureRule` and compute the properties of the rule automatically.
"""
function QuadratureRule(domain::Ω, degree::Integer, points::Vector{Point}, weights::Vector{T}) where {Ω<:AbstractDomain, Point<:AbstractVector, T<:Real}
  ref = ReferenceElement(domain)
  properties = getProperties(ref,points,weights)
  QuadratureRule(ReferenceElement{Ω,T,Point}(ref),degree,points,weights,properties)
end

"""
    QuadratureRule(domain::AbstractDomain, degree::Integer, points::Vector)

Construct a new `QuadratureRule` and compute the weights and properties of the
rule automatically.
"""
function QuadratureRule(domain::Ω, degree::Integer, points::Vector{Point}) where {Ω<:AbstractDomain, Point<:AbstractVector}
  ref = ReferenceElement(domain)
  weights = getWeights(ref,degree,points)
  properties = getProperties(ref,points,weights)
  QuadratureRule(ReferenceElement{Ω,eltype(weights),Point}(ref),degree,points,weights,properties)
end

# The type of the coordinates
ctype(::QuadratureRule{Ω,T,P}) where {Ω<:AbstractDomain,T,P} = T

# The dimension of the domain the quadrature rule is defined in
dimension(qr::QuadratureRule{Ω}) where {Ω<:AbstractDomain} = dimension(Ω)

# The type of the domain the quadrature rule is defined in
domaintype(::QuadratureRule{Ω}) where {Ω<:AbstractDomain} = Ω
domain(::QuadratureRule{Ω}) where {Ω<:AbstractDomain} = Ω()

isPositive(qr::QuadratureRule) = :positive in qr.properties
isInside(qr::QuadratureRule) = :inside in qr.properties
isPI(qr::QuadratureRule) = isPositive(qr) && isInside(qr)

# convert a vector of coordinates represented as number or string into a static vector of type T
function point(::Type{T}, ::Val{D}, coords::AbstractVector{S}) where {T,D,S}
  @assert length(coords) == D
  SVector{D,T}((_parse(T,c) for c in coords))
end


"""
    QuadratureRule(::Type{T}, data::Dict)

Construct a `QuadratureRule` from a YAML/Dict of strings and
string arrays. This is a convenience constructor typically used when reading a
quadrature rule from a YAML file. All information is encoded in the Dict, in
particular the fields
- `dim` and `region`: characterizing the domain
- `degree`: the quadrature degree
- `coordinates`: representing the quadrature points
- `weights`: for the quadrature weights
- `properties`: characterizing properties of the quadrature rule
"""
function QuadratureRule(::Type{T}, data::Dict) where T
  D::Val = Val(data["dim"])

  dom::AbstractDomain = domain(data["dim"],data["region"])
  degree::Integer = data["degree"]
  points = [ point(T,D,coords) for coords in data["coordinates"] ]
  weights = [ _parse(T,w) for w in data["weights"] ]
  if haskey(data, "quality") && !(data["quality"] isa AbstractString)
    error("Expected `quality` to be a single scalar string value.")
  end
  properties = [ Symbol(p) for p in data["properties"] ]

  ref = ReferenceElement(dom)
  Point = eltype(points)
  QuadratureRule(ReferenceElement{domaintype(ref),T,Point}(ref),degree,points,weights,properties)
end

"""
    QuadratureRule(data::Dict)

Construct a `QuadratureRule` from parsed YAML/Dict data using `Float64`.
"""
QuadratureRule(data::Dict) = QuadratureRule(Float64, data)

# the length of a quadrature rule is equal to the number of quadrature points
import Base: length
length(qr::QuadratureRule) = length(qr.points)

# Print the quadrature rule
import Base: show
function show(io::IO, qr::QuadratureRule)
  println(io, "{")
  println(io, "  domain = $(domain(qr)), ")
  println(io, "  degree = $(qr.degree), ")
  println(io, "  length = $(length(qr)), ")
  println(io, "  points  = $(qr.points), ")
  println(io, "  weights = $(qr.weights), ")
  println(io, "  props = $(qr.properties), ")
  println(io, "}")
end

import Base: Dict

"""
    Dict(qr::QuadratureRule, reference::String="unknown", precision::Int=32)

Convert the given `QuadratureRule` into a Dict for exporting into a YAML file.
The optional parameter `reference` refers to a bibtex key used to reference a publication
where the quadrature rule is extracted from.
"""
function Base.Dict(qr::QuadratureRule; reference::String="unknown", original=nothing, note=nothing, precision::Int=32, extra_fields::AbstractDict=Dict())
  coordinates = [ [@sprintf("%0.*e", precision, pᵢ) for pᵢ in p] for p in qr.points ]
  weights = String[ @sprintf("%0.*e", precision,w) for w in qr.weights ]
  rounded = Dict(
    "reference" => reference,
    "region" => region(domain(qr)),
    "dim" => dimension(domain(qr)),
    "degree" => qr.degree,
    "coordinates" => coordinates,
    "weights" => weights,
    "properties" => String[ string(prop) for prop in qr.properties ],
  )
  rounded_qr = QuadratureRule(BigFloat, rounded)
  # evaluate the accuracy on the reference element the rule is defined on
  P = eltype(rounded_qr.points)
  rounded_qr = QuadratureRule(ReferenceElement{domaintype(qr),BigFloat,P}(qr.ref), qr.degree,
    rounded_qr.points, rounded_qr.weights, rounded_qr.properties)
  rounded_accuracy = quadratureAccuracy(rounded_qr)

  data = Dict{String,Any}(string(k) => v for (k, v) in pairs(extra_fields))
  data["reference"] = reference
  data["region"] = region(domain(qr))
  data["dim"] = dimension(domain(qr))
  data["degree"] = qr.degree
  data["quality"] = string(getQuality(qr))
  data["accuracy"] = @sprintf("%0.*e", precision, rounded_accuracy)
  data["properties"] = String[ string(prop) for prop in qr.properties ]
  data["coordinates"] = coordinates
  data["weights"] = weights
  _set_attribution!(data, original, note)
end

_yaml_quote(s::AbstractString) = "'$(replace(s, "'" => "''"))'"

function _write_yaml_scalar(io::IO, key::AbstractString, value)
  if value isa AbstractString
    write(io, "$(key): $(_yaml_quote(value))\n")
  else
    write(io, "$(key): $(value)\n")
  end
end

function _write_yaml_inline_array(io::IO, key::AbstractString, values::AbstractVector; quote_strings::Bool=false)
  write(io, "$(key): [")
  for (i, value) in enumerate(values)
    i > 1 && write(io, ", ")
    if value isa AbstractString
      write(io, quote_strings ? _yaml_quote(value) : string(value))
    else
      write(io, string(value))
    end
  end
  write(io, "]\n")
end

function _write_yaml_string_block(io::IO, key::AbstractString, values::AbstractVector)
  write(io, "$(key):\n")
  for value in values
    write(io, "  - $(_yaml_quote(string(value)))\n")
  end
end

function _write_yaml_coordinates_block(io::IO, values::AbstractVector)
  write(io, "coordinates:\n")
  for p in values
    write(io, "  - [")
    for (i, v) in enumerate(p)
      i > 1 && write(io, ", ")
      write(io, _yaml_quote(string(v)))
    end
    write(io, "]\n")
  end
end

function _write_yaml_extra_fields(io::IO, data::AbstractDict, written::AbstractSet{String}, deferred::AbstractSet{String}=Set{String}())
  extras = sort!(String[string(k) for k in keys(data) if !(string(k) in written) && !(string(k) in deferred)])
  for key in extras
    value = data[key]
    if value isa AbstractVector
      if all(v -> !(v isa AbstractVector), value)
        _write_yaml_inline_array(io, key, value)
      else
        write(io, "$(key):\n")
        for entry in value
          write(io, "  - $(entry)\n")
        end
      end
    else
      _write_yaml_scalar(io, key, value)
    end
  end
end

"""
    write_file(file, data::AbstractDict)
    write_file(file, qr::QuadratureRule; reference="unknown", original=nothing, note=nothing, precision=50, extra_fields=Dict())
    write_file(file, cqr::CompactQuadratureRule; reference="unknown", original=nothing, note=nothing, precision=32, extra_fields=Dict())
    write_file(file, cqr::CompactQuadratureRuleWithWeights; reference="unknown", original=nothing, note=nothing, precision=50, extra_fields=Dict())

Write a quadrature rule to a YAML rule file. A rule is first converted with `Dict`,
printing coordinates, positions and weights with `precision` digits.

- `reference`: bibtex key of the publication the coefficients are taken from
- `original`: bibtex key(s) of the original publication(s) of the rule
- `note`: free-text note
- `extra_fields`: further fields written unchanged, e.g. the result of
  [`metadata_fields`](@ref) when a rule file is re-written
"""
function write_file(file::AbstractString, data::AbstractDict)
  written = Set{String}()
  open(file, "w") do io
    if haskey(data, "reference")
      _write_yaml_scalar(io, "reference", data["reference"])
      push!(written, "reference")
    end
    if haskey(data, "original")
      original = _original_list(data["original"])
      isempty(original) || _write_yaml_inline_array(io, "original", original; quote_strings=true)
      push!(written, "original")
    end
    if haskey(data, "note")
      isnothing(data["note"]) || _write_yaml_scalar(io, "note", string(data["note"]))
      push!(written, "note")
    end
    for key in ("region", "dim", "degree", "quality", "accuracy")
      haskey(data, key) || continue
      _write_yaml_scalar(io, key, data[key])
      push!(written, key)
    end
    _write_yaml_extra_fields(io, data, written, Set(["properties", "coordinates", "weights", "orbits", "positions"]))
    if haskey(data, "orbits")
      _write_yaml_inline_array(io, "orbits", data["orbits"])
      push!(written, "orbits")
    end
    if haskey(data, "positions")
      _write_yaml_string_block(io, "positions", data["positions"])
      push!(written, "positions")
    end
    if haskey(data, "properties")
      _write_yaml_inline_array(io, "properties", data["properties"])
      push!(written, "properties")
    end
    if haskey(data, "coordinates")
      _write_yaml_coordinates_block(io, data["coordinates"])
      push!(written, "coordinates")
    end
    if haskey(data, "weights")
      _write_yaml_string_block(io, "weights", data["weights"])
      push!(written, "weights")
    end
  end
end

function write_file(file::AbstractString, qr::QuadratureRule; reference::String="unknown", original=nothing, note=nothing, precision::Integer=50, extra_fields::AbstractDict=Dict())
  write_file(file, Dict(qr; reference, original, note, precision, extra_fields))
end

"""
    getCompactWeights(qr::QuadratureRule, orbits::AbstractVector)

Extract one compact-format weight per symmetry orbit from an expanded quadrature rule.
The returned weights can be stored directly in a `CompactQuadratureRuleWithWeights`.
"""
function getCompactWeights(qr::QuadratureRule, orbits::AbstractVector)
  getCompactWeights(eltype(qr.weights), qr.ref, qr.degree, qr.points, orbits)
end
