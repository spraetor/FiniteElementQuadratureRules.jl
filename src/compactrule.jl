"""
    CompactQuadratureRule{T,Ω}

A compact (quadrature) rule is defined in terms of a vector of symmetry orbits
and their corresponding arguments, which allows to generate a list of quadrature
points in the reference element and also their corresponding quadrature weights.

The rule is defined on a domain, e.g., a triangle or quad, has an expected degree,
which means the maximal polynomial degree up to which the quadrature rule is exact.
"""
struct CompactQuadratureRule{Ω<:AbstractDomain, T<:Real}
  domain::Ω
  degree::Int
  orbits::Vector{Int}
  positions::Vector{T}
end


"""
    CompactQuadratureRule(::Type{T}, data::Dict)

Construct a `CompactQuadratureRuleWithWeights` from a YAML/Dict of strings and
string arrays. This is a convenience constructor typically used when reading a
quadrature rule from a YAML file. All information is encoded in the Dict, in
particular the fields
- `dim` and `region`: characterizing the domain
- `degree`: the quadrature degree
- `orbits`: the symmetry orbits
- `positions`: representing the arguments to the symmetry orbits
"""
function CompactQuadratureRule(::Type{T}, data::Dict) where T<:Real
  dom = domain(data["dim"],data["region"])
  degree = Int(data["degree"])
  if haskey(data, "quality") && !(data["quality"] isa AbstractString)
    error("Expected `quality` to be a single scalar string value.")
  end
  orbits = Int[ o for o in data["orbits"] ]
  positions = isnothing(data["positions"]) ? T[] : T[ _parse(T,p) for p in data["positions"] ]
  CompactQuadratureRule{typeof(dom),T}(dom,degree,orbits,positions)
end


"""
    CompactQuadratureRule(data::Dict)

Construct a `CompactQuadratureRule` from parsed YAML/Dict data using `Float64`.
"""
CompactQuadratureRule(data::Dict) = CompactQuadratureRule(Float64, data)

ctype(::CompactQuadratureRule{Ω,T}) where {Ω<:AbstractDomain,T<:Real} = T
domaintype(::CompactQuadratureRule{Ω,T}) where {Ω<:AbstractDomain,T<:Real} = Ω


"""
    expand(cqr::CompactQuadratureRule{Ω,T})

Expand a compact rule into a full quadrature rule. This first expands the symmetry
orbits to generate a list of quadrature points and then computes the associated
quadrature weights.
"""
function expand(cqr::CompactQuadratureRule{Ω,T}, ref::ReferenceElement{Ω}) where {Ω<:AbstractDomain,T<:Real}
  sos = symmetryOrbits(T,cqr.domain)
  if length(cqr.orbits) > length(sos)
    error("Number of orbits incompatible with available symmetric orbits.")
    return nothing
  end

  j = 1
  PointRef = SVector{dimension(Ω),T}
  Point = typeof(barycentricCoordinates(Ω(), zero(PointRef)))
  points = Point[]
  for (i,orbits) in enumerate(cqr.orbits)
    so = sos[i]
    n = args(so)
    for _ in 1:orbits
      append!(points, expand(so,view(cqr.positions,j:j+n-1)))
      j = j + n
    end
  end

  coords = transformCoordinates(cqr.domain,points)
  weights = getWeights(T,cqr.domain,cqr.degree,coords,cqr.orbits)
  QuadratureRule(cqr.domain, cqr.degree, coords, weights)

  # geo = MultiLinearGeometry(ReferenceElement(cqr.domain), coordinates(ref))

  # # maybe compute the weights here directly
  # coords = [ convert.(T,p) for p in map(geo,transformCoordinates(cqr.domain,points)) ]
  # weights = getWeights(T,ref,cqr.degree,coords,cqr.orbits)
  # properties = getProperties(ref,coords,weights)
  # refOut = ReferenceElement{Ω,T,eltype(coords)}(ref)
  # QuadratureRule(refOut, cqr.degree, coords, weights, properties)
end

expand(cqr::CompactQuadratureRule{Ω,T}) where {Ω<:AbstractDomain,T<:Real} = expand(cqr, ReferenceElement(cqr.domain))

"""
    getCompactWeights(cqr::CompactQuadratureRule)

Compute one compact-format weight per symmetry orbit for the given compact rule.
"""
function getCompactWeights(cqr::CompactQuadratureRule{Ω,T}) where {Ω<:AbstractDomain,T<:Real}
  qr = expand(cqr)
  getCompactWeights(qr, cqr.orbits)
end


function Base.Dict(cqr::CompactQuadratureRule; reference::String="unknown", original=nothing, note=nothing, precision::Int=32, extra_fields::AbstractDict=Dict())
  qr = expand(cqr)
  positions = [@sprintf("%0.*e", precision, p) for p in cqr.positions]
  rounded = Dict(
    "reference" => reference,
    "region" => region(cqr.domain),
    "dim" => dimension(cqr.domain),
    "degree" => cqr.degree,
    "orbits" => copy(cqr.orbits),
    "positions" => positions,
  )
  rounded_accuracy = quadratureAccuracy(expand(CompactQuadratureRule(BigFloat, rounded)))
  data = Dict{String,Any}(string(k) => v for (k, v) in pairs(extra_fields))
  data["reference"] = reference
  data["region"] = region(cqr.domain)
  data["dim"] = dimension(cqr.domain)
  data["degree"] = cqr.degree
  data["quality"] = string(getQuality(qr))
  data["accuracy"] = @sprintf("%0.*e", precision, rounded_accuracy)
  data["orbits"] = copy(cqr.orbits)
  data["positions"] = positions
  _set_attribution!(data, original, note)
end


function write_file(file::AbstractString, cqr::CompactQuadratureRule; reference::String="unknown", original=nothing, note=nothing, precision::Integer=32, extra_fields::AbstractDict=Dict())
  write_file(file, Dict(cqr; reference, original, note, precision, extra_fields))
end

"""
    CompactQuadratureRuleWithWeights{T,Ω}

A compact (quadrature) rule with weights is defined in terms of a vector of
symmetry orbits, their corresponding arguments, and a list of associated weights.
This allows to generate a list of quadrature points in the reference element.

The rule is defined on a domain, e.g., a triangle or quad, has an expected degree,
which means the maximal polynomial degree up to which the quadrature rule is exact.
"""
struct CompactQuadratureRuleWithWeights{Ω<:AbstractDomain, T<:Real}
  domain::Ω
  degree::Int
  orbits::Vector{Int}
  positions::Vector{T}
  weights::Vector{T}
end


"""
  CompactQuadratureRuleWithWeights(::Type{T}, data::Dict)

Construct a `CompactQuadratureRuleWithWeights` from a YAML/Dict of strings and
string arrays. This is a convenience constructor typically used when reading a
quadrature rule from a YAML file. All information is encoded in the Dict, in
particular the fields
- `dim` and `region`: characterizing the domain
- `degree`: the quadrature degree
- `orbits`: the symmetry orbits
- `positions`: representing the arguments to the symmetry orbits
- `weights`: for the quadrature weights
"""
function CompactQuadratureRuleWithWeights(::Type{T}, data::Dict) where T
  dom = domain(data["dim"],data["region"])
  degree = Int(data["degree"])
  if haskey(data, "quality") && !(data["quality"] isa AbstractString)
    error("Expected `quality` to be a single scalar string value.")
  end
  orbits = Int[ o for o in data["orbits"] ]
  positions = isnothing(data["positions"]) ? T[] : T[ _parse(T,p) for p in data["positions"] ]
  weights = isnothing(data["weights"]) ? T[] : T[ _parse(T,w) for w in data["weights"] ]

  CompactQuadratureRuleWithWeights(dom,degree,orbits,positions,weights)
end


"""
    CompactQuadratureRuleWithWeights(data::Dict)

Construct a `CompactQuadratureRuleWithWeights` from parsed YAML/Dict data using `Float64`.
"""
CompactQuadratureRuleWithWeights(data::Dict) = CompactQuadratureRuleWithWeights(Float64,data)

ctype(::CompactQuadratureRuleWithWeights{Ω,T}) where {Ω<:AbstractDomain,T<:Real} = T
domaintype(::CompactQuadratureRuleWithWeights{Ω,T}) where {Ω<:AbstractDomain,T<:Real} = Ω


"""
    expand(cqr::CompactQuadratureRuleWithWeights{Ω,T})

Expand a compact rule into a full quadrature rule. This first expands the symmetry
orbits to generate a list of quadrature points and combines it with the given
quadrature weights.
"""
function expand(cqr::CompactQuadratureRuleWithWeights{Ω,T}) where {Ω<:AbstractDomain,T<:Real}
  sos = symmetryOrbits(T,cqr.domain)
  if length(cqr.orbits) > length(sos)
    return nothing
  end
  j = 1
  k = 1
  PointRef = SVector{dimension(Ω),T}
  Point = typeof(barycentricCoordinates(Ω(), zero(PointRef)))
  points = Point[]
  weights = T[]
  for (i,orbits) in enumerate(cqr.orbits)
    so = sos[i]
    n = args(so)
    for _ in 1:orbits
      append!(points, expand(so,view(cqr.positions,j:j+n-1)))
      append!(weights, fill(cqr.weights[k],length(so)))
      j = j + n
      k = k + 1
    end
  end

  @assert length(points) == length(weights)
  QuadratureRule(cqr.domain, cqr.degree,
    transformCoordinates(cqr.domain,points), transformWeights(cqr.domain, weights))
end


function Base.Dict(cqr::CompactQuadratureRuleWithWeights; reference::String="unknown", original=nothing, note=nothing, precision::Int=50, extra_fields::AbstractDict=Dict())
  qr = expand(cqr)
  positions = [@sprintf("%0.*e", precision, p) for p in cqr.positions]
  weights = [@sprintf("%0.*e", precision, w) for w in cqr.weights]
  rounded = Dict(
    "reference" => reference,
    "region" => region(cqr.domain),
    "dim" => dimension(cqr.domain),
    "degree" => cqr.degree,
    "orbits" => copy(cqr.orbits),
    "positions" => positions,
    "weights" => weights,
  )
  rounded_accuracy = quadratureAccuracy(expand(CompactQuadratureRuleWithWeights(BigFloat, rounded)))
  data = Dict{String,Any}(string(k) => v for (k, v) in pairs(extra_fields))
  data["reference"] = reference
  data["region"] = region(cqr.domain)
  data["dim"] = dimension(cqr.domain)
  data["degree"] = cqr.degree
  data["quality"] = string(getQuality(qr))
  data["accuracy"] = @sprintf("%0.*e", precision, rounded_accuracy)
  data["orbits"] = copy(cqr.orbits)
  data["positions"] = positions
  data["weights"] = weights
  _set_attribution!(data, original, note)
end


function write_file(file::AbstractString, cqr::CompactQuadratureRuleWithWeights; reference::String="unknown", original=nothing, note=nothing, precision::Integer=50, extra_fields::AbstractDict=Dict())
  write_file(file, Dict(cqr; reference, original, note, precision, extra_fields))
end
