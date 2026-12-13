module FiniteElementQuadratureRules

abstract type AbstractGeometry end
abstract type AbstractDomain end
abstract type AbstractSimplex <: AbstractDomain end
abstract type AbstractCube <: AbstractDomain end
abstract type AbstractPolySet end

_parse(::Type{<:AbstractString}, x::AbstractString) = x
_parse(::Type{T}, x::AbstractString) where T<:Number = Base.parse(T,x)

_transform(::Type{T}, x::AbstractArray) where {T} = map(xᵢ -> _transform(T,xᵢ), x)
_transform(::Type{T}, x::Real) where {T<:Real} = Base.convert(T,x)
_transform(::Type{A}, x::AbstractArray{S,N}) where {S<:Real, N, T<:Real, A<:AbstractArray{T,N}} = Base.convert(A,x)


# Function which are available in the FiniteElementQuadratureRulesExportExt
# extension, when BibFormatter, BibInternal, BibParser, and OteraEngine are
# loaded.
function default_chooser end
function duneReferenceElement end
function generate end
function generate_rule_overview end


include("domain.jl")
include("referenceelement.jl")
include("barycentriccoordinates.jl")
include("checkinside.jl")
include("symmetryorbits.jl")
include("orbitdetection.jl")
include("jacobi.jl")
include("lagrange.jl")
include("monomials.jl")
include("geometry.jl")
include("weights.jl")
include("metadata.jl")
include("quadraturerule.jl")
include("test.jl")
include("transform.jl")
include("compactrule.jl")
include("generate.jl")
include("integrate.jl")
include("properties.jl")
include("optimize.jl")

export AbstractCube, AbstractDomain, AbstractGeometry, AbstractSimplex, AffineGeometry,
  AbstractPolySet, BarycentricMonomials, CompactQuadratureRule,
  CompactQuadratureRuleWithWeights, Hexahedron, JacobiPolySet, LagrangePolySet, Line,
  MonomialPolySet, MultiLinearGeometry, Point, Prism, Pyramid, QuadratureRule,
  Quadrilateral, ReferenceElement, SymmetryOrbit, Tetrahedron, Triangle
export args, isFullySymmetric, barycentricCoordinates, canonical, compact, coordinates, ctype, default_chooser, dimension, domain, domaintype, duneReferenceElement, expand, expandall,
  detectSymmetryOrbits, facets, generate, generate_rule_overview, getCompactWeights, getOrbitWeights, getProperties, getQuality, getWeights, integrate, isInside, isPositive, isPI,
  metadata_fields, optimize, original_references, refine, position, quadratureAccuracy, region, rule_reference, symmetryOrbits, testQuadratureRule, testWeights, transform,
  vertices, volume, write_file

end # end module FiniteElementQuadratureRules
