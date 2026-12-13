# Regenerate the files in `generated/` from the rule database.
#
#   julia --project=test/export -e 'using Pkg; Pkg.instantiate()'
#   julia --project=test/export generated/generate.jl
#
# Selection policy for DUNE: only PI rules (positive weights, all points strictly inside,
# on simplices by a margin of 1e-12 in barycentric coordinates); on simplices the rules
# must be fully symmetric (independent of the numbering of the vertices) up to the degree
# `SYMMETRIC_UP_TO`, above which the database has no fully symmetric PI rules (triangle);
# fewest points per degree, ties broken by symmetry and then by the oldest original
# publication (see `default_chooser`). Every rule is verified before and after the transformation;
# rules that fail are skipped and listed in the summary printed at the end.
using FiniteElementQuadratureRules
using BibFormatter, BibInternal, BibParser, OteraEngine

const ROOT = joinpath(@__DIR__, "..")
const RULES = joinpath(ROOT, "rules", "compact")
# Output directory; `test/golden/check_generated.jl` redirects it to a temporary directory.
const OUT = get(ENV, "FEQR_GENERATED_DIR", @__DIR__)

# Points closer to the boundary than `MARGIN` (in barycentric coordinates) count as
# boundary points: such a rule is a boundary rule up to rounding of the published data.
const MARGIN = 1e-12
_margin(qr) = qr.ref isa ReferenceElement{<:AbstractSimplex} ?
  minimum(minimum(barycentricCoordinates(qr.ref, p)) for p in qr.points) : Inf
isPI_rule(qr) = :positive in qr.properties && :inside in qr.properties && _margin(qr) > MARGIN

# Highest degree up to which a simplex rule must be fully symmetric.
const SYMMETRIC_UP_TO = Dict(:triangle => 24, :tetrahedron => typemax(Int))
function isDUNE_rule(qr)
  isPI_rule(qr) || return false
  maxdeg = get(SYMMETRIC_UP_TO, Symbol(domaintype(qr)), -1)
  qr.degree > maxdeg || isFullySymmetric(qr) === true
end

generate(joinpath(ROOT, "ext", "dune.templ.hh"), RULES, joinpath(OUT, "dune");
  refOut = duneReferenceElement, filter = isDUNE_rule, precision = 64)

generate(joinpath(ROOT, "ext", "julia.templ.jl"), RULES, joinpath(OUT, "julia");
  filter = isDUNE_rule, precision = 64)
