# Regenerate the files in `generated/` from the rule database.
#
#   julia --project=test/export -e 'using Pkg; Pkg.instantiate()'
#   julia --project=test/export generated/generate.jl
#
# Selection policy for DUNE: only PI rules (positive weights, all points strictly inside,
# on simplices by a margin of 1e-12 in barycentric coordinates),
# fewest points per degree, ties broken by the oldest original publication
# (see `default_chooser`). Every rule is verified before and after the transformation;
# rules that fail are skipped and listed in the summary printed at the end.
using FiniteElementQuadratureRules
using BibFormatter, BibInternal, BibParser, OteraEngine

const ROOT = joinpath(@__DIR__, "..")
const RULES = joinpath(ROOT, "rules", "compact")

# Points closer to the boundary than `MARGIN` (in barycentric coordinates) count as
# boundary points: such a rule is a boundary rule up to rounding of the published data.
const MARGIN = 1e-12
_margin(qr) = qr.ref isa ReferenceElement{<:AbstractSimplex} ?
  minimum(minimum(barycentricCoordinates(qr.ref, p)) for p in qr.points) : Inf
isPI_rule(qr) = :positive in qr.properties && :inside in qr.properties && _margin(qr) > MARGIN

generate(joinpath(ROOT, "ext", "dune.templ.hh"), RULES, joinpath(@__DIR__, "dune");
  refOut = duneReferenceElement, filter = isPI_rule, precision = 64)

generate(joinpath(ROOT, "ext", "julia.templ.jl"), RULES, joinpath(@__DIR__, "julia");
  filter = isPI_rule, precision = 64)
