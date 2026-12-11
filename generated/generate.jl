# Regenerate the files in `generated/` from the rule database.
#
#   julia --project=test/export -e 'using Pkg; Pkg.instantiate()'
#   julia --project=test/export generated/generate.jl
#
# Selection policy for DUNE: only PI rules (positive weights, all points strictly inside),
# fewest points per degree, ties broken by the oldest original publication
# (see `default_chooser`). Every rule is verified before and after the transformation;
# the run fails if any rule does not pass.
using FiniteElementQuadratureRules
using BibFormatter, BibInternal, BibParser, OteraEngine

const ROOT = joinpath(@__DIR__, "..")
const RULES = joinpath(ROOT, "rules", "compact")

isPI_rule(qr) = :positive in qr.properties && :inside in qr.properties

generate(joinpath(ROOT, "ext", "dune.templ.hh"), RULES, joinpath(@__DIR__, "dune");
  refOut = duneReferenceElement, filter = isPI_rule, precision = 64, strict = true)

generate(joinpath(ROOT, "ext", "julia.templ.jl"), RULES, joinpath(@__DIR__, "julia");
  filter = isPI_rule, precision = 64, strict = true)
