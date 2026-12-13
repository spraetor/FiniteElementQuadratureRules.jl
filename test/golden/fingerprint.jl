# Golden fingerprints of the rule database.
#
# Every rule file is expanded on the canonical reference element in 256-bit BigFloat,
# and integrated against a few fixed, non-polynomial test functions. A change of any
# point or weight (or of the orbit expansion) changes these values, while the order of
# the points does not matter. The fingerprints are used to check that a refactoring
# leaves the numerical content of the database unchanged.
#
# Shared by `make_golden.jl` (writes `rules.tsv`) and `test/golden.jl` (compares).

using FiniteElementQuadratureRules
using Printf: @sprintf
import YAML

const GOLDEN_PRECISION = 256          # bits of the BigFloat computation
const GOLDEN_DIGITS = 70              # significant digits written to the table
const GOLDEN_RTOL = big"1e-60"        # relative tolerance of the comparison
const GOLDEN_FILE = joinpath(@__DIR__, "rules.tsv")
const GOLDEN_RULES_ROOT = joinpath(@__DIR__, "..", "..", "rules", "compact")
const GOLDEN_COLUMNS = ["path", "domain", "degree", "npoints", "quality", "f1", "f2", "f3"]

# All rule files below `root`, as paths relative to `root` with '/' separators, sorted.
function golden_rule_files(root::AbstractString=GOLDEN_RULES_ROOT)
  files = String[]
  for (dir, _, names) in walkdir(root)
    for name in names
      endswith(name, ".yml") || continue
      push!(files, join(splitpath(relpath(joinpath(dir, name), root)), "/"))
    end
  end
  sort!(files)
end

# Read a rule file and expand it on the canonical reference element.
function golden_expand(path::AbstractString)
  data = YAML.load_file(path)
  if haskey(data, "coordinates")
    QuadratureRule(BigFloat, data)
  elseif haskey(data, "weights")
    expand(CompactQuadratureRuleWithWeights(BigFloat, data))
  else
    expand(CompactQuadratureRule(BigFloat, data))
  end
end

# The fixed test functions, with irrational direction vectors c₁, c₂, c₃. The
# canonical reference elements lie in [-1,1]^d, so |cᵢ⋅x| < 2 and f3 has no pole.
function golden_functions()
  c1 = [sqrt(big(2)) / 2, sqrt(big(3)) / 3, big(π) / 7]
  c2 = [log(big(3)) / 2, -exp(big(1)) / 5, sqrt(big(5)) / 4]
  c3 = [big(1) / sqrt(big(7)), -big(π) / 11, sqrt(big(11)) / 9]
  dot3(c, x) = sum((c[i] * x[i] for i in eachindex(x)); init=zero(BigFloat))
  return (
    x -> exp(dot3(c1, x)),
    x -> cos(dot3(c2, x) + big"0.3"),
    x -> inv(3 + dot3(c3, x)),
  )
end

# Fingerprint of one rule file: a named tuple of the table columns (without `path`).
function golden_fingerprint(path::AbstractString)
  setprecision(BigFloat, GOLDEN_PRECISION) do
    qr = golden_expand(path)
    fs = golden_functions()
    vals = [sum(w * f(x) for (x, w) in zip(qr.points, qr.weights)) for f in fs]
    (domain = string(Symbol(domain(qr))), degree = qr.degree, npoints = length(qr),
     quality = string(getQuality(qr)), f = vals)
  end
end

_golden_format(x::BigFloat) = @sprintf("%.*e", GOLDEN_DIGITS - 1, x)

function golden_row(relpath::AbstractString, fp)
  join([relpath, fp.domain, string(fp.degree), string(fp.npoints), fp.quality,
        (_golden_format(v) for v in fp.f)...], "\t")
end

# Read the golden table: Dict path => (domain, degree, npoints, quality, f)
function read_golden(file::AbstractString=GOLDEN_FILE)
  table = Dict{String,Any}()
  setprecision(BigFloat, GOLDEN_PRECISION) do
    for line in eachline(file)
      (isempty(line) || startswith(line, "#")) && continue
      cols = split(line, '\t')
      cols[1] == "path" && continue
      length(cols) == length(GOLDEN_COLUMNS) || error("Malformed golden line: $(line)")
      table[String(cols[1])] = (domain = String(cols[2]), degree = parse(Int, cols[3]),
        npoints = parse(Int, cols[4]), quality = String(cols[5]),
        f = [parse(BigFloat, c) for c in cols[6:8]])
    end
  end
  table
end

# Relative difference of two fingerprint values, measured against the larger magnitude
# (and at least 1, so values near zero are compared absolutely).
golden_reldiff(a::BigFloat, b::BigFloat) = abs(a - b) / max(one(BigFloat), abs(a), abs(b))
