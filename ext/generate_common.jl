using Printf

# Year of publication of a bib entry, or `nothing` if unknown.
function _entry_year(entry)
  year = strip(string(entry.date.year))
  isempty(year) && return nothing
  return tryparse(Int, year)
end

# The earliest year among the original publications of a candidate rule, falling back
# to the year of the reference the coefficients are taken from.
function _attribution_year(candidate)
  original = hasproperty(candidate, :original) ? candidate.original : ()
  years = Int[y for y in (_entry_year(e) for e in original) if !isnothing(y)]
  isempty(years) || return minimum(years)
  reference = hasproperty(candidate, :reference) ? candidate.reference : candidate[2]
  return _entry_year(reference)
end

"""
    default_chooser(candidate1, candidate2)

Comparison function to rank quadrature rules of the same domain. A rule is preferred if
it has (in this order) a lower degree, fewer points, all points inside, all weights
positive, an older original publication (the earliest year among `original`, falling
back to the year of `reference`), and finally a lexicographically smaller file path.
"""
function default_chooser(qr1_entry, qr2_entry)
  qr1, qr2 = qr1_entry[1], qr2_entry[1]
  if qr1.degree != qr2.degree
    return qr1.degree < qr2.degree
  elseif length(qr1) != length(qr2)
    return length(qr1) < length(qr2)
  elseif (:inside in qr1.properties) != (:inside in qr2.properties)
    return :inside in qr1.properties
  elseif (:positive in qr1.properties) != (:positive in qr2.properties)
    return :positive in qr1.properties
  end

  year1, year2 = _attribution_year(qr1_entry), _attribution_year(qr2_entry)
  if year1 != year2
    isnothing(year1) && return false
    isnothing(year2) && return true
    return year1 < year2
  end

  if hasproperty(qr1_entry, :path) && hasproperty(qr2_entry, :path)
    return qr1_entry.path < qr2_entry.path
  end
  return false
end


function _read_rule_file(path::AbstractString)
  data = YAML.load_file(path)
  qr = if haskey(data, "coordinates")
    QuadratureRule(BigFloat, data)
  elseif haskey(data, "weights")
    expand(CompactQuadratureRuleWithWeights(BigFloat, data))
  else
    expand(CompactQuadratureRule(BigFloat, data))
  end
  return data, qr
end


_markdown_escape(s::AbstractString) = replace(s, "|" => "\\|", "\n" => " ")
_markdown_escape(x) = _markdown_escape(string(x))

function _format_accuracy(x)
  value = x isa AbstractString ? parse(BigFloat, x) : BigFloat(x)
  return @sprintf("%.2e", Float64(value))
end


function _format_rule_reference(reference::AbstractString)
  return "[@$(_markdown_escape(reference))]"
end


function _format_orbits(data::Dict)
  haskey(data, "orbits") || return "-"
  "[" * join(string.(data["orbits"]), ", ") * "]"
end
