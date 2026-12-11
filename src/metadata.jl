"""
Fields of a rule file that are derived from, or define, the numerical rule itself.
Every other field (for example `original`, `note`, or project-specific keys) is
metadata that has to be carried along unchanged when a rule is re-written.
"""
const RULE_DATA_FIELDS = (
  "reference", "region", "dim", "degree", "quality", "accuracy",
  "properties", "coordinates", "weights", "orbits", "positions",
)

"""
    metadata_fields(data::AbstractDict)

Return all fields of a parsed rule file that are not part of the numerical rule data,
e.g. `original`, `note`, or any unknown key. Pass the result as `extra_fields` to
[`write_file`](@ref) to preserve these fields when re-writing a rule.
"""
function metadata_fields(data::AbstractDict)
  Dict{String,Any}(string(k) => v for (k, v) in pairs(data) if !(string(k) in RULE_DATA_FIELDS))
end

_original_list(::Nothing) = String[]
_original_list(s::AbstractString) = isempty(strip(s)) ? String[] : [String(strip(s))]
_original_list(v::AbstractVector) = String[String(strip(string(x))) for x in v if !isnothing(x) && !isempty(strip(string(x)))]

"""
    original_references(data::AbstractDict)

Return the bibtex keys of the original publication(s) of a rule, as stored in the
optional field `original`. The field may be a single string or a list of strings.
An empty vector is returned if the field is missing, meaning "not known yet".
"""
original_references(data::AbstractDict) = _original_list(get(data, "original", nothing))

"""
    rule_reference(data::AbstractDict)

Return the bibtex key of the publication the stored coefficients are taken from
(the field `reference`), or `"unknown"`.
"""
rule_reference(data::AbstractDict) = haskey(data, "reference") ? string(data["reference"]) : "unknown"

# Merge the attribution fields `original` and `note` into `data`. A value of `nothing`
# keeps what is already present in `data` (e.g. from `extra_fields`); an empty value
# removes the field.
function _set_attribution!(data::AbstractDict, original, note)
  if !isnothing(original)
    data["original"] = original
  end
  if haskey(data, "original")
    list = _original_list(data["original"])
    isempty(list) ? delete!(data, "original") : (data["original"] = list)
  end
  if !isnothing(note)
    data["note"] = note
  end
  if haskey(data, "note") && (isnothing(data["note"]) || isempty(strip(string(data["note"]))))
    delete!(data, "note")
  elseif haskey(data, "note")
    data["note"] = string(data["note"])
  end
  data
end
