"""
    generate(template::AbstractString, in_dir::AbstractString, out_dir::AbstractString;
             bib=joinpath(@__DIR__, "..", "references.bib"),
             refOut=(domain) -> ReferenceElement(domain),
             filter=(qr) -> true,
             chooser=default_chooser,
             strict=false,
             prefer_higher_degree=true,
             kwargs...)

Read compact quadrature rules from `in_dir`, validate and transform them, select one
representative rule per degree and domain type, and render the selected rules into
output files using `template`.

This is the export-oriented generator used for targets such as the DUNE header files.
Unlike [`generate_rule_overview`](@ref), it does not keep every rule. Instead, after
validation it sorts the rules with `chooser` and keeps only the first rule for each
degree.

Every rule is checked before and after the transformation to `refOut`: the weights
must sum up to the volume of the reference element and the rule must integrate all
polynomials up to its degree exactly (up to a tolerance, relative to the size of the
quadrature sum, see [`quadratureAccuracy`](@ref)). Rules that fail a check are
not exported; a summary of all failures is printed at the end.

Each candidate passed to `filter`'s caller and to `chooser` is a `NamedTuple` with the
fields `qr` (the transformed `QuadratureRule`), `reference` (the bib entry of the
source of the coefficients), `original` (vector of bib entries of the original
publications, possibly empty), `note` (a string or `nothing`), `symmetric` (see
[`isFullySymmetric`](@ref)), and `path`.
For backwards compatibility `candidate[1]` is the quadrature rule.

The templates receive per rule, in addition to the fields of `Dict(qr)`:
- `rule["reference"]`: the formatted source of the coefficients
- `rule["original"]`: vector of formatted original publications. It is empty if
  unknown, or if the original publication is the same as `reference`.
- `rule["note"]`: free-text note, or `nothing`
- `rule["properties"]` additionally contains `"symmetric"` or `"asymmetric"` on simplices
  and cubes (see [`isFullySymmetric`](@ref))
- `rule["reference_key"]`, `rule["original_keys"]`: the corresponding bibtex keys

Keyword arguments:
- `bib`: BibTeX file used to format references included in the generated output
- `refOut`: maps a domain type to the reference element used for the exported rule
- `filter`: predicate deciding whether a validated rule is kept as a candidate
- `chooser`: comparison function used to rank competing rules of the same domain
- `strict`: throw an error if any rule fails the verification
- `prefer_higher_degree`: if a rule of higher degree has at most as many points as the
  rule selected for degree `d`, leave degree `d` empty (`missing`). The templates then
  fall through to the higher-degree rule, e.g. the 14-point degree-5 tetrahedron rule is
  also used for degree 4.
- `kwargs...`: additional key-value pairs forwarded into the rendered template data

Returns a `NamedTuple` with the fields `failures` (vector of `(path, stage)`) and
`selected` (dictionary domain => vector of selected candidates or `missing`).
"""
function generate(
  template::AbstractString,
  in_dir::AbstractString,
  out_dir::AbstractString;
  bib = joinpath(@__DIR__,"..","references.bib"),
  refOut = (domain) -> ReferenceElement(domain),
  filter = (qr)->true,
  chooser = default_chooser,
  strict::Bool = false,
  prefer_higher_degree::Bool = true,
  kwargs...
)
  out_dir = Filesystem.mkpath(out_dir)

  validation_tol(::Type{T}) where {T<:Real} = sqrt(eps(T))
  validation_tol(::Type{BigFloat}) = BigFloat(sqrt(eps(Float64)))

  bibFile = Filesystem.isfile(bib) ? BibParser.parse_file(bib) : Dict()
  missing_keys = Set{String}()
  function lookup(key::AbstractString)
    haskey(bibFile, key) && return bibFile[key]
    push!(missing_keys, key)
    return BibInternal.Entry(key, Dict("_type" => "misc"))
  end

  Candidate = NamedTuple{(:qr, :reference, :original, :note, :symmetric, :path),
                         Tuple{QuadratureRule, BibInternal.Entry, Vector{BibInternal.Entry}, Union{Nothing,String}, Bool, String}}
  qrs = Dict{Symbol, Vector{Candidate}}()
  for Domain in Base.uniontypes(FiniteElementQuadratureRules.AllDomains)
    qrs[Symbol(Domain)] = Candidate[]
  end

  failures = Tuple{String,Symbol}[]
  function check(qr, path, stage)
    tol = validation_tol(ctype(qr))
    if !testWeights(qr; tol)
      println("  -> error($(stage): weights)")
      push!(failures, (path, Symbol(stage, :_weights)))
      return false
    end
    if !testQuadratureRule(qr; tol, scaled=true)
      println("  -> error($(stage): polynomials)")
      push!(failures, (path, Symbol(stage, :_polynomials)))
      return false
    end
    return true
  end

  for (root, _, files) in Filesystem.walkdir(in_dir)
    for file in sort!(collect(f for f in files if endswith(f, ".yml") && !endswith(f, ".opt.yml")))
      path = joinpath(root, file)
      println("Parsing '$(path)'")
      data = YAML.load_file(path)
      cqr = haskey(data, "weights") ? CompactQuadratureRuleWithWeights(BigFloat, data) : CompactQuadratureRule(BigFloat, data)
      qr = expand(cqr)
      check(qr, path, :expand) || continue
      qr = transform(qr, refOut(domain(qr)))
      check(qr, path, :transform) || continue
      if filter(qr)
        reference = rule_reference(data)
        original = [lookup(key) for key in original_references(data)]
        note = haskey(data, "note") && !isnothing(data["note"]) ? string(data["note"]) : nothing
        push!(qrs[Symbol(domaintype(qr))], (qr = qr, reference = lookup(reference), original = original, note = note,
          symmetric = isFullySymmetric(qr) === true, path = path))
      end
    end
  end

  maxdegree = Dict{Symbol, Int}()
  for domain in map(Symbol, Base.uniontypes(FiniteElementQuadratureRules.AllDomains))
    maxdegree[domain] = maximum(rule.qr.degree for rule in qrs[domain]; init=0)
  end

  println("Sorting the quadrature rules")
  selected = Dict{Symbol, Vector{Union{Candidate,Missing}}}()
  for domain in map(Symbol, Base.uniontypes(FiniteElementQuadratureRules.AllDomains))
    sort!(qrs[domain]; lt=chooser)
    sel = Vector{Union{Candidate,Missing}}(missing, maxdegree[domain])
    for rule in qrs[domain]
      degree = rule.qr.degree
      if ismissing(sel[degree])
        sel[degree] = rule
      end
    end
    prefer_higher_degree && _promote_higher_degree!(sel)
    selected[domain] = sel
  end

  tmpl = Template(
    template;
    config=Dict(
      "autoescape" => false,
      "autospace" => false,
      "lstrip_blocks" => false,
      "trim_blocks" => false,
    ),
  )

  println("Generating the output files")
  bibliography(entry) = entry.id in missing_keys ? entry.id : BibFormatter.format(entry, fmt=:text)
  function convert(rule)
    data = Dict(rule.qr; reference=bibliography(rule.reference), kwargs...)
    # Only list original publications that differ from the source of the coefficients
    original = [e for e in rule.original if e.id != rule.reference.id]
    data["original"] = String[bibliography(e) for e in original]
    data["original_keys"] = String[e.id for e in original]
    data["reference_key"] = rule.reference.id
    data["note"] = rule.note
    # mark the symmetry in the property list: "symmetric" (invariant under all
    # renumberings of the vertices) or "asymmetric"; nothing for prisms and pyramids
    symmetric = isFullySymmetric(rule.qr)
    if !isnothing(symmetric)
      data["properties"] = vcat(data["properties"], symmetric ? "symmetric" : "asymmetric")
    end
    data
  end
  passmissing(f) = rule -> ismissing(rule) ? rule : f(rule)
  for domain in Base.uniontypes(FiniteElementQuadratureRules.AllDomains)
    D = Symbol(domain)
    rules = map(passmissing(convert), selected[D])

    data = Dict(
      :domain => uppercasefirst(string(D)),
      :date => Libc.strftime("%Y-%m-%d", time()),
      :dim => dimension(domain),
      :region => uppercasefirst(region(domain)),
      :maxdegree => maxdegree[D],
      :rules => rules,
    )

    extension = Filesystem.splitext(template)[end]
    open(joinpath(out_dir, string(D) * extension), "w") do io
      write(io, tmpl(init=data))
    end
  end

  _print_generate_summary(failures, missing_keys)
  if strict && !isempty(failures)
    error("$(length(failures)) quadrature rule(s) failed the verification")
  end

  return (failures = failures, selected = selected)
end

# Replace the rule selected for degree `d` by nothing (`missing`) if a rule selected for
# a higher degree has at most as many points. On equal number of points the higher
# degree wins. The templates fall through from an empty degree to the next one, which
# is then the rule with the fewest points among all rules of degree ≥ `d`.
function _promote_higher_degree!(sel::AbstractVector)
  best = nothing   # (number of points, degree) of the best rule with degree > d
  for d in reverse(eachindex(sel))
    rule = sel[d]
    ismissing(rule) && continue
    n = length(rule.qr)
    if !isnothing(best) && best[1] <= n
      sel[d] = missing
    else
      best = (n, d)
    end
  end
  sel
end

function _print_generate_summary(failures, missing_keys)
  println("Summary:")
  if isempty(failures)
    println("  all rules passed the verification")
  else
    println("  $(length(failures)) rule(s) failed the verification and were skipped:")
    for (path, stage) in failures
      println("    $(path): $(stage)")
    end
  end
  if !isempty(missing_keys)
    println("  bibtex keys not found in the bibliography: ", join(sort!(collect(missing_keys)), ", "))
  end
end
