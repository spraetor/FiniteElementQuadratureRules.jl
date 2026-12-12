using FiniteElementQuadratureRules
using YAML: load_file
using Printf: @sprintf

# Refine compact rules to high precision with a Gauss–Newton iteration on the moment
# equations (see `refine`), and re-write them with `digits` digits. The refinement is
# recorded in the `note` field of the rule file.
#
# If MultiFloats.jl is available, the iteration runs in `Float64x4` (~64 digits, much
# faster than BigFloat) and is finished by a few steps in `BigFloat`. The Jacobian is
# approximated by finite differences, so the attainable residual is about eps^(2/3) of
# the working type: 256 bits suffice for well-conditioned rules, 512 bits (the default,
# or set `REFINE_BITS`) reach ~1e-99 also for the harder ones. Use the environment in
# this directory to get MultiFloats:
#
#   julia --project=rules -e 'using Pkg; Pkg.instantiate()'
#   julia --project=rules rules/refine.jl rules/compact/WV15/triangle/9-19.yml ...

const DEFAULT_BITS = parse(Int, get(ENV, "REFINE_BITS", "512"))
const DEFAULT_DIGITS = 64

const MULTIFLOAT_TYPE = try
  @eval import MultiFloats
  MultiFloats.Float64x4
catch
  nothing
end

_converted(rule::CompactQuadratureRuleWithWeights, ::Type{T}) where {T} =
  CompactQuadratureRuleWithWeights(rule.domain, rule.degree, rule.orbits, T.(rule.positions), T.(rule.weights))
_converted(rule::CompactQuadratureRule, ::Type{T}) where {T} =
  CompactQuadratureRule(rule.domain, rule.degree, rule.orbits, T.(rule.positions))

# A refinement may improve the quality (e.g. move a point that was outside by rounding
# strictly inside), but must not make it worse.
const _LOCATION_RANK = Dict('O' => 0, 'B' => 1, 'I' => 2)
function _quality_ok(before::Symbol, after::Symbol)
  b, a = string(before), string(after)
  (a[1] == 'P' || b[1] == 'N') && _LOCATION_RANK[a[2]] >= _LOCATION_RANK[b[2]]
end

_positions_change(a, b) = maximum(abs.(BigFloat.(a.positions) .- BigFloat.(b.positions)); init=zero(BigFloat))

function refine_rule_file(path::AbstractString; bits::Integer=DEFAULT_BITS, digits::Integer=DEFAULT_DIGITS,
                          tol=nothing, max_change=big"1e-12", dry_run::Bool=false, work_type=MULTIFLOAT_TYPE)
  setprecision(BigFloat, bits) do
    tol = isnothing(tol) ? BigFloat(10)^(-digits + 4) : BigFloat(tol)
    data = load_file(path)
    rule = haskey(data, "weights") ? CompactQuadratureRuleWithWeights(BigFloat, data) : CompactQuadratureRule(BigFloat, data)
    qr0 = expand(rule)
    before = quadratureAccuracy(qr0)

    t = @elapsed begin
      refined = if isnothing(work_type)
        refine(rule)
      else
        fast = refine(_converted(rule, work_type))
        refine(_converted(fast, BigFloat); maxiters=4, tol=BigFloat(10)^(-digits - 8))
      end
    end
    qr = expand(refined)
    after = quadratureAccuracy(qr)
    change = _positions_change(rule, refined)

    # Accept only a converged refinement that keeps the rule's character and stays close
    # to the given positions. The positions can be much less accurate than the moment
    # residual suggests (ill-conditioning), but a Newton iteration started that close
    # cannot jump to a different solution.
    ok = after < tol && _quality_ok(getQuality(qr0), getQuality(qr)) && change <= max_change
    if !ok
      println(@sprintf("FAILED    %s  %.3e -> %.3e  (max position change %.3e, %s -> %s, %.1f s)",
        path, Float64(before), Float64(after), Float64(change), getQuality(qr0), getQuality(qr), t))
      return (path = path, ok = false, before = before, after = after, change = change)
    end

    extra = metadata_fields(data)
    note = "refined in $(bits)-bit BigFloat, stored with $(digits) digits"
    if haskey(extra, "note") && !occursin("refined in", string(extra["note"]))
      note = string(extra["note"]) * "; " * note
    end
    dry_run || write_file(path, refined; reference=rule_reference(data), note, precision=digits, extra_fields=extra)
    println(@sprintf("REFINED   %s  %.3e -> %.3e  (max position change %.3e, %.1f s)",
      path, Float64(before), Float64(after), Float64(change), t))
    flush(stdout)
    return (path = path, ok = true, before = before, after = after, change = change)
  end
end

if abspath(PROGRAM_FILE) == @__FILE__
  isnothing(MULTIFLOAT_TYPE) && println("MultiFloats.jl not available, refining in BigFloat")
  for path in ARGS
    refine_rule_file(path)
  end
end
