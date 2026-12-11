using FiniteElementQuadratureRules
using YAML: load_file
using Printf: @sprintf

# Refine compact rules in high precision: optimize the orbit positions in `BigFloat`
# with `bits` bits of precision, recompute the weights, and re-write the rule with
# `digits` digits. The refinement is recorded in the `note` field of the rule file.
#
# Usage:
#   julia --project rules/refine.jl rules/compact/WV15/triangle/9-19.yml ...

const DEFAULT_BITS = 256
const DEFAULT_DIGITS = 64

_base_rule(rule::CompactQuadratureRule) = rule
_base_rule(rule::CompactQuadratureRuleWithWeights) = CompactQuadratureRule(rule.domain, rule.degree, rule.orbits, rule.positions)

function _with_weights(rule::CompactQuadratureRuleWithWeights, ocqr::CompactQuadratureRule)
  oqr = expand(ocqr)
  CompactQuadratureRuleWithWeights(rule.domain, rule.degree, ocqr.orbits, ocqr.positions, getCompactWeights(oqr, ocqr.orbits))
end
_with_weights(::CompactQuadratureRule, ocqr::CompactQuadratureRule) = ocqr

function refine_rule_file(path::AbstractString; bits::Integer=DEFAULT_BITS, digits::Integer=DEFAULT_DIGITS,
                          maxiters::Integer=200, tol=nothing, dry_run::Bool=false)
  setprecision(BigFloat, bits) do
    tol = isnothing(tol) ? BigFloat(10)^(-digits + 4) : BigFloat(tol)
    data = load_file(path)
    rule = haskey(data, "weights") ? CompactQuadratureRuleWithWeights(BigFloat, data) : CompactQuadratureRule(BigFloat, data)
    before = quadratureAccuracy(expand(rule))

    best = nothing
    for solver in (:lm, :str)
      try
        ocqr = optimize(_base_rule(rule); solver, maxiters)
        acc = quadratureAccuracy(expand(ocqr))
        if isnothing(best) || acc < best[2]
          best = (ocqr, acc, solver)
        end
        acc < tol && break
      catch err
        println("  $(solver): ", sprint(showerror, err))
      end
    end

    if isnothing(best) || !(best[2] < tol)
      println(@sprintf("FAILED    %s  %.3e -> %.3e", path, Float64(before), isnothing(best) ? Inf : Float64(best[2])))
      return (path = path, ok = false, before = before, after = isnothing(best) ? big(Inf) : best[2])
    end

    ocqr, acc, solver = best
    maxdiff = maximum(abs.(ocqr.positions .- _base_rule(rule).positions); init=zero(BigFloat))
    refined = _with_weights(rule, ocqr)
    extra = metadata_fields(data)
    note = "refined in $(bits)-bit BigFloat, stored with $(digits) digits"
    if haskey(extra, "note") && !occursin("refined in", string(extra["note"]))
      note = string(extra["note"]) * "; " * note
    end
    dry_run || write_file(path, refined; reference=rule_reference(data), note, precision=digits, extra_fields=extra)
    println(@sprintf("REFINED   %s  %.3e -> %.3e  (max position change %.3e, %s)", path, Float64(before), Float64(acc), Float64(maxdiff), solver))
    return (path = path, ok = true, before = before, after = acc, maxdiff = maxdiff)
  end
end

if abspath(PROGRAM_FILE) == @__FILE__
  for path in ARGS
    refine_rule_file(path)
  end
end
