using FiniteElementQuadratureRules
using YAML: load_file
using Printf: @sprintf

# Re-express triangle rules that are stored with less symmetric orbits (e.g. as a list of
# general points) by the fully symmetric orbits S3, S21 and S111, if the rule is fully
# symmetric: every point must belong to a complete orbit of the symmetry group of the
# triangle whose points carry the same weight, up to `tol`.
#
# A rule that is not fully symmetric is left unchanged. The rewritten rule has the
# accuracy of the published data; refine it afterwards (see `refine.jl`), which then
# keeps the symmetry exactly:
#
#   julia --project=rules rules/symmetrize.jl rules/compact/LL24/triangle/gauss/*.yml

const NOTE = "symmetry orbits detected from the published points"

_perms(λ) = [λ[[i, j, k]] for (i, j, k) in ((1,2,3), (1,3,2), (2,1,3), (2,3,1), (3,1,2), (3,2,1))]

function _distinct(vs, tol)
  out = eltype(vs)[]
  for v in vs
    any(maximum(abs, v - u) <= tol for u in out) || push!(out, v)
  end
  out
end

"""
    fully_symmetric_orbits(λs, ws; tol)

Group the barycentric points `λs` with weights `ws` into full orbits of the triangle's
symmetry group. Returns `(orbits, positions, weights)` in the compact format, or
`nothing` if the rule is not fully symmetric.
"""
function fully_symmetric_orbits(λs::AbstractVector, ws::AbstractVector; tol)
  T = eltype(ws)
  used = falses(length(λs))
  groups = (S3 = T[], S21 = Vector{T}[], S111 = Vector{T}[])
  weights = (S3 = T[], S21 = T[], S111 = T[])
  for i in eachindex(λs)
    used[i] && continue
    members = Int[]
    for q in _distinct(_perms(λs[i]), tol)
      j = findfirst(k -> !used[k] && k ∉ members && maximum(abs, λs[k] - q) <= tol &&
                         abs(ws[k] - ws[i]) <= tol * abs(ws[i]), eachindex(λs))
      isnothing(j) && return nothing
      push!(members, j)
    end
    used[members] .= true
    w = sum(ws[members]) / length(members)
    λ = sort(λs[i])
    if length(members) == 1
      push!(groups.S3, w); push!(weights.S3, w)
    elseif length(members) == 3
      # S21: (a, a, 1-2a); the repeated value is the middle one of the sorted coordinates
      push!(groups.S21, [λ[2]]); push!(weights.S21, w)
    else
      push!(groups.S111, [λ[1], λ[2]]); push!(weights.S111, w)
    end
  end
  orbits = [length(groups.S3), length(groups.S21), length(groups.S111), 0, 0, 0, 0, 0]
  positions = vcat(T[], groups.S21..., groups.S111...)
  (orbits = orbits, positions = positions, weights = vcat(weights.S3, weights.S21, weights.S111))
end

function symmetrize_rule_file(path::AbstractString; tol=1e-10, dry_run::Bool=false)
  setprecision(BigFloat, 256) do
    data = load_file(path)
    (data["region"] == "simplex" && data["dim"] == 2) || return :skipped
    any(!iszero, data["orbits"][4:end]) || return :symmetric
    rule = haskey(data, "weights") ? CompactQuadratureRuleWithWeights(BigFloat, data) : CompactQuadratureRule(BigFloat, data)
    qr = expand(rule)
    λs = [collect(barycentricCoordinates(Triangle(), x)) for x in qr.points]
    ws = qr.weights ./ 2   # compact weights are relative to the area of the triangle (see `transformWeights`)
    sym = fully_symmetric_orbits(λs, ws; tol=BigFloat(tol))
    isnothing(sym) && return :asymmetric

    new = CompactQuadratureRuleWithWeights(Triangle(), rule.degree, sym.orbits, sym.positions, sym.weights)
    before, after = quadratureAccuracy(qr; scaled=true), quadratureAccuracy(expand(new); scaled=true)
    if after > max(100 * before, big"1e-10")
      println(@sprintf("FAILED      %s  %.3e -> %.3e", path, Float64(before), Float64(after)))
      return :failed
    end
    dry_run || write_file(path, new; reference=rule_reference(data), note=NOTE, precision=32,
                          extra_fields=delete!(metadata_fields(data), "note"))
    println(@sprintf("SYMMETRIZED %s  %s -> %s", path, data["orbits"], sym.orbits))
    return :symmetrized
  end
end

if abspath(PROGRAM_FILE) == @__FILE__
  for path in ARGS
    symmetrize_rule_file(path)
  end
end
