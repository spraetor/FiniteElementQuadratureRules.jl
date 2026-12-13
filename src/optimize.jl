import NonlinearSolve as NLS

"""
    optimize(qr::CompactQuadratureRule)

Optimize the position of the quadrature points given as symmetric orbits in the
compact rule, by minimizing the quadrature residual on a set of polynomial basis
functions. We use basis functions and their integrals given by a `JacobiPolySet`.

Allowed solvers:
- `:lm`: Levenberg-Marquardt
- `:tr`: TrustRegion
- `:gn`: Gauss-Newton
- `:str`: SimpleTrustRegion

Additional keyword arguments are forwarded to the selected solver constructor.
"""
function optimize(qr::CompactQuadratureRule{Ω,T};
                  maxiters=1_000, show_trace=false, solver=:lm, solver_kwargs...) where {Ω,T}
  domain = qr.domain
  orbits = qr.orbits
  polyset = JacobiPolySet(T, domain, qr.degree)
  b = polyset.integrals

  solver = _nonlinear_solver(T, solver; solver_kwargs...)

  let prob = NLS.NonlinearProblem(_residual, qr.positions, (domain,orbits,polyset,b))
    solve_kwargs = (; maxiters, show_trace = Val(show_trace))
    sol = NLS.solve(prob, solver; solve_kwargs...)
    return CompactQuadratureRule(domain,qr.degree,orbits,sol.u)
  end
end

function _nonlinear_solver(::Type{T}, solver::Symbol; solver_kwargs...) where {T}
  if solver == :lm
    # Work around a LinearSolve QR cache type mismatch for non-BLAS element types
    # (e.g. Float128, Double64) by using Julia's native `\` linsolve path.
    defaults = T <: Union{Float32, Float64} ? (;) : (; linsolve = (\))
    return NLS.LevenbergMarquardt(; defaults..., solver_kwargs...)
  elseif solver == :tr
    return NLS.TrustRegion(; solver_kwargs...)
  elseif solver == :gn
    return NLS.GaussNewton(; solver_kwargs...)
  elseif solver == :str
    return NLS.SimpleTrustRegion(; solver_kwargs...)
  else
    error("Unrecognized solver argument. Use one of {:lm, :tr, :gn, :str}")
  end
end

_nonlinear_solver(::Type, solver; solver_kwargs...) = solver

function optimize(qr::CompactQuadratureRuleWithWeights; kwargs...)
  optimize(CompactQuadratureRule(qr.domain, qr.degree, qr.orbits, qr.positions); kwargs...)
end


"""
  optimize(qr::CompactQuadratureRuleWithWeights)

Optimize the position of the quadrature points given as symmetric orbits in the
compact rule, by minimizing the quadrature residual on a set of polynomial basis
functions. We use basis functions and their integrals given by a `JacobiPolySet`.
"""
# Restrict the arguments given by the vector `r` to the valid range for the
# symmetry orbit `so`.
function _clamporbit(so::SymmetryOrbit, r::AbstractVector)
  return r # TODO
end

# Compute the quadrature residual given by `A_ij * w_j - b_i` with
# - `b_i` the exact integral if the ith basis function pᵢ
# - `w_j` the quadrature weight associated to the jth symmetry orbit
# - `A_ij` the sum ∑ₖ pᵢ(xₖ) for {xₖ} the points in the jth symmetry orbit.
function _residual(positions::AbstractVector{T}, params) where {T}
  domain, orbits, polyset, b = params
  so = symmetryOrbits(T,domain)
  nDifferentWeights = sum(orbits)
  A = zeros(T, length(polyset.basis), nDifferentWeights)

  for i in eachindex(polyset.basis)
    pᵢ = polyset.basis[i]

    j = 1
    l = 1
    for k in eachindex(orbits)     # types of symmetry orbits
      n = args(so[k])              # number of orbital parameters
      for _ = 1:orbits[k]          # number of orbits of this type
        r = view(positions,l:l+n-1)
        # Evaluate on the domain of the reference element.
        points = transformCoordinates(domain, expand(so[k],r))
        A[i,j] = sum(pᵢ.(points))
        l = l + n
        j = j + 1
      end
    end
  end

  w = A\b
  return A*w - b
end


"""
    refine(cqr::CompactQuadratureRule, weights=getCompactWeights(cqr); maxiters=10, tol=nothing)
    refine(cqr::CompactQuadratureRuleWithWeights; kwargs...)

Refine an accurate compact rule to the full precision of its number type `T` by a
Gauss–Newton iteration on the moment equations `∑ⱼ wⱼ ∑_{x ∈ orbitⱼ} φᵢ(x) = ∫φᵢ`,
with the orbit positions and the orbit weights as unknowns.

Each orbit depends only on its own (at most three) parameters, so the Jacobian is
assembled orbit by orbit with central differences in the working precision. This is
much cheaper than [`optimize`](@ref), which differentiates through a least-squares
solve for the weights, but it needs a good starting point: each step roughly doubles
the number of correct digits.

Works with any real number type supported by the package, e.g. `BigFloat` or
`MultiFloats.Float64x4`. Returns a `CompactQuadratureRuleWithWeights{Ω,T}`.
"""
function refine(cqr::CompactQuadratureRule{Ω,T}, weights::AbstractVector=getCompactWeights(cqr);
                maxiters::Integer=10, tol=nothing) where {Ω,T}
  domain, orbits = cqr.domain, cqr.orbits
  tol = isnothing(tol) ? 100 * eps(T) : T(tol)
  polyset = JacobiPolySet(T, domain, cqr.degree)
  b = polyset.integrals
  so = symmetryOrbits(T, domain)
  basis = polyset.basis

  # (orbit type, range of its parameters) for every orbit
  blocks = Tuple{Int,UnitRange{Int}}[]
  l = 1
  for k in eachindex(orbits), _ in 1:orbits[k]
    n = args(so[k])
    push!(blocks, (k, l:l+n-1))
    l += n
  end
  @assert l - 1 == length(cqr.positions)
  @assert length(weights) == length(blocks)

  orbitsum(k, r) = let pts = transformCoordinates(domain, expand(so[k], r))
    T[sum(φ(x) for x in pts) for φ in basis]
  end

  # compact weights are stored relative to the domain (see `transformWeights`)
  scale = transformWeights(domain, T[one(T)])[1]
  p = T.(cqr.positions)
  w = T.(weights) .* scale

  # A general point of a simplex is stored by all its barycentric coordinates, which
  # are not constrained to sum to one. That direction does not move the point, so the
  # Jacobian would be singular: normalize these orbits and keep the first coordinate
  # as a dependent variable.
  dependent = falses(length(p))
  if domain isa AbstractSimplex
    for (k, rng) in blocks
      λ = expand(so[k], view(p, rng))
      length(λ) == 1 && length(rng) == length(λ[1]) || continue
      x = transformCoordinates(domain, [SVector{length(rng),T}(p[rng])])[1]
      p[rng] = collect(barycentricCoordinates(domain, x))
      dependent[first(rng)] = true
    end
  end
  free = findall(!, dependent)
  column = zeros(Int, length(p))
  column[free] = eachindex(free)
  _onsimplex!(pp, rng) = if dependent[first(rng)]
    pp[1] = one(T) - sum(@view pp[2:end])
  end

  np = length(free)
  h = cbrt(eps(T))
  for _ in 1:maxiters
    A = reduce(hcat, [orbitsum(k, view(p, rng)) for (k, rng) in blocks])
    F = A * w - b
    maximum(abs, F) <= tol && break

    J = zeros(T, length(b), np + length(w))
    for (j, (k, rng)) in enumerate(blocks)
      for c in rng
        dependent[c] && continue
        pp = p[rng]
        pp[c - first(rng) + 1] += h
        _onsimplex!(pp, rng)
        fp = orbitsum(k, pp)
        pp[c - first(rng) + 1] -= 2h
        _onsimplex!(pp, rng)
        fm = orbitsum(k, pp)
        J[:, column[c]] = w[j] .* (fp .- fm) ./ (2h)
      end
      J[:, np + j] = A[:, j]
    end
    δ = J \ F
    p[free] .-= δ[1:np]
    w .-= δ[np+1:end]
    for (_, rng) in blocks
      _onsimplex!(view(p, rng), rng)
    end
  end
  CompactQuadratureRuleWithWeights(domain, cqr.degree, copy(orbits), p, w ./ scale)
end

refine(cqr::CompactQuadratureRuleWithWeights; kwargs...) =
  refine(CompactQuadratureRule(cqr.domain, cqr.degree, cqr.orbits, cqr.positions), cqr.weights; kwargs...)
