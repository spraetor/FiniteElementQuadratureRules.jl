
function testWeights(qr::QuadratureRule{Ω,T,P}; tol::Real = sqrt(eps(T))) where {Ω,T,P}
  isapprox(sum(qr.weights), T(volume(qr.ref)), atol=tol)
end

"""
    quadratureAccuracy(qr::QuadratureRule; scaled=false)

Largest error `|Q(φ) - ∫φ|` of the rule over the (complete, total-degree) Jacobi basis
`φ` of its degree, evaluated on the default reference element.

The basis is not normalized: its functions reach values of order `binomial(2p, p)` at
degree `p`, so in a low-precision number type the absolute error is dominated by
rounding. With `scaled=true` each error is divided by `max(1, ∑ᵢ |wᵢ φ(xᵢ)|)`, which
bounds the rounding error of the sum: a correct rule then has a scaled accuracy of a
few `eps(T)` independent of the degree.
"""
function quadratureAccuracy(qr::QuadratureRule{Ω,T,P}; scaled::Bool=false) where {Ω,T,P}
  qr = canonical(qr)
  polyset = JacobiPolySet(T, domain(qr), qr.degree)
  max_error = zero(T)
  for (f, I) in zip(polyset.basis, polyset.integrals)
    terms = qr.weights .* f.(qr.points)
    error = abs(sum(terms) - I)
    if scaled
      error /= max(one(T), sum(abs, terms))
    end
    max_error = max(max_error, error)
  end
  return max_error
end

function testQuadratureRule(qr::QuadratureRule{Ω,T,P}; tol::Real = sqrt(eps(T)), scaled::Bool=false) where {Ω,T,P}
  return quadratureAccuracy(qr; scaled) < tol
end
