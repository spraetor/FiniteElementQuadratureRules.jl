# Transform a quadrature rule between reference elements
function transform(qr::QuadratureRule{Ω,T,P}, refOut::ReferenceElement) where {Ω,T,P}
  @assert domain(qr) == domain(refOut)
  if qr.ref == refOut
    return qr
  end

  Ref = typeof(qr.ref)
  refOutT = Ref(refOut)
  geo = MultiLinearGeometry(qr.ref, coordinates(refOutT))
  volIn = volume(qr.ref)
  volOut = volume(refOutT)

  QuadratureRule(refOutT, qr.degree,
    map(geo, qr.points),
    map(w -> w*volOut/volIn, qr.weights),
    qr.properties)
end

# Compute the affine map `x ↦ A*x + b` that maps the corners of `refIn` onto the corners
# of `refOut` (in the same order). Returns `nothing` if the corners are not related
# by an affine map.
function _affine_map(::Type{T}, refIn::ReferenceElement, refOut::ReferenceElement) where {T<:Real}
  d = dimension(refIn)
  cin = coordinates(refIn)
  cout = coordinates(refOut)
  @assert length(cin) == length(cout)
  d == 0 && return (zeros(T,0,0), zeros(T,0))
  # least-squares fit of [A b] on all corners, then check the residual
  X = T[ (j <= d ? T(cin[i][j]) : one(T)) for i in eachindex(cin), j in 1:d+1 ]
  Y = T[ T(cout[i][j]) for i in eachindex(cout), j in 1:d ]
  M = X \ Y
  maximum(abs.(X*M - Y)) <= sqrt(eps(T)) * max(one(T), maximum(abs.(Y))) || return nothing
  A = permutedims(M[1:d, :])
  b = M[d+1, :]
  return (A, b)
end

"""
    canonical(qr::QuadratureRule)

Map a quadrature rule defined on an arbitrary reference element back to the default
reference element of its domain, i.e., `ReferenceElement(domain(qr))`. This requires
that the two reference elements are related by an affine map, which is the case for
all reference-element conventions in use (e.g. the DUNE convention).
"""
function canonical(qr::QuadratureRule{Ω,T,P}) where {Ω,T,P}
  ref = ReferenceElement(domain(qr))
  coordinates(qr.ref) == coordinates(ref) && return qr

  map = _affine_map(T, qr.ref, ref)
  isnothing(map) && error("Reference element of the quadrature rule is not an affine image of the default reference element.")
  A, b = map
  refT = ReferenceElement{Ω,T,P}(ref)
  scale = T(volume(ref)) / T(volume(qr.ref))
  QuadratureRule(refT, qr.degree,
    P[ P(A * p + b) for p in qr.points ],
    T[ w * scale for w in qr.weights ],
    qr.properties)
end
