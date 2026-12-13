using StaticArrays: SVector
using Random: Random, shuffle

@testset "Triangle symmetry orbits" begin
  orbits = symmetryOrbits(Float64, Triangle())

  @test length(orbits) == 8
  @test args.(orbits) == [0, 1, 2, 2, 2, 2, 2, 3]
  @test length.(orbits) == [1, 3, 6, 3, 2, 2, 2, 1]

  p = SVector(0.2, 0.3)
  c = 1.0 - sum(p)

  @test expand(orbits[5], p) == SVector(
    SVector(0.2, 0.3, c),
    SVector(0.3, 0.2, c),
  )
  @test expand(orbits[6], p) == SVector(
    SVector(0.2, 0.3, c),
    SVector(c, 0.3, 0.2),
  )
  @test expand(orbits[7], p) == SVector(
    SVector(0.2, 0.3, c),
    SVector(0.2, c, 0.3),
  )
end

@testset "Orbit detection" begin
  domain = Triangle()
  points = [
    SVector(0.1, 0.2, 0.7),
    SVector(0.1, 0.7, 0.2),
    SVector(0.4, 0.3, 0.3),
  ]
  weights = [0.125, 0.125, 0.2]

  detected = detectSymmetryOrbits(domain, points;
    weights=weights,
    candidate_orbits=[7, 8])

  @test detected.orbits == [0, 0, 0, 0, 0, 0, 1, 1]
  @test detected.positions ≈ [0.1, 0.2, 0.4, 0.3, 0.3]
  @test detected.weights ≈ [0.125, 0.2]

  asymmetric = detectSymmetryOrbits(domain, points;
    candidate_orbits=[8])
  @test asymmetric.orbits == [0, 0, 0, 0, 0, 0, 0, 3]
  @test length(asymmetric.positions) == 9
end

@testset "Hexahedron identity orbit" begin
  orbits = symmetryOrbits(Float64, Hexahedron())

  @test length(orbits) == 8
  @test args.(orbits) == [0, 1, 1, 1, 2, 2, 3, 3]
  @test length.(orbits) == [1, 6, 8, 12, 24, 24, 48, 1]

  p = SVector(0.2, -0.3, 0.4)
  @test expand(orbits[8], p) == [SVector(0.2, -0.3, 0.4)]
  @test compact(orbits[8], p) == (0.2, -0.3, 0.4)
end

# Random, distinct orbit parameters for which all orbit points lie inside the domain
# and the orbit is not degenerate.
function _orbit_params(rng, ::Type{T}, Ω, k, n) where {T}
  r = sort(T(1)/20 .+ T(3)/20 .* rand(rng, T, n))        # barycentric values in (0.05, 0.2)
  if Ω isa Union{Line,Quadrilateral,Hexahedron}
    r = T(1)/10 .+ T(8)/10 .* rand(rng, T, n)            # Cartesian values in (0.1, 0.9)
  elseif Ω isa Prism && n >= 1 && k in (2, 4, 6)
    r[end] = T(1)/10 + T(8)/10 * rand(rng, T)            # axial coordinate
  elseif Ω isa Pyramid
    r[end] = -T(1)/2 + T(6)/10 * rand(rng, T)            # height in (-0.5, 0.1)
  end
  return r
end

_sameset(A, B, tol) = length(A) == length(B) &&
  all(any(maximum(abs, a - b) <= tol for b in B) for a in A)

@testset "compact ∘ expand round trip ($T)" for T in (Float64, BigFloat)
  rng = Random.MersenneTwister(42)
  tol = sqrt(eps(T))
  for Ω in (Point(), Line(), Triangle(), Quadrilateral(), Tetrahedron(), Hexahedron(), Prism(), Pyramid())
    for (k, so) in enumerate(symmetryOrbits(T, Ω)), _ in 1:5
      params = _orbit_params(rng, T, Ω, k, args(so))
      points = collect(expand(so, params))
      # every point of the orbit must give parameters that reproduce the whole orbit
      for x in points
        @test _sameset(collect(expand(so, collect(compact(so, x)))), points, tol)
      end
    end
  end
end

@testset "Orbit detection with arbitrary point order" begin
  rng = Random.MersenneTwister(7)
  sos = symmetryOrbits(Float64, Hexahedron())
  points = shuffle(rng, collect(expand(sos[5], [0.3, 0.7])))   # orbit (a,b,0), issue #12
  detected = detectSymmetryOrbits(Hexahedron(), points)
  @test detected.orbits == [0, 0, 0, 0, 1, 0, 0, 0]
  @test sort(detected.positions) ≈ [0.3, 0.7]

  sos = symmetryOrbits(Float64, Tetrahedron())
  points = shuffle(rng, collect(expand(sos[4], [0.1, 0.2])))   # orbit S211
  detected = detectSymmetryOrbits(Tetrahedron(), points)
  @test detected.orbits == [0, 0, 0, 1, 0]
end
