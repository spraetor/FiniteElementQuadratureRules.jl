using StaticArrays: SVector

@testset "Geometry" begin

  for Domain in Base.uniontypes(FiniteElementQuadratureRules.AllDomains)
    ref = ReferenceElement(Domain())

    coordVector = [SVector{length(c)+1,Float64}([c;0]) for c in ref.coordinates]
    geo = MultiLinearGeometry(ref, coordVector)

    λ = position(ref,1,0)
    @test geo(λ) ≈ [λ;0]
  end
end
@testset "MultiLinearGeometry maps corners to corners" begin
  for dom in (Quadrilateral(), Hexahedron(), Prism(), Pyramid(), Triangle(), Tetrahedron())
    ref = ReferenceElement(dom)
    d = dimension(dom)
    T = Float64
    # scaled and shifted corners
    target = [SVector{d,T}((c .+ 1) ./ 2) for c in coordinates(ref)]
    geo = MultiLinearGeometry(ref, target)
    for (c, t) in zip(coordinates(ref), target)
      @test geo(SVector{d,T}(c)) ≈ t
    end
  end
end

@testset "canonical rule" begin
  qr = expand(CompactQuadratureRule(Quadrilateral(), 5, [0,1,1], [6.83130051063973225548e-01, 8.81917103688196863500e-01]))
  ref = ReferenceElement(Quadrilateral())
  target = [SVector{2,Float64}((c .+ 1) ./ 2) for c in coordinates(ref)]
  refOut = ReferenceElement(Quadrilateral, target, ref.facets, 1.0)
  qr2 = transform(qr, refOut)
  @test sum(qr2.weights) ≈ 1
  @test quadratureAccuracy(qr2) < 1e-12
  back = canonical(qr2)
  @test all(isapprox.(back.points, qr.points))
  @test back.weights ≈ qr.weights
end
