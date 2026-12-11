using YAML: load_file

@testset "Dune reference element" begin
  rules_root = joinpath(@__DIR__, "..", "..", "rules")

  data = load_file(joinpath(rules_root, "compact", "CCGV22", "triangle", "4-6.yml"))
  cqr = CompactQuadratureRule(Float64, data)
  oqr = optimize(cqr)
  qr = expand(oqr)
  @test testQuadratureRule(qr)

  dune_qr = transform(qr, duneReferenceElement(domain(qr)))
  @test testWeights(dune_qr)
  @test testQuadratureRule(dune_qr)

  # transformation to the Dune reference element preserves exactness on all domains
  for file in ("WV15/hexahedron/5-14.yml", "WV15/quadrilateral/11-28.yml",
               "WV15/prism/5-16.yml", "WV15/pyramid/5-15.yml",
               "WV15/tetrahedron/5-14.yml", "WV15/triangle/5-7.yml")
    data = load_file(joinpath(rules_root, "compact", file))
    qr = expand(haskey(data, "weights") ? CompactQuadratureRuleWithWeights(BigFloat, data) : CompactQuadratureRule(BigFloat, data))
    dune_qr = transform(qr, duneReferenceElement(domain(qr)))
    @test testWeights(dune_qr; tol=big"1e-12")
    @test testQuadratureRule(dune_qr; tol=big"1e-12")
  end
end

@testset "Dict of a transformed rule" begin
  rules_root = joinpath(@__DIR__, "..", "..", "rules")
  data = load_file(joinpath(rules_root, "compact", "WV15", "triangle", "5-7.yml"))
  qr = expand(CompactQuadratureRuleWithWeights(BigFloat, data))
  dune_qr = transform(qr, duneReferenceElement(domain(qr)))
  d = Dict(dune_qr; reference="WV15", precision=40)
  @test parse(BigFloat, d["accuracy"]) < big"1e-30"
end
