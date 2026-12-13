using YAML
using Base: Filesystem

@testset "Compact rules" begin
  rules_root = joinpath(@__DIR__, "..", "rules", "compact")

  # rules whose data is known to be wrong; they are not exported (see `generate`)
  known_broken = Set([
    "LL24/triangle/hierarchic-gauss-lobatto/hgl_n15_nh5_11-57.yml",
    "LL24/triangle/hierarchic-gauss-lobatto/hgl_n20_nh8_15-93.yml",
    "LL24/triangle/hierarchic-gauss-lobatto/hgl_n26_nh8_14-110.yml",
    "XG10/hexahedron/5-13.yml",
  ])

  for (root, _, files) in Filesystem.walkdir(rules_root)
    for file in (f for f in files if endswith(f, ".yml"))
      occursin(".opt.yml", file) && continue
      data = YAML.load_file(joinpath(root, file))
      qr = if haskey(data, "coordinates")
        QuadratureRule(Float64, data)
      elseif haskey(data, "weights")
        expand(CompactQuadratureRuleWithWeights(Float64, data))
      else
        expand(CompactQuadratureRule(Float64, data))
      end

      # the Jacobi basis is not normalized, so compare relative to the size of the sum
      tol = sqrt(eps(Float64))
      @test testWeights(qr; tol)
      if relpath(joinpath(root, file), rules_root) in known_broken
        @test_broken testQuadratureRule(qr; tol, scaled=true)
      else
        @test testQuadratureRule(qr; tol, scaled=true)
      end
    end
  end
end
