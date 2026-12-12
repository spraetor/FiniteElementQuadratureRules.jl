using FiniteElementQuadratureRules
using Test
include(joinpath(@__DIR__, "..", "dune.jl"))
include(joinpath(@__DIR__, "..", "generate_common.jl"))
include(joinpath(@__DIR__, "..", "..", "docs", "generate_rule_overview.jl"))

@testset "FiniteElementQuadratureRulesExportExt.jl" begin
    include("common.jl")
    include("dune.jl")
    include("readme_examples.jl")
end
