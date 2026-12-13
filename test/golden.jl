using Test
include(joinpath(@__DIR__, "golden", "fingerprint.jl"))

# The numerical content of every rule file must match the golden fingerprints. If a
# change of the database or of the expansion is intended, regenerate the table with
# `julia --project=. test/golden/make_golden.jl` and commit it with that change.
@testset "Golden fingerprints" begin
  golden = read_golden()
  files = golden_rule_files()

  @testset "same set of rule files" begin
    missing_in_golden = setdiff(files, keys(golden))
    missing_on_disk = setdiff(keys(golden), files)
    isempty(missing_in_golden) || @info "Rule files without a golden fingerprint" missing_in_golden
    isempty(missing_on_disk) || @info "Golden fingerprints without a rule file" missing_on_disk
    @test isempty(missing_in_golden)
    @test isempty(missing_on_disk)
  end

  failures = String[]
  for rel in files
    haskey(golden, rel) || continue
    ref = golden[rel]
    fp = golden_fingerprint(joinpath(GOLDEN_RULES_ROOT, rel))
    ok = fp.domain == ref.domain && fp.degree == ref.degree && fp.npoints == ref.npoints &&
         fp.quality == ref.quality &&
         all(golden_reldiff(a, b) <= GOLDEN_RTOL for (a, b) in zip(fp.f, ref.f))
    ok || push!(failures, rel)
  end
  isempty(failures) || @info "Rules that differ from the golden fingerprints" failures
  @test isempty(failures)
end
