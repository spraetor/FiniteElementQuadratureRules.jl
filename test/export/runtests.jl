# Tests of the export extension (requires BibFormatter, BibInternal, BibParser, OteraEngine).
# Run with:
#   julia --project=test/export -e 'using Pkg; Pkg.instantiate(); include("test/export/runtests.jl")'
using FiniteElementQuadratureRules
using BibFormatter, BibInternal, BibParser, OteraEngine
using Test
import YAML

const ROOT = joinpath(@__DIR__, "..", "..")

@testset "Export extension" begin
  @testset "generate DUNE headers" begin
    # A small input set covering rules with and without `original`
    mktempdir() do dir
      in_dir = joinpath(dir, "rules")
      mkpath(in_dir)
      for f in ("WV15/triangle/1-1.yml", "WV15/triangle/2-3.yml", "Pap15/triangle/analytic_5-7.yml",
                "WV15/triangle/5-7.yml", "Gat88/triangle/7-12.yml", "WV15/tetrahedron/2-4.yml",
                "WV15/tetrahedron/3-8.yml", "WV15/hexahedron/3-6.yml", "WV15/quadrilateral/11-28.yml")
        target = joinpath(in_dir, replace(f, "/" => "_"))
        cp(joinpath(ROOT, "rules", "compact", f), target)
      end
      # a rule whose degree is wrong must be detected and skipped
      broken = YAML.load_file(joinpath(in_dir, "WV15_triangle_2-3.yml"))
      broken["degree"] = 3
      write_file(joinpath(in_dir, "broken_3-3.yml"), broken)

      unknown = YAML.load_file(joinpath(in_dir, "WV15_tetrahedron_3-8.yml"))
      unknown["original"] = ["NoSuchKey99"]
      write_file(joinpath(in_dir, "WV15_tetrahedron_3-8.yml"), unknown)

      out_dir = joinpath(dir, "dune")
      res = generate(joinpath(ROOT, "ext", "dune.templ.hh"), in_dir, out_dir;
        refOut = duneReferenceElement, filter = isPI, precision = 34)

      @test length(res.failures) == 1
      @test endswith(res.failures[1][1], "broken_3-3.yml")
      @test res.failures[1][2] == :expand_polynomials

      # oldest original wins among identical rules: Rad48 for the 7-point rule
      tri = res.selected[:triangle]
      @test [e.id for e in tri[5].original] == ["Rad48"]
      @test ismissing(tri[3])  # no degree-3 rule in the input set (degree 3 entry was broken)

      text = read(joinpath(out_dir, "triangle.hh"), String)
      @test occursin("// Rule from: J. Radon", text)
      @test occursin("// Coefficients from:", text)
      @test occursin("// Source: K. Gatermann", text)   # original == reference
      @test occursin("Rule from: A. H. Stroud", text)
      @test occursin("// Rule from: NoSuchKey99", read(joinpath(out_dir, "tetrahedron.hh"), String))
      for D in ("triangle", "tetrahedron", "hexahedron", "quadrilateral")
        @test isfile(joinpath(out_dir, D * ".hh"))
      end
    end
  end

  @testset "prefer higher degree" begin
    mktempdir() do dir
      in_dir = joinpath(dir, "rules"); mkpath(in_dir)
      for f in ("JS21/tetrahedron/4-14.yml", "WV15/tetrahedron/5-14.yml", "WV15/tetrahedron/3-8.yml")
        cp(joinpath(ROOT, "rules", "compact", f), joinpath(in_dir, replace(f, "/" => "_")))
      end
      res = generate(joinpath(ROOT, "ext", "dune.templ.hh"), in_dir, joinpath(dir, "out");
        refOut = duneReferenceElement, filter = isPI, precision = 34)
      tet = res.selected[:tetrahedron]
      @test ismissing(tet[4])
      @test tet[5].qr.degree == 5
      @test tet[3].qr.degree == 3
      text = read(joinpath(dir, "out", "tetrahedron.hh"), String)
      # case 4 falls through to case 5
      @test occursin(r"case 4:\s*case 5:", text)

      res = generate(joinpath(ROOT, "ext", "dune.templ.hh"), in_dir, joinpath(dir, "out2");
        refOut = duneReferenceElement, filter = isPI, precision = 34, prefer_higher_degree = false)
      @test res.selected[:tetrahedron][4].qr.degree == 4
    end
  end

  @testset "default_chooser" begin
    e(id, year) = BibInternal.Entry(id, Dict("_type" => "article", "year" => string(year), "title" => "t", "journal" => "j", "author" => "A. B"))
    file = joinpath(ROOT, "rules", "compact", "WV15", "triangle", "5-7.yml")
    qr = expand(CompactQuadratureRuleWithWeights(BigFloat, YAML.load_file(file)))
    a = (qr = qr, reference = e("WV15", 2015), original = [e("Rad48", 1948)], note = nothing, path = "b")
    b = (qr = qr, reference = e("Pap15", 2015), original = BibInternal.Entry[], note = nothing, path = "a")
    c = (qr = qr, reference = e("LJ75", 1975), original = BibInternal.Entry[], note = nothing, path = "c")
    @test default_chooser(a, b)
    @test !default_chooser(b, a)
    @test default_chooser(a, c)
    @test default_chooser(c, b)
    @test sort([b, c, a]; lt = default_chooser) == [a, c, b]

    # full symmetry wins over an older publication
    s = (qr = qr, reference = e("WV15", 2015), original = BibInternal.Entry[], note = nothing, symmetric = true, path = "d")
    n = (qr = qr, reference = e("Rad48", 1948), original = BibInternal.Entry[], note = nothing, symmetric = false, path = "a")
    @test default_chooser(s, n)
    @test !default_chooser(n, s)
  end

  @testset "isFullySymmetric" begin
    sym = expand(CompactQuadratureRuleWithWeights(BigFloat, YAML.load_file(joinpath(ROOT, "rules", "compact", "WV15", "triangle", "5-7.yml"))))
    asym = expand(CompactQuadratureRuleWithWeights(BigFloat, YAML.load_file(joinpath(ROOT, "rules", "compact", "LL24", "triangle", "gauss", "gauss_3-4.yml"))))
    @test isFullySymmetric(sym)
    @test isFullySymmetric(transform(sym, duneReferenceElement(Triangle())))
    @test !isFullySymmetric(asym)
  end
end
