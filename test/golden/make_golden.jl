# Write the golden fingerprints of the rule database to `test/golden/rules.tsv`.
#
#   julia --project=. test/golden/make_golden.jl
#
# Run this only when the numerical content of the database changes on purpose (a
# corrected or refined rule, a new rule, a deliberate change of the expansion), and
# commit the updated table together with that change, with a commit message saying why.
include(joinpath(@__DIR__, "fingerprint.jl"))

function make_golden(file::AbstractString=GOLDEN_FILE)
  rows = String[]
  for rel in golden_rule_files()
    push!(rows, golden_row(rel, golden_fingerprint(joinpath(GOLDEN_RULES_ROOT, rel))))
  end
  open(file, "w") do io
    println(io, "# Golden fingerprints of rules/compact, written by test/golden/make_golden.jl.")
    println(io, "# f1..f3: quadrature of fixed test functions (see fingerprint.jl) on the canonical")
    println(io, "# reference element, in $(GOLDEN_PRECISION)-bit BigFloat, $(GOLDEN_DIGITS) significant digits.")
    println(io, join(GOLDEN_COLUMNS, "\t"))
    foreach(r -> println(io, r), rows)
  end
  println("Wrote $(length(rows)) fingerprints to $(file)")
end

if abspath(PROGRAM_FILE) == @__FILE__
  make_golden()
end
