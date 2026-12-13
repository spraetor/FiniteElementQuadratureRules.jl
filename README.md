# FiniteElementQuadratureRules

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://spraetor.github.io/FiniteElementQuadratureRules.jl/stable/)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://spraetor.github.io/FiniteElementQuadratureRules.jl/dev/)
[![Build Status](https://github.com/spraetor/FiniteElementQuadratureRules.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/spraetor/FiniteElementQuadratureRules.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/spraetor/FiniteElementQuadratureRules.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/spraetor/FiniteElementQuadratureRules.jl)

This julia package allows to transform compact quadrature rules, given in terms of symmetric orbits of points inside reference domains, like simplices and cubes, into full sets of quadrature points and weights. Additionally, the package provides utilities to improve the accuracy of given quadrature rules, by running an optimizer with high floating point accuracy, starting from the given set of points as initial condition.

## Installation
`FiniteElementQuadratureRules` is not yet registered. It can be installed directly from GitHub.

```julia
using Pkg

Pkg.add(url="https://github.com/spraetor/FiniteElementQuadratureRules.jl")
```

## Optional Export Extension
Template-based exporters and bibliography-aware helpers are provided through an optional
package extension. That keeps the core package free of `Bib*` and template-engine
dependencies.

To use the export helpers, install the optional dependencies and load them together with
`FiniteElementQuadratureRules`:

```julia
using Pkg
Pkg.add(url="https://github.com/spraetor/BibFormatter.jl")
Pkg.add("BibInternal")
Pkg.add("BibParser")
Pkg.add("OteraEngine")
Pkg.add(url="https://github.com/spraetor/FiniteElementQuadratureRules.jl")
```

## Main workflow for FE library developers
The main purpose of this repository is to help finite-element library developers maintain quadrature-rule tables in their own code base:

1. Read compact rules from `rules/compact/...`.
2. Expand them to full coordinates and weights.
3. Transform those rules to the reference-element convention used by your FE library.
4. Generate library-specific source/header files from a template.

The package includes a generator template for Dune: `dune.templ.hh`.

## Expand compact rules
A compact rule encodes symmetric orbits plus orbit parameters. Expanding it yields explicit quadrature coordinates and weights.

Example:

```julia
using FiniteElementQuadratureRules
using YAML: load_file, write_file

data = load_file("rules/compact/CCGV22/triangle/4-6.yml")
cqr = CompactQuadratureRule(BigFloat, data)
qr = expand(cqr)

mkpath("rules/expanded/CCGV22/triangle")
write_file("rules/expanded/CCGV22/triangle/4-6.yml", Dict(qr; reference=data["reference"]))
```

## Transform to another reference-element convention
Different FE libraries use different reference-element coordinate systems. Use `transform` to map one convention to another.

For the Dune reference element, either load the optional dependencies to activate the
extension automatically, or use the helper file in `ext/dune.jl` from a checkout of this
repository:

Example (transforming to Dune coordinates):

```julia
using FiniteElementQuadratureRules
using YAML: load_file
include("ext/dune.jl")

data = load_file("rules/compact/CCGV22/triangle/4-6.yml")
qr = expand(CompactQuadratureRule(Float64, data))

ref_dune = duneReferenceElement(domain(qr))
qr_dune = transform(qr, ref_dune)
```

## Generate FE-library specific code from templates
The `generate` and `generate_rule_overview` helpers are provided by the optional export
extension.

Example for Dune headers:

```julia
using FiniteElementQuadratureRules
using BibFormatter
using BibInternal
using BibParser
using OteraEngine

generate("ext/dune.templ.hh", "rules/compact/CCGV22/", "dune/"; refOut=duneReferenceElement, precision=64)
```

This creates one output file per domain in `dune/` (e.g. `triangle.hh`, `tetrahedron.hh`).

Every rule is verified before and after the transformation to the target reference
element (sum of weights and exactness for all polynomials up to the rule's degree,
measured relative to the size of the quadrature sum, `quadratureAccuracy(qr; scaled=true)`).
Rules that fail are skipped and listed in a summary; pass `strict=true` to turn failures
into an error.

### Rule selection for dune-geometry
The simplex headers for dune-geometry are generated from the whole database by
`generated/generate.jl` with the following policy:

```julia
generate("ext/dune.templ.hh", "rules/compact", "generated/dune";
  refOut = duneReferenceElement,
  filter = isDUNE_rule,  # PI rules, symmetric up to a degree, see generated/generate.jl
  precision = 64)
```

- Only rules with positive weights and all points strictly inside the element (quality `PI`)
  are considered. On simplices every point must be inside by a margin of `1e-12` in
  barycentric coordinates: a rule with a point at distance `1e-17` from the boundary is a
  boundary rule up to the rounding of the published data.
- On simplices the rules must be fully symmetric (`isFullySymmetric`: invariant under all
  permutations of the vertices), so that the result of a quadrature does not depend on
  the numbering of the vertices of an element. The database has no fully symmetric PI
  triangle rules of degree 25 to 49, so for triangles this is required up to degree 24
  only (`SYMMETRIC_UP_TO`); the property list in the generated comment says
  `"symmetric"` or `"asymmetric"`.
- For each degree the rule with the fewest points is selected (see `default_chooser`).
- Among rules with the same number of points, a fully symmetric rule wins; then the
  oldest publication wins: the earliest
  year among the original publications (`original`), falling back to the year of `reference`.
- Remaining ties are broken by the file path, so the output is deterministic.
- If a rule of higher degree needs at most as many points, it is used for the lower degree
  as well (`prefer_higher_degree=true`), e.g. the 14-point degree-5 rule on the tetrahedron
  also serves degree 4. The generated `switch` falls through to that rule.

## Attribution of rules
Each rule file names the publication its coefficients are taken from (`reference`).
Many rules were first published in older papers and later repeated, often with more
digits, in newer ones. The original authors are credited with two optional fields:

```yaml
reference: 'WV15'            # source of the coefficients stored in this file
original: ['Dun85b']         # first publication(s) of this rule
note: 'refined in 256-bit BigFloat, stored with 64 digits'  # free text
```

- `original` is a list of bibtex keys from `references.bib`, because some rules were found
  independently in several papers. A missing `original` means "not known yet".
- Adding an original publication only changes comments in generated code, never coefficients.
- Rules with the same orbits and the same values (after rounding) are the same rule.
- Generated code writes `Rule from: <original>` and `Coefficients from: <reference>`, or
  only `Source: <reference>` if no (different) original publication is known.
- Use `metadata_fields(data)` as `extra_fields` when re-writing a rule, so that
  `original`, `note` and any other extra fields are preserved.

## Optional: improve rule accuracy
Accuracy optimization is an additional feature. It is useful when a published rule has limited printed precision and you need a high-precision variant.

```julia
using FiniteElementQuadratureRules
using YAML: load_file

data = load_file("rules/compact/CCGV22/triangle/4-6.yml")
cqr = CompactQuadratureRule(BigFloat, data)
oqr = optimize(cqr)
```

If a rule is already accurate to a few digits, `refine` is much faster: it runs a
Gauss–Newton iteration on the moment equations with the orbit positions and weights as
unknowns, and roughly doubles the number of correct digits per step. It works with any
number type, e.g. `BigFloat` or `MultiFloats.Float64x4`:

```julia
setprecision(BigFloat, 256)
rqr = refine(CompactQuadratureRule(BigFloat, data))   # a CompactQuadratureRuleWithWeights
quadratureAccuracy(expand(rqr))                       # ~1e-75
```

The script `rules/refine.jl` refines rule files in place, stores them with 64 digits and
records this in the `note` field. With the environment in `rules/` it iterates in
`Float64x4` and finishes with a few steps in 512-bit `BigFloat` (set `REFINE_BITS` to
change it). The Jacobian is formed by finite differences, which limits the attainable
residual to about `eps^(2/3)` of the working type, hence the extra bits. A refinement is
only written if it converges, keeps the quality of the rule (or improves it, e.g. a
point that was outside by rounding moves inside) and moves no position by more than
`1e-12`:

```sh
julia --project=rules -e 'using Pkg; Pkg.instantiate()'
julia --project=rules rules/refine.jl rules/compact/WV15/triangle/9-19.yml
```

Some publications list a fully symmetric rule as plain points (e.g. LL24). Refining such
a rule as a set of general points ends at some exact rule close to the rounded data, not
at the symmetric one. `rules/symmetrize.jl` therefore first rewrites a triangle rule in
the orbits S3, S21 and S111 if every point belongs to a complete orbit with equal weights
(rules that are not fully symmetric are left unchanged); refine it afterwards:

```sh
julia --project=rules rules/symmetrize.jl rules/compact/LL24/triangle/gauss/gauss_2-3.yml
julia --project=rules rules/refine.jl rules/compact/LL24/triangle/gauss/gauss_2-3.yml
```

All checks (`quadratureAccuracy`, `testQuadratureRule`, `getWeights`, `optimize`, `refine`)
use the complete orthogonal basis of all polynomials up to the rule's degree, so they are
valid for rules without full symmetry as well. The basis is not normalized and grows
like `binomial(2p, p)` with the degree `p`; in `Float64` use `scaled=true` to judge
high-degree rules.
