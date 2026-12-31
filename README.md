# Quantitative Lower Bounds for Isogenous Reductions of Elliptic Curves over Number Fields

Paper 22 by omoriray. Preprint v2.1.0, 2026-12-31. [MIT license](LICENSE).

[Main edition](paper/main.pdf) | [Submission edition](paper/tlms-submission.pdf)

Each edition has 20 pages.

> **Review status.** Cross-account AI review of v2.1.0 at 95e8153 found
> no P0 or P1 issues. The preprint has not undergone formal peer review.
> The [research note](research/artin-sparsity.md) records the argument
> behind Section 8 and additional discussion of Theorem A.

## Results

Let E and E' be elliptic curves over a number field F. Write S(x) for
the set of finite places of norm at most x where both curves have good
reduction and become isogenous over an algebraic closure of the residue
field. Places of every residue degree count.

**Theorem A.** For all sufficiently large x, unconditionally,

```text
|S(x)| >= C log x / log log x.
```

The constant C > 0 and the threshold depend only on E, E' and F.
The argument uses qualitative Clozel-Oh-Ullmo equidistribution and
does not give an explicit threshold. For distinct CM fields, inert
rational primes give at least a constant times x^(1/[F:Q]) / log x.

**Theorem B.** For non-CM E, let m count the geometric isogeny
classes of its conjugates. The number of rational primes up to T
with a supersingular place of any residue degree is

```text
O((T / log T) (log log T / log T)^(1/(3m))).
```

Their reciprocal sum converges. This allows a positive proportion
of squarefree degrees avoiding every such prime.

**Conditional supplement to B (Section 8).** Under GRH for Dedekind
zeta functions, the same rational prime count in all residue degrees is
`O(T^(3/4) / sqrt(log T))`. A witness can fix the geometric isogeny
class or swap it with another. The swap count is
`O(T^(2/3) / (log T)^(1/3))` under Dedekind GRH and
`O(T^(5/8) / (log T)^(1/4))` under the Artin hypotheses of Section 8.
The weighted tails sharpen the rank-three and rank-four estimates.
Theorem A and its proof remain unconditional.

**Theorem C.** Differentials of homomorphisms and their duals give a
divisibility bound for Gram determinants, including at ramified places.
At unramified places of residue characteristic at least five, two
independent lifts yield nearby singular moduli with a common CM field.
Their heights bound the lifting depth for geometrically non-isogenous
curves.

At ordinary places dividing a sampled degree, the two Frobenius
branches give separate maps. After the first change in the short
rank-two lattice, the indices grow at least geometrically. Grouping
the initial levels by shortest degree allows a second-moment bound
for the Dedekind psi function divided by its argument.

## Verify

From the repository root, run Python 3.11 or later with the standard library.

```sh
python -B scripts/verify_certificates.py -v
python -B -X utf8 scripts/check_artin.py
```

Expected summaries

```text
PASS 21801 checks including 20 rejected mutations
PASS 3984 elements, 127872 pairs
PASS transport models, S3 induction, S4 characters, prime powers, exponents
PASS 16 mutations rejected by the intended checks
```

The nine test groups cover Gram divisibility, CM roots, Hensel lifts,
weighted depths, projective cycle counts, divisor moments, crystalline
indices, prime slices and ordinary Hecke factors. Each mutation must
fail a check passed by the original data. These finite computations
supplement the proofs of the asymptotic estimates. The separate
[Section 8 checks](scripts/check_artin.py) test finite models of the
transport, character and line calculations and the exponent balances.

## Build

With a populated Tectonic cache, run both commands from the repository
root. On Windows, first set `$env:FONTCONFIG_FILE = (Resolve-Path -LiteralPath 'paper/fonts.conf').Path`
in PowerShell.

```sh
tectonic --only-cached --keep-logs paper/main.tex
tectonic --only-cached --keep-logs paper/tlms-submission.tex
```

The TeX sources are byte-identical. Each PDF is written beside its source.
For reproducible build timestamps, set `SOURCE_DATE_EPOCH=1798675200`
(the preprint date at midnight UTC) before running Tectonic.

Run `node .github/check.mjs` to check metadata, source equality,
references, both test suites and both cached builds. The read-only
GitHub Actions workflow allows Tectonic to populate a fresh cache in CI.
