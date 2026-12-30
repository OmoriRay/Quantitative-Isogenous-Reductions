# Quantitative Lower Bounds for Isogenous Reductions of Elliptic Curves over Number Fields

Paper 22 by omoriray. Preprint v2.0.0, 2026-12-29. [MIT license](LICENSE).

[Main edition](paper/main.pdf) | [Submission edition](paper/tlms-submission.pdf)

Each edition has 14 pages.

> **Research preview.** [Conditional research note](research/artin-sparsity.md) and [finite checks](scripts/check_artin.py). Independent review of the final text is pending. The released paper and DOI are unchanged.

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
```

Expected summary

```text
PASS 21801 checks including 20 rejected mutations
```

The nine test groups cover Gram divisibility, CM roots, Hensel lifts,
weighted depths, projective cycle counts, divisor moments, crystalline
indices, prime slices and ordinary Hecke factors. Each mutation must
fail a check passed by the original data. These finite computations
supplement the proofs of the asymptotic estimates.

## Build

With a populated Tectonic cache, run both commands from the repository
root. On Windows, first set `$env:FONTCONFIG_FILE = (Resolve-Path -LiteralPath 'paper/fonts.conf').Path`
in PowerShell.

```sh
tectonic --only-cached --keep-logs paper/main.tex
tectonic --only-cached --keep-logs paper/tlms-submission.tex
```

The TeX sources are byte-identical. Each PDF is written beside its source.
For reproducible build timestamps, set `SOURCE_DATE_EPOCH=1798502400`
(the preprint date at midnight UTC) before running Tectonic.

Run `node .github/check.mjs` to check metadata, source equality,
references, the certificate summary and both cached builds.
