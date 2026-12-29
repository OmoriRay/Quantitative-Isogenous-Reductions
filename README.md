# Quantitative Lower Bounds for Isogenous Reductions of Elliptic Curves over Number Fields

Paper 22 by omoriray. Preprint v1.0.0, 2026-12-29. [MIT license](LICENSE).

[Main edition](paper/main.pdf) | [Submission edition](paper/tlms-submission.pdf)

Each edition has 16 pages.

## Results

Let E and E' be elliptic curves over a number field F. Write S(x) for
the set of finite places of norm at most x where both curves have good
reduction and become isogenous over an algebraic closure of the residue
field. Places of every residue degree count.

**Theorems A and B.** For all sufficiently large x,

```text
|S(x)| >= C (log x / log log x)^c.
```

Theorem A gives c = 1/20. Theorem B gives c = 1/10 by retaining the
third successive minimum in the sieve remainder and sharpening the
lower bound for the Selberg denominator. Both estimates are unconditional.
The positive constant and threshold depend on E, E' and F and are
ineffective. The estimates persist after deleting any fixed finite set
of places.

**Theorem C.** Differentials of homomorphisms and their duals give a
divisibility bound for Gram determinants, including at ramified places.
At unramified places of residue characteristic at least five, two
independent lifts yield nearby singular moduli with a common CM field.
Their heights bound the lifting depth for geometrically non-isogenous
curves.

**Theorem D.** A rank-four Selberg sieve bounds local intersections
summed over prime degrees in a dyadic interval. For a varying positive
definite integral binary form, the proportion of primes in that interval
represented by the form tends to zero as the product of its successive
minima grows.

## Verify

From the repository root, run Python 3.11 or later with the standard library.

```sh
python -B scripts/verify_certificates.py -v
```

Expected summary

```text
PASS 26895 checks including 23 rejected mutations
```

The eleven test groups cover truncated rings, quadratic congruences,
local densities, sieve weights and denominators, translated lattices,
weighted depth sums and the exponent calculations. Each mutation must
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
(the release date at midnight UTC) before running Tectonic.
