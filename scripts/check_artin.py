"""Finite checks for research/artin-sparsity.md. Run with Python 3.10+."""

from collections import Counter
from fractions import Fraction as Q
from itertools import permutations, product
from math import isqrt


def check(condition, label):
    if not condition:
        raise AssertionError(label)


def normalize(entries, q):
    scale = pow(next(x for x in entries if x % q), -1, q)
    return tuple(x * scale % q for x in entries)


def det(g):
    a, b, c, d = g
    return a * d - b * c


def multiply(g, h):
    a, b, c, d = g
    e, f, u, v = h
    return a * e + b * u, a * f + b * v, c * e + d * u, c * f + d * v


IDENTITY = (1, 0, 0, 1)


def action(g, line, q, mutation=""):
    # Return target line and the ratio of line and quotient multipliers.
    # Use determinant-one adapted bases at both endpoints.
    a, b, c, d = g
    x, y = line
    image = (a * x + b * y, c * x + d * y)
    scale = next(t for t in image if t % q)
    ratio = scale**2 * pow(det(g), -1, q) % q
    if mutation == "inverse ratio":
        ratio = pow(ratio, -1, q)
    if mutation == "power ratio":
        ratio = pow(ratio, 17, q)
    return normalize(image, q), ratio


def adapted_basis(line):
    # First column spans the line, second column gives determinant one.
    x, y = line
    return (1, 0, y, 1) if x else (0, -1, 1, 0)


def check_basis(mutation=""):
    # Columns of P are an adapted basis of determinant one. In this
    # basis g acts by 2 on the line and by 1 on the quotient.
    basis = (1, 1, 1, 2)
    inverse = (2, -1, -1, 1)
    g = multiply(multiply(basis, (2, 3, 0, 1)), inverse)
    check(action(g, (1, 1), 5, mutation) == ((1, 1), 2), "adapted basis ratio")


def s4_row(arrow, sign):
    # PGL2(3) acts faithfully on four points. The 2-dimensional character
    # comes from the permutation action on the three unordered matchings.
    points = tuple(arrow)
    fixed = sum(arrow[x][0] == x for x in points)
    a, b, c, d = points
    stable = 0
    for mate in (b, c, d):
        pair = {a, mate}
        image = {arrow[x][0] for x in pair}
        stable += image == pair or image.isdisjoint(pair)
    return 1, sign, fixed - 1, sign * (fixed - 1), stable - 1


def check_group(q, mutation=""):
    group = sorted({normalize(g, q) for g in product(range(q), repeat=4)
                    if det(g) % q})
    lines = [(1, t) for t in range(q)] + [(0, 1)]
    size, h = len(group), len(lines)
    check(size == q * (q * q - 1), "projective order")
    arrows = {g: {x: action(g, x, q, mutation) for x in lines} for g in group}
    signs = {g: 1 if pow(det(g), (q - 1) // 2, q) == 1 else -1 for g in group}
    check(Counter(signs.values()) == {1: size // 2, -1: size // 2}, "PSL index")
    fixed_sum = Counter()
    types = {}
    for g in group:
        for x, (y, ratio) in arrows[g].items():
            # Read both multipliers directly from P_y^{-1} g P_x.
            a, b, c, d = adapted_basis(y)
            inverse = (d, -b, -c, a)
            u, _, lower, v = multiply(inverse, multiply(g, adapted_basis(x)))
            check(lower % q == 0 and ratio == u * pow(v, -1, q) % q,
                  "arrow basis ratio")
        trace = (g[0] + g[3]) % q
        disc = (trace**2 - 4 * det(g)) % q
        scalar = g == IDENTITY
        involution = normalize(multiply(g, g), q) == IDENTITY
        check(involution == (scalar or trace == 0), "scalar or trace zero")
        target = 1 if mutation == "wrong fixed ratio" else q - 1
        count = sum(arrows[g][x] == (x, target) for x in lines)
        split = pow(disc, (q - 1) // 2, q) == 1
        check(count == 2 * (trace == 0 and split), "split involution")
        fixed_sum[signs[g]] += count
        types[g] = "identity" if scalar else "unipotent" if disc == 0 else "other"
    check(sum(fixed_sum.values()) * (q - 1) == size, "fixed-line mean")
    check(max(fixed_sum.values()) == size // (q - 1), "fixed determinant support")
    check(Counter(types.values())["unipotent"] == q**2 - 1, "unipotent count")
    if q > 7:
        return size, 0

    if q == 3:
        rows = {g: s4_row(arrows[g], signs[g]) for g in group}
        degrees = rows[IDENTITY]
        for i, j in product(range(5), repeat=2):
            inner = sum(row[i] * row[j] for row in rows.values())
            check(inner == size * (i == j), "character orthogonality")
        check(sum(d**3 for d in degrees) <= h * size, "flip cost")

    exact, weights = Counter(), Counter()
    for a, b in product(group, repeat=2):
        ab = normalize(multiply(a, b), q)
        coset = signs[a], signs[b]
        check(signs[ab] == signs[a] * signs[b], "determinant correlation")
        hits = 0
        for x in lines:
            y, r = arrows[b][x]
            z, s = arrows[a][y]
            ratio = (r + s if mutation == "add ratios" else r * s) % q
            check((z, ratio) == arrows[ab][x], "arrow composition")
            hits += z == x and ratio == 1
        weight = Q(hits, q if mutation == "wrong normalization" else h)
        partial = 0 if mutation == "omit unipotents" else Q(1, h)
        expected = {"identity": 1, "unipotent": partial, "other": 0}
        check(weight == expected[types[ab]], "swap weights")
        exact[coset] += ab == IDENTITY
        weights[coset] += weight
        if q == 3:
            for swap in (False, True):
                total = 0
                for d, ca, cb, cab in zip(degrees, rows[a], rows[b], rows[ab]):
                    plus = cab if swap else ca * cb
                    minus = -cab if swap else ca * cb
                    if mutation == "wrong flip sign":
                        minus = plus
                    total += d * (plus - minus)
                check(total == 2 * size * (swap and ab == IDENTITY), "flip identity")
    for i, j in product((1, -1), repeat=2):
        # Each product in the allowed coset occurs |PSL| times.
        multiplicity = size // 2 if i == j else 0
        if mutation == "independent full images":
            multiplicity = size // 4
        check(exact[i, j] == multiplicity, "exact coset mass")
        check(weights[i, j] == q * multiplicity, "line coset mass")
    return size, size**2


def check_transport(mutation=""):
    # Abstract orbit models: an f-cycle of embeddings over an orbit of
    # invariants of length k, and its quotient by geometric isogeny.
    for f in range(1, 25):
        for k in (1, 2):
            if f % k:
                continue
            for r in range(1, k + 1):
                embeddings = tuple(range(f))
                labels = [i % k for i in embeddings]
                classes = [i % r for i in labels]
                if mutation == "collapsed classes":
                    classes = [0] * f
                check(len(set(labels)) == k, "invariant cardinality")
                check(len(set(classes)) == r, "class cardinality")
                check(labels[2 % f] == labels[0], "invariant orbit")
                if mutation == "fix field":
                    check(2 % f == 0, "field orbit")
                check(classes[2 % f] == classes[0] and f % r == 0, "class orbit")
    for p, degree in product((5, 7, 11, 13), range(1, 15)):
        if degree % p == 0 and mutation != "allow square degree":
            continue
        n = p * degree
        check(isqrt(n)**2 != n, "nonsquare degree")
        scalar_traces = []
        bound = isqrt(4 * n)
        visited = 0
        traces = (0,) if mutation == "only zero trace" else range(-bound, bound + 1)
        for trace in traces:
            if mutation == "vacuous trace" and trace == 0:
                continue
            visited += 1
            companion = (0, -n, 1, trace)
            a, b, c, d = multiply(companion, companion)
            if a == d and b == c == 0:
                check(trace == 0 and a == -n, "scalar square")
                scalar_traces.append(trace)
        check(scalar_traces == [0], "scalar-square coverage")
        check(visited == 2 * bound + 1, "trace count")


def check_induction(mutation=""):
    # S3 acts transitively on unordered pairs. Compare the character
    # induction sum for the swap indicator with a direct cycle count.
    group = list(permutations(range(3)))
    stabilizer = [x for x in group if x[2] == 2]
    for g in group:
        hits = sum(g[x[0]] == x[1] and g[x[1]] == x[0] for x in group)
        divisor = len(group) if mutation == "divide by group" else len(stabilizer)
        cycles = sum(g[i] > i and g[g[i]] == i for i in range(3))
        check(Q(hits, divisor) == cycles, "pair induction")


def check_powers(mutation=""):
    # A signed permutation matrix models a monomial Frobenius on cosets.
    # Compare its power traces with orbit Euler coefficients divided by log p.
    for perm in permutations(range(4)):
        for signs in product((-1, 1), repeat=4):
            unseen = set(range(4))
            orbits = []
            while unseen:
                i = min(unseen)
                length, sign = 0, 1
                while i in unseen:
                    unseen.remove(i)
                    length += 1
                    sign *= signs[i]
                    i = perm[i]
                orbits.append((length, sign))
            images = list(range(4))
            factors = [1] * 4
            for k in range(1, 13):
                for i, j in enumerate(images):
                    factors[i] *= signs[j]
                    images[i] = perm[j]
                trace = sum(factors[i] for i in range(4) if images[i] == i)
                coefficient = sum(
                    (1 if mutation == "drop residue degree" else length)
                    * sign ** (k // length)
                    for length, sign in orbits if k % length == 0
                )
                check(trace == coefficient, "prime-power induction")


def check_exponents(mutation=""):
    # Balance X/(ell^a log X) against sqrt(X) ell^b.
    cases = [(1, 1, Q(3, 4), Q(-1, 2)), (3, 1, Q(5, 8), Q(-1, 4)),
             (2, 1, Q(2, 3), Q(-1, 3))]
    for m in range(1, 13):
        cases.append((1, Q(3 * m - 1, 2), 1 - Q(1, 3 * m + 1),
                      -1 + Q(2, 3 * m + 1)))
    for a, b, power, log_power in cases:
        scale = Q(1, 2 * (a + b))
        log_scale = -scale if mutation == "lose log" else -2 * scale
        check(1 - a * scale == Q(1, 2) + b * scale == power, "power balance")
        check(-1 - a * log_scale == b * log_scale == log_power, "log balance")
    for alpha, beta, m_power in [(Q(3, 4), Q(1, 2), Q(1, 3)),
                                 (Q(5, 8), Q(1, 4), Q(1, 5)),
                                 (Q(2, 3), Q(1, 3), Q(1, 4))]:
        check(1 - 1 / (2 * alpha) == m_power, "rank-three power")
        check(1 - beta / (2 * alpha) == 1 - m_power, "rank-three log")


def main():
    check_basis()
    check_transport()
    check_induction()
    check_powers()
    check_exponents()
    totals = [check_group(q) for q in (3, 5, 7, 11, 13)]
    print(f"PASS {sum(n for n, _ in totals)} elements, {sum(n for _, n in totals)} pairs")
    print("PASS transport models, S3 induction, S4 characters, prime powers, exponents")
    mutations = [
        (check_basis, "inverse ratio", "adapted basis ratio"),
        (lambda name: check_group(7, name), "power ratio", "arrow basis ratio"),
        (check_transport, "collapsed classes", "class cardinality"),
        (check_transport, "vacuous trace", "scalar-square coverage"),
        (check_transport, "only zero trace", "trace count"),
        (check_transport, "fix field", "field orbit"),
        (check_transport, "allow square degree", "nonsquare degree"),
        (check_induction, "divide by group", "pair induction"),
        (check_powers, "drop residue degree", "prime-power induction"),
        (check_exponents, "lose log", "log balance"),
    ]
    for mutation, label in [
        ("wrong fixed ratio", "split involution"),
        ("add ratios", "arrow composition"),
        ("wrong normalization", "swap weights"),
        ("omit unipotents", "swap weights"),
        ("independent full images", "exact coset mass"),
        ("wrong flip sign", "flip identity"),
    ]:
        mutations.append((lambda name: check_group(3, name), mutation, label))
    for test, mutation, label in mutations:
        try:
            test(mutation)
        except AssertionError as error:
            if error.args != (label,):
                raise
        else:
            raise AssertionError(f"surviving mutation: {mutation}")
    print(f"PASS {len(mutations)} mutations rejected by the intended checks")


if __name__ == "__main__":
    main()
