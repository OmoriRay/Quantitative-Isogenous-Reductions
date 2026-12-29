"""Finite arithmetic certificates for Quantitative Isogenous Reductions."""

import itertools
import math
import unittest
from decimal import Decimal, localcontext
from fractions import Fraction as F


def det(rows):
    if len(rows) == 1:
        return rows[0][0]
    return sum((-1)**j * a * det([r[:j] + r[j+1:] for r in rows[1:]])
               for j, a in enumerate(rows[0]))


def gram_sample(p, e, s, rank):
    # Work in Z_p[t]/(t^e-p,t^s). Use (1+t) and its truncated inverse
    # to lift the two columns, including when s is not a multiple of e.
    q = p**((s + e - 1) // e)
    basis = [[int(i == j) + (i + j + 1 if i > j else 0)
              for j in range(rank)] for i in range(rank)]
    a = [[row[0], row[0]] for row in basis]
    b = [[row[1] * (-1)**i for i in range(s)] for row in basis]
    gram = []
    for x in basis:
        gram.append([x[0]*y[1] + x[1]*y[0] + 2*q*sum(i*j for i, j in zip(x, y))
                     for y in basis])
    return gram, a, b


def congruent(entry, pairs, p, e, s):
    coeff = [-entry] + [0]*(e-1)
    for a, b in pairs:
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                power, slot = divmod(i+j, e)
                coeff[slot] += x*y*p**power
    return all(c % p**max(0, (s-i+e-1)//e) == 0 for i, c in enumerate(coeff))


def valuation(x, p):
    if not x:
        return math.inf
    v = 0
    while x % p == 0:
        x //= p
        v += 1
    return v


def root_count(D, p, k):
    v = valuation(D, p)
    if k <= v:
        return p**(k//2)
    if v % 2:
        return 0
    unit = D // p**v
    if p == 2:
        m = min(3, k-v)
        roots = 2**(m-1) if unit % 2**m == 1 else 0
    else:
        roots = 2 if pow(unit, (p-1)//2, p) == 1 else 0
    return p**(v//2) * roots


def hensel(p, s, b, c, diff, k):
    # Lift the rescaled root one digit at a time, then test in the
    # original polynomial. The constant term may have extra valuation.
    z = 0
    for i in range(1, s+3):
        z = next(w for digit in range(p) for w in [z + digit*p**(i-1)]
                 if (c // p**s + (diff // p**k)*w - b*p**(s-2*k)*w*w) % p**i == 0)
    return p**(s-k)*z


def binary_count(a, b, c, p):
    if a % p == b % p == c % p == 0:
        return p*p
    if p == 2:
        if b % 2 == 0:
            return 2
        return 1 if a*c % 2 else 3
    disc = (b*b - 4*a*c) % p
    if not disc:
        return p
    return 2*p-1 if pow(disc, (p-1)//2, p) == 1 else 1


def rank4_zeros(p):
    return p**3 + p**2 - p


def factors(n):
    out = []
    for q in range(2, math.isqrt(n)+1):
        while n % q == 0:
            n //= q
            out.append(q)
    if n > 1:
        out.append(n)
    return out


def density(d):
    return math.prod((F(rank4_zeros(q), q**4) for q in set(factors(d))), start=F(1))


def sieve_data(p, D):
    mu, h = {}, {}
    for d in range(1, D+1):
        primes = factors(d)
        if p in primes or len(primes) != len(set(primes)):
            continue
        mu[d] = (-1)**len(primes)
        h[d] = math.prod((density(q)/(1-density(q)) for q in primes), start=F(1))
    return mu, h, sum(h.values())


def weights(mu, h, G, D):
    return {d: mu[d]/G * math.prod(1+h[q] for q in factors(d))
            * sum(h[m] for m in h if m*d <= D and math.gcd(m, d) == 1)
            for d in mu}


def quadratic(weights):
    return sum(x*y*density(math.lcm(a, b))
               for a, x in weights.items() for b, y in weights.items())


def radical_sums(p, D):
    grouped = {}
    for m in range(1, math.isqrt(D)+1):
        for j in range(1, D//(m*m)+1):
            if (j*m) % p:
                d = math.prod(set(factors(j*m)))
                grouped[d] = grouped.get(d, F()) + F(1, j*m*m)
    return grouped


def interval(center, step, radius):
    return range(-((radius+center)//step), (radius-center)//step+1)


def coset_count(R, d, M, offset):
    # Basis e1, 11 e2, 5 e2 + 12 e3, M e4. For |z|=1 the
    # shortest possible (y,z) component has length 13.
    x, y, z, w = offset
    count = 0
    for l in interval(w, M*d, R):
        r2 = R*R - (w + l*M*d)**2
        for k in interval(z, 12*d, math.isqrt(r2)):
            r1 = r2 - (z + k*12*d)**2
            shift = y + 5*d*k
            for j in interval(shift, 11*d, math.isqrt(r1)):
                r0 = r1 - (shift + j*11*d)**2
                count += len(interval(x, d, math.isqrt(r0)))
    return count


def pi_interval():
    # Machin's formula and alternating bounds ending at odd/even indices.
    def series(q, n):
        return sum(F((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(n+1))
    return (16*series(5, 9)-4*series(239, 4),
            16*series(5, 10)-4*series(239, 3))


PI_LO, PI_HI = pi_interval()


def budget(c, delta, sharp):
    # Combine the annulus volume, isomorphism count and covolume bound.
    factor = F(3, 2)*F(1, 2)*4*c/delta
    main = factor*(6 if sharp else PI_HI**2)
    return main, 1+4*delta+c, F(3, 2)+2*delta+(c/2 if sharp else c)


class Certificates(unittest.TestCase):
    checks = 0
    mutations = 0

    def check(self, condition, case):
        self.assertTrue(condition, case)
        type(self).checks += 1

    def equal(self, actual, expected):
        self.assertEqual(actual, expected)
        type(self).checks += 1

    def test_gram_witt(self):
        for p, e, s, r in itertools.product((2, 3, 5, 7), (1, 2, 3, 5), range(1, 10), (3, 4)):
            G, a, b = gram_sample(p, e, s, r)
            for i, j in itertools.product(range(r), repeat=2):
                self.check(congruent(G[i][j], [(a[i], b[j]), (b[i], a[j])], p, e, s),
                           (p, e, s, i, j))
            value = det(G)
            self.check(value > 0, G)
            self.equal(value % p**((s*(r-2)+e-1)//e), 0)
            if e == 1 and p > 2:
                self.equal(valuation(value, p), s*(r-2))

    def test_cm_root_density(self):
        for p in (2, 3, 5, 7, 11, 13):
            K = 12 if p == 2 else (6 if p <= 5 else 4)
            hist = []
            for k in range(1, K+1):
                mod = p**k
                counts = [0]*mod
                for x in range(mod):
                    counts[x*x % mod] += 1
                hist.append(counts)
            for v, unit in itertools.product(range(10), (-1, 1, 3, 5, 7, 17)):
                D = unit*p**v
                for k, counts in enumerate(hist, 1):
                    self.equal(root_count(D, p, k), counts[D % len(counts)])
                # Beyond the unit-root stabilization threshold the tail is geometric.
                end = valuation(D, p)+3
                mass = sum(F(root_count(D, p, i), p**i) for i in range(1, end+1))
                mass += F(root_count(D, p, end), p**end*(p-1))
                self.check(mass <= (4 if p == 2 else F(2, p-1)), (D, p))
                if p == 2:
                    self.check(4*(mass-F(root_count(D, 2, 1), 2)) <= 16, D)

    def test_hensel_depth(self):
        for p, k, gap, b, u, a in itertools.product(
                (5, 7, 11), range(4), (1, 2, 5), (-3, 0, 1, 5), (-1, 2), (0, 1, -2, 5)):
            s = 2*k+gap
            c, diff = a*p**s, u*p**k
            h = valuation(diff*diff+4*b*c, p)
            self.equal(h, 2*k)
            t = hensel(p, s, b, c, diff, k)
            self.equal((c+diff*t-b*t*t) % p**(2*s+2), 0)
            self.equal(t % p**(s-h//2), 0)
            if a % p:
                self.equal(valuation(t, p), s-k)

        # Use both orders of a product of noncommuting matrices. The
        # rational conjugacy need not be integral at p. The two lift
        # problems have the same discriminant but different stable lines.
        for p, k, gap in itertools.product((5, 7), (1, 2, 3), (1, 3)):
            s = 2*k+gap
            udual = ((1, 1), (0, p**k))
            w = ((p**k, 0), (p**s, 2))
            records = []
            for left, right in ((udual, w), (w, udual)):
                (a, b), (c, d) = [[sum(x*y for x, y in zip(row, col))
                                   for col in zip(*right)] for row in left]
                disc = (a+d)**2-4*(a*d-b*c)
                records.append((a+d, a*d-b*c, disc))
                self.equal(valuation(disc, p), 2*k)
                t = hensel(p, s, b, c, d-a, k)
                self.equal(t % p**(s-k), 0)
                self.equal((c+(d-a)*t-b*t*t) % p**(2*s+2), 0)
            self.equal(*records)

    def test_binary_density(self):
        for p in (2, 3, 5, 7, 11):
            vectors = list(itertools.product(range(p), repeat=2))
            for a, b, c in itertools.product(range(p), repeat=3):
                count = sum((a*x*x+b*x*y+c*y*y) % p == 0 for x, y in vectors)
                self.equal(binary_count(a, b, c, p), count)
                self.equal(binary_count((p+1)*a, (p+1)*b, (p+1)*c, p), count)
            self.equal(binary_count(p, 2*p, 3*p, p), p*p)

    def test_rank4_density(self):
        for p in (2, 3, 5, 7, 11, 13):
            zeros = sum((a*d-b*c) % p == 0
                        for a, b, c, d in itertools.product(range(p), repeat=4))
            self.equal(zeros, rank4_zeros(p))
            self.equal(F(zeros, p**4), density(p))

    def test_selberg_weights(self):
        for p, D in itertools.product((2, 5, 13, 101), (1, 2, 9, 24, 54)):
            mu, h, G = sieve_data(p, D)
            lam = weights(mu, h, G, D)
            self.equal(lam[1], 1)
            for d in lam:
                self.check(abs(lam[d]) <= 1, (p, D, d))
                y = sum(density(m)*lam[m] for m in lam if m % d == 0)
                self.equal(y, mu[d]*h[d]/G)
            self.equal(quadratic(lam), 1/G)

    def test_selberg_denominator(self):
        for p, D in itertools.product((2, 3, 5, 17, 251), (1, 4, 15, 37, 128, 240)):
            _, h, G = sieve_data(p, D)
            grouped = radical_sums(p, D)
            for d, mass in grouped.items():
                self.check(mass <= h[d], (p, D, d))
                product = math.prod(F(q**3, (q-1)*(q*q-1))-1 for q in factors(d))
                self.equal(h[d], product)
            weak = sum(F(1, j) for j in range(1, D+1) if j % p)
            sharp = sum(grouped.values())
            self.check(weak <= sharp <= G, (p, D))
            # The coefficient before passing to the infinite m sum.
            L = math.isqrt(D)
            finite = sum(F(1, m*m) for m in range(1, L+1) if m % p)
            zeta_factor = (1-F(1, p**2))/6
            self.check(finite <= PI_LO**2*zeta_factor <= PI_HI**2*zeta_factor
                       <= finite+F(1, L), (p, L))
            self.equal((1-F(1, p))*zeta_factor, F((p-1)*(p*p-1), 6*p**3))

    def test_skew_lattices(self):
        # Compare the fast count with direct enumeration in a small ball.
        for d, shift in itertools.product((1, 2), ((0, 0, 0, 0), (1, -2, 3, -4))):
            direct = sum((shift[0]+d*i)**2+(shift[1]+d*(11*j+5*k))**2
                         + (shift[2]+12*d*k)**2+(shift[3]+17*d*l)**2 <= 18**2
                         for i, j, k, l in itertools.product(
                             range(-20, 21), range(-4, 5), range(-2, 3), range(-2, 3)))
            self.equal(coset_count(18, d, 17, shift), direct)
        for M, d, R in itertools.product((17, 101, 10**6), (1, 2, 7), (1, 12, 25, 60, 105)):
            for shift in ((0, 0, 0, 0), (1, -3, 5, 7), (0, 0, 0, M*d//2)):
                n = coset_count(R, d, M, shift)
                t = F(R, d)
                remainder = 1+t+t*t/11+t**3/143
                volume = t**4/(2*132*M)
                # An explicit envelope for these finite examples only.
                for pi in (PI_LO, PI_HI):
                    self.check(abs(n-volume*pi**2) <= 12*remainder, (R, d, M, shift))
                if abs(shift[3]) > R and 2*shift[3] <= M*d:
                    self.equal(n, 0)

    def test_weighted_depth_blocks(self):
        # Nested diagonal lattices with long plateaux and missing dyadic bins.
        with localcontext() as ctx:
            ctx.prec = 55
            log2 = Decimal(2).ln()
            for p, f, scale in itertools.product((5, 7, 11), (1, 2, 4), (1, 2, 5)):
                logq = f*Decimal(p).ln()
                blocks = {}
                previous = (1, 1)
                total = Decimal(0)
                for s in range(1, 301):
                    j = ((s-1)//(5*scale)+1).bit_length()-1
                    a, b = p**(j//2), p**((j+1)//2)
                    self.equal((a % previous[0], b % previous[1]), (0, 0))
                    previous = a, b
                    P = a*b
                    B = 1 << (P.bit_length()-1)
                    blocks.setdefault(B, []).append((s, P))
                    total += logq/P
                C = 6*scale*logq/log2**2
                bound = Decimal(0)
                for B, levels in blocks.items():
                    last, P = levels[-1]
                    self.check(last*logq <= C*P*Decimal(2*P).ln()**2,
                               (p, f, last))
                    mass = sum(logq/Pn for _, Pn in levels)
                    self.check(mass <= 2*C*Decimal(4*B).ln()**2, (B, p))
                    bound += 2*C*Decimal(4*B).ln()**2
                self.check(total <= bound <= 2*C*Decimal(4*max(blocks)).ln()**3/log2, p)

    def test_global_exponents(self):
        self.check(3 < PI_LO < PI_HI < F(22, 7), PI_HI)
        self.equal(6*F(3, 2), 9)
        c, delta = F(1, 1000), F(1, 16)
        self.equal(2*F(1, 2)*4*3*F(5, 4)*c/delta, 240*c)
        self.check(240*c*PI_HI**2 < 9, c)
        self.equal(F(3, 2)+4*delta+c, F(1751, 1000))
        self.check(F(1751, 1000) < 2, c)
        for c, delta, sharp, expected in (
                (F(1, 20), F(1, 5), False, (3*PI_HI**2/4, F(37, 20), F(39, 20))),
                (F(1, 10), F(5, 24), True, (F(216, 25), F(29, 15), F(59, 30)))):
            main, first, second = budget(c, delta, sharp)
            self.equal((main, first, second), expected)
            self.check(2*delta < F(1, 2), delta)
            self.check(main < 9 and max(first, second, F(3, 2)+c) < 2, c)
        self.equal(F(216, 25), F('8.64'))

        # Count the places above each prime individually before grouping.
        primes = [n for n in range(2, 48) if factors(n) == [n]]
        with localcontext() as ctx:
            ctx.prec = 50
            logs = {p: Decimal(p).ln() for p in primes}
            degrees = ((1, 3), (2,), (1, 1, 1))
            M = sum(map(len, degrees))
            for support in itertools.combinations(primes[2:], 3):
                places = [(p, f) for p, fs in zip(support, degrees) for f in fs]
                active = sum(f*logs[p]/p for p, f in places)
                grouped = 4*sum(logs[p]/p for p in support)
                initial = 4*sum(logs[p]/p for p in primes[:M+1])
                self.check(active <= grouped <= initial, support)
                roots = sum(f*logs[p]/(Decimal(p).sqrt()-1) for p, f in places)
                self.check(roots <= 4*sum(logs[p]/(Decimal(p).sqrt()-1)
                                          for p in primes[:M]), support)

    def test_mutations(self):
        # Every predicate must first accept its unmodified witness.
        def reject(label, predicate, good, altered):
            with self.subTest(mutation=label):
                self.check(predicate(good), label)
                with self.assertRaises(AssertionError):
                    self.check(predicate(altered), label)
                type(self).mutations += 1
                type(self).checks += 1

        for r in (3, 4):
            G, _, _ = gram_sample(5, 1, 3, r)
            reject('Gram exponent rank %d' % r, lambda k: det(G) % 5**k == 0,
                   3*(r-2), 3*(r-2)+1)
        G, _, _ = gram_sample(7, 3, 4, 3)
        reject('corrupted Gram entry', lambda x: det(x) % 7**2 == 0, G,
               G[:-1]+[G[-1][:-1]+[G[-1][-1]+1]])
        reject('ramification index', lambda e: valuation(det(G), 7) >= (4+e-1)//e, 3, 1)
        reject('odd root bound', lambda b: sum(F(root_count(1, 5, k), 5**k)
                                               for k in range(1, 5)) <= b, F(1, 2), F(1, 4))
        reject('two-adic roots', lambda n: n >= root_count(1, 2, 5), 4, 2)
        t = hensel(5, 5, 1, 5**5, 25, 2)
        reject('extra Hensel digit', lambda m: t % 5**m == 0, 3, 4)
        reject('binary split at two', lambda n: binary_count(1, 1, 2, 2) == n, 3, 1)
        reject('binary content', lambda n: binary_count(3, 6, 9, 3) == n, 9, 3)
        reject('determinant zeros', lambda n: n == rank4_zeros(7), 385, 392)
        mu, h, Gp = sieve_data(5, 30)
        lam = weights(mu, h, Gp, 30)
        reject('sieve normalization', lambda x: x[1] == 1, lam, {**lam, 1: 0})
        reject('sieve sign', lambda x: quadratic(x) == 1/Gp, lam, {**lam, 2: -lam[2]})
        reject('sieve size', lambda x: max(map(abs, x.values())) <= 1, lam, {**lam, 3: 2})
        mass = radical_sums(5, 30)[2]
        reject('radical grouping', lambda x: x >= mass, h[2], F(1))
        reject('zeta factor', lambda x: 1+h[2] == 2*x, F(4, 3), 1)
        n = coset_count(105, 1, 10**6, (0, 0, 0, 0))
        lower = 1+105+F(105**2, 11)
        reject('missing third minimum', lambda x: n <= 12*x, lower+F(105**3, 143), lower)
        reject('depth starts at one', lambda last: sum(F(1, 8) for _ in range(7)) <= F(last, 8),
               7, 6)
        a, b = F(1, 20), F(1, 10)
        reject('coarse coefficient', lambda c: 240*PI_HI**2*c < 9, F(1, 1000), F(1, 200))
        reject('annulus factor', lambda x: x*budget(a, F(1, 5), False)[0] < 9, 1, 2)
        reject('main threshold', lambda delta: budget(b, delta, True)[0] < 9, F(5, 24), F(1, 5))
        reject('first error', lambda delta: budget(b, delta, True)[1] < 2, F(5, 24), F(9, 40))
        reject('residue degrees', lambda fs: sum(fs) <= 4, (1, 3), (2, 3))
        reject('root saving', lambda sharp: budget(b, F(5, 24), sharp)[2] < 2, True, False)


if __name__ == '__main__':
    program = unittest.main(exit=False)
    if not program.result.wasSuccessful():
        raise SystemExit(1)
    print(f'PASS {Certificates.checks} checks including {Certificates.mutations} rejected mutations')
