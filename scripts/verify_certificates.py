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


def factors(n):
    out = []
    for q in range(2, math.isqrt(n)+1):
        while n % q == 0:
            n //= q
            out.append(q)
    if n > 1:
        out.append(n)
    return out


def psi(n):
    for p in set(factors(n)):
        n = n // p * (p+1)
    return n


def projective_counts(ell, R):
    # Unique representative with first nonzero entry 1. Count both PSL cosets.
    counts = [0, 0]
    totals = [0, 0]
    for i in range(4):
        for tail in itertools.product(range(ell), repeat=3-i):
            a, b, c, d = (0,)*i + (1,) + tail
            delta = (a*d-b*c) % ell
            if not delta:
                continue
            coset = pow(delta, (ell-1)//2, ell) != 1
            totals[coset] += 1
            # Cayley-Hamilton gives the coefficient of M in M^R.
            x, y = 0, 1
            for _ in range(R):
                x, y = ((a+d)*x+y) % ell, -delta*x % ell
            if not x or (a == d and b == c == 0):
                counts[coset] += 1
    return counts, totals


def moments(X):
    weights = [F(psi(n), n) for n in range(1, X+1)]
    primes = [n for n in range(2, X+1) if factors(n) == [n]]
    product = math.prod(1+F(2, p*p)+F(1, p**3) for p in primes)
    return sum(weights), sum(w*w for w in weights), X*product


def prime_slice(j):
    # log(2^j) <= j. Cover Y/log^2(Y) < p <= 2Y by dyadic shells.
    # Each (2^k,2^(k+1)] has reciprocal mass <= 2/k by the central binomial.
    first = j - (j*j-1).bit_length()
    mass = F(0)
    bound = F(0)
    for k in range(first, j+1):
        lo = 2**k
        mass += sum(F(1, p) for p in range(lo+1, 2*lo+1) if factors(p) == [p])
        bound += F(2, k)
    return mass, bound


def quotient_product(p, copies):
    # In F_p[T,Z], T=j(q^(1/p)). Multiply the reduced Hecke factors.
    poly = {(0, 0): 1}
    for exponent in [p*p] + [1]*copies:
        out = {}
        for (i, j), value in poly.items():
            for term, coeff in (((i, j+1), value), ((i+exponent, j), -value)):
                out[term] = (out.get(term, 0) + coeff) % p
        poly = {key: val for key, val in out.items() if val}
    return poly


def kronecker(p):
    # (T^(p^2)-Z)(T^p-Z^p)
    return {(p*p+p, 0): 1, (p*p, p): p-1, (p, 1): p-1, (0, p+1): 1}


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

    def test_projective_cycles(self):
        for ell, R in ((13, 12), (17, 12), (19, 12), (29, 24), (37, 36)):
            counts, totals = projective_counts(ell, R)
            size = ell*(ell**2-1)
            self.equal(totals, [size//2]*2)
            # Nonidentity elements determine a unique pair of eigenlines.
            split = ell*(ell+1)//2 * (math.gcd(R, ell-1)-1)
            nonsplit = ell*(ell-1)//2 * (math.gcd(R, ell+1)-1)
            self.equal(sum(counts), 1+split+nonsplit)
            for count in counts:
                self.check(ell*count <= 2*R*(size//2), (ell, R, count))
        for d in range(1, 13):
            R = 12*math.lcm(*range(1, d+1))
            for f in range(1, d+1):
                for r in range(1, f+1):
                    if f % r == 0:
                        self.equal(R % (12*f//r), 0)

    def test_squarefree_moments(self):
        for X in (1, 2, 6, 30, 210, 1024, 2310):
            first, second, bound = moments(X)
            divisors = [d for d in range(1, X+1)
                        if len(set(factors(d))) == len(factors(d))]
            self.equal(first, sum(F(X//d, d) for d in divisors))
            self.check(first <= 2*X, X)
            self.check(second <= bound, X)
            self.check(sum(F(psi(d), d)**2 for d in divisors) <= second, X)
            for B in (2, 3, 4):
                weights = (F(psi(n), n) for n in range(1, X+1))
                self.check(B*sum(w for w in weights if w > B) <= bound, (X, B))

    def test_plateau_and_slice(self):
        for p, t in itertools.product((5, 7, 11, 13), (0, 1, 7, 30)):
            obstruction = p**(t+1)
            partial = F(0)
            for k in range(1, 21):
                modulus = p**(t+k+1)
                order = modulus // math.gcd(modulus, obstruction)
                self.equal(order, p**k)
                partial += F(1, order)
                self.equal(partial + F(1, p**k*(p-1)), F(1, p-1))
        for j in range(7, 16):
            mass, bound = prime_slice(j)
            self.check(mass <= bound, j)
            self.check(bound <= F(16*j.bit_length(), j), j)

    def test_ordinary_hecke(self):
        for p in (5, 7, 11, 13, 17, 19):
            self.equal(quotient_product(p, p), kronecker(p))
            for m in range(1, 200):
                if m % p and len(factors(m)) == len(set(factors(m))):
                    self.equal(psi(p*m), (p+1)*psi(m))
                    self.equal(sum(d for d in range(1, p*m+1) if p*m % d == 0),
                               (p+1)*psi(m))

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
        reject('depth starts at one', lambda last: sum(F(1, 8) for _ in range(7)) <= F(last, 8),
               7, 6)
        reject('residue degrees', lambda fs: sum(fs) <= 4, (1, 3), (2, 3))
        counts, totals = projective_counts(13, 12)
        reject('projective density', lambda c: 13*max(counts) <= c*totals[0], 24, 1)
        reject('residue cycle power', lambda R: R % (12*5) == 0, 720, 12)
        first, second, bound = moments(30)
        reject('first moment', lambda c: first <= 30*c, 2, 1)
        reject('Euler product', lambda b: second <= b, bound, 30)
        reject('large weights', lambda b: sum(F(psi(n), n) for n in range(1, 31)
                                               if psi(n) > b*n) <= bound/2, 2, 0)
        reject('plateau order', lambda c: 5**9//math.gcd(c, 5**9) >= 5**4, 5**5, 5**6)
        reject('geometric tail', lambda b: sum(F(1, 5**k) for k in range(1, 9)) <= b,
               F(1, 4), F(1, 5))
        mass, bound = prime_slice(12)
        reject('prime slice', lambda b: mass <= b, bound, F(1, 12))
        reject('missing branch', lambda n: quotient_product(7, n) == kronecker(7), 7, 6)
        reject('Hecke degree', lambda n: psi(7*15) == n*psi(15), 8, 7)
        reject('coprimality', lambda m: psi(7*m) == 8*psi(m), 15, 21)


if __name__ == '__main__':
    program = unittest.main(exit=False)
    if not program.result.wasSuccessful():
        raise SystemExit(1)
    print(f'PASS {Certificates.checks} checks including {Certificates.mutations} rejected mutations')
