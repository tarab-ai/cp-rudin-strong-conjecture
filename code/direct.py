# direct.py: for a given modulus q, find every window of roots of x^2 = a (mod q), gcd(a, q) = 1, of length at most
# DMAX + 1, over ALL classes a and ALL positions (no restriction x < q), without enumerating the classes.
#
# Method.  If x < z are roots of one class and z^2 - x^2 = q d with 1 <= d <= DMAX, then A = z - x and B = z + x
# are divisors of q d with A B = q d, A < B, A = B (mod 2).  Conversely every such factorisation with gcd(x, q) = 1
# gives a pair of roots of the class x^2.  So the pairs are found from the divisors of q d, d = 1..DMAX.  For fixed x
# the z found are all roots of the class of x in (x, sqrt(x^2 + q DMAX)], so sorted by z the j-th of them closes the
# window W(x, z) with c = j + 1 elements and length N = d + 1.
#
#   usage: direct.py test QMAX          compare with brute force for every q <= QMAX
#          direct.py list [CROSS]       enumerate the exceptional moduli with rho(q) = 32 (Section 4 of the paper), check each,
#                                       and compare with brute force for those up to CROSS (default 100000)
#          direct.py verify L1 L2       check the count of classes modulo a divisor for q <= L1 by listing the roots, and the list
#                                       of exceptional moduli up to L2 by going through every q <= L2 with rho(q) = 32
#          direct.py q1 q2 ...          report on the given moduli
import sys, math
from itertools import combinations
def n24(c): y = 3 * c - 1 if c % 2 == 0 else 3 * c - 2; return (y * y - 1) // 24 + 1
def factor(n):
    f = {}; p = 2
    while p * p <= n:
        while n % p == 0: f[p] = f.get(p, 0) + 1; n //= p
        p += 1 if p == 2 else 2
    if n > 1: f[n] = f.get(n, 0) + 1
    return f
def divisors(f):
    ds = [1]
    for p, e in f.items(): ds = [d * p ** k for d in ds for k in range(e + 1)]
    return ds
def rho(q):
    f = factor(q); r = 1
    for p, e in f.items(): r *= 2 if p > 2 else (1, 1, 2)[e] if e <= 2 else 4
    return r
def windows(q, DMAX):
    """dict x -> sorted list of (z, d): all roots z > x of the class of x with z^2 - x^2 = q d, d <= DMAX"""
    fq = factor(q); W = {}
    for d in range(1, DMAX + 1):
        f = dict(fq)
        for p, e in factor(d).items(): f[p] = f.get(p, 0) + e
        n = q * d
        for A in divisors(f):
            B = n // A
            if A >= B or (A + B) % 2: continue
            x = (B - A) // 2
            if x < 1 or math.gcd(x, q) != 1: continue
            W.setdefault(x, []).append(((A + B) // 2, d))
    for x in W: W[x].sort()
    return W
def report(q, DMAX):
    """least length for each c over all windows of length <= DMAX + 1, and the list of bad windows"""
    W = windows(q, DMAX); best = {}; bad = []
    for x, L in W.items():
        for j, (z, d) in enumerate(L):
            c = j + 2; N = d + 1
            if c not in best or N < best[c][0]: best[c] = (N, x)
            if N < n24(c): bad.append((c, N, x, z))
    return best, bad
def brute(q, DMAX):
    best = {}; bad = []; cls = {}
    for x in range(1, q):
        if math.gcd(x, q) == 1: cls.setdefault(x * x % q, []).append(x)
    lim = math.isqrt(q * DMAX) + 2
    for a, rt in cls.items():
        allr = sorted(x + q * t for x in rt for t in range(0, lim // q + 3))
        for i, x in enumerate(allr):
            if x >= q: break
            for m in range(i + 1, len(allr)):
                N = (allr[m] ** 2 - x * x) // q + 1
                if N > DMAX + 1: break
                c = m - i + 1
                if c not in best or N < best[c][0]: best[c] = (N, x)
                if N < n24(c): bad.append((c, N, x, allr[m]))
    return best, bad
ODDPP = sorted(p ** k for p in range(3, 400, 2) if all(p % r for r in range(3, int(p ** 0.5) + 1, 2)) for k in range(1, 6) if p ** k < 400)
def coprime_tuples(k, bound):
    """increasing k-tuples of pairwise coprime odd prime powers below bound"""
    pp = [v for v in ODDPP if v < bound]
    for t in combinations(pp, k):
        if all(math.gcd(a, b) == 1 for a, b in combinations(t, 2)): yield t
LIM = 91                                                     # a bad window with 9 <= c <= 16 roots has N - 1 <= n(16) - 2 = 91
def exceptional():
    """the moduli with rho(q) = 32 for which none of the divisors E used in the paper has E^2 >= 91 q, by type.
    Each test below is 'E^2 < 91 q' divided through by common factors; the bounds on the tuples are implied by the tests."""
    assert n24(16) - 2 == LIM
    A = []; B = []; C = []
    for e in (0, 1):                                         # A: q = 2^e P1..P5, E = 2^e P3 P4 P5 (fails only if P5 < 91)
        for P in coprime_tuples(5, LIM):
            if 2 ** e * P[2] * P[3] * P[4] < LIM * P[0] * P[1]: A.append(2 ** e * math.prod(P))
    for P in coprime_tuples(4, LIM):                         # B: q = 4 P1..P4, E = 2 P2 P3 P4 (fails only if P3 P4 < 91)
        if P[1] * P[2] * P[3] < LIM * P[0]: B.append(4 * math.prod(P))
    for e in range(3, 12):                                   # C: q = 2^e P1 P2 P3, E = 2 P1 P2 P3, 2^(e-1) P2 P3, 2^e P3
        for P in coprime_tuples(3, LIM):                     #    (all three fail only if 2^(e-2) P3 < 91, so e <= 5 and P3 < 46)
            m = math.prod(P)
            if 4 * m < LIM * 2 ** e and 2 ** (e - 2) * P[1] * P[2] < LIM * P[0] and 2 ** e * P[2] < LIM * P[0] * P[1]: C.append(2 ** e * m)
    return sorted(A), sorted(B), sorted(C)
if __name__ == '__main__':
    if sys.argv[1] == 'test':
        QMAX = int(sys.argv[2]); DM = LIM; nbad = 0
        for q in range(2, QMAX + 1):
            b1, bad1 = report(q, DM); b2, bad2 = brute(q, DM)
            assert {c: v[0] for c, v in b1.items()} == {c: v[0] for c, v in b2.items()}, q
            assert sorted(w for w in bad1 if w[2] < q) == sorted(bad2), q; nbad += len([w for w in bad1 if w[2] < q])
            assert q == 24 or all(N == 5 and q == 120 for c, N, x, z in bad1), (q, bad1[:3])
        print('TEST qmax=%d dmax=%d agree=1' % (QMAX, DM))
        print('direct method and brute force agree for every 2 <= q <= %d on the least length for every c and on the bad windows, windows of length <= %d' % (QMAX, DM + 1))
    elif sys.argv[1] == 'list':
        CROSS = int(sys.argv[2]) if len(sys.argv) > 2 else 100000; DM = 375
        A, B, C = exceptional(); L = sorted(A + B + C); assert all(rho(q) == 32 for q in L) and len(set(L)) == len(L)
        print('EXC count=%d typeA=%d typeB=%d typeC=%d smallest=%d largest=%d above1e6=%d upto1560=%d' % (len(L), len(A), len(B), len(C), L[0], L[-1], sum(q > 10 ** 6 for q in L), sum(q <= 1560 for q in L)))
        nbad = 0; closest = None; nw = 0
        for q in L:
            W = windows(q, DM); nw += sum(len(v) for v in W.values()); best, bad = report(q, DM); nbad += len(bad)
            for c in range(9, 17):
                if c in best:
                    v = (best[c][0] - n24(c), c, q)
                    if closest is None or v < closest: closest = v
            if bad: print('BAD', q, bad[:4])
        print('EXCCHECK dmax=%d windows=%d bad=%d closest_margin=%d closest_c=%d closest_q=%d' % ((DM, nw, nbad) + closest))
        ncross = 0
        for q in L:
            if q <= CROSS:
                b1, bad1 = report(q, LIM); b2, bad2 = brute(q, LIM)
                assert {c: v[0] for c, v in b1.items()} == {c: v[0] for c, v in b2.items()} and not bad1 and not bad2, q; ncross += 1
        print('CROSS limit=%d moduli=%d agree=1' % (CROSS, ncross))
        print('exceptional moduli:', ' '.join(str(q) for q in L))
    elif sys.argv[1] == 'verify':                             # checks of Lemma 16 (the count k_q(E)) and of the list of exceptional moduli
        L1, L2 = int(sys.argv[2]), int(sys.argv[3]); ncheck = 0
        def kq(q, E):                                        # the formula of the lemma
            e = (q & -q).bit_length() - 1; f = (E & -E).bit_length() - 1
            kappa = 1 if f <= 1 else 4 if (f == e and e >= 3) else 2
            return kappa * 2 ** len([p for p in factor(E) if p > 2])
        for q in range(2, L1 + 1):
            cls = {}
            for x in range(1, q):
                if math.gcd(x, q) == 1: cls.setdefault(x * x % q, []).append(x)
            for E in divisors(factor(q)):
                want = kq(q, E)
                for a, rt in cls.items():
                    assert len(set(x % E for x in rt)) == want, (q, E, a); ncheck += 1
        print('VERIFY1 qmax=%d checks=%d agree=1' % (L1, ncheck))
        A, B, C = exceptional(); listed = set(A + B + C); found = set(); n32 = 0
        spf = list(range(L2 + 1))                            # smallest prime factor
        for i in range(2, math.isqrt(L2) + 1):
            if spf[i] == i:
                for j in range(i * i, L2 + 1, i):
                    if spf[j] == j: spf[j] = i
        for q in range(2, L2 + 1):
            fq = {}; n = q
            while n > 1: fq[spf[n]] = fq.get(spf[n], 0) + 1; n //= spf[n]
            e2 = fq.get(2, 0)
            if ((1, 1, 2)[e2] if e2 <= 2 else 4) * 2 ** (len(fq) - (e2 > 0)) != 32: continue
            n32 += 1; e = fq.get(2, 0); P = sorted(p ** k for p, k in fq.items() if p > 2)
            Es = [2 ** e * P[2] * P[3] * P[4]] if e <= 1 else [2 * P[1] * P[2] * P[3]] if e == 2 else [2 * P[0] * P[1] * P[2], 2 ** (e - 1) * P[1] * P[2], 2 ** e * P[2]]
            assert all(kq(q, E) == 8 and q % E == 0 for E in Es), q
            if all(E * E < LIM * q for E in Es): found.add(q)
        assert found == set(q for q in listed if q <= L2), (sorted(found ^ set(q for q in listed if q <= L2))[:5])
        print('VERIFY2 qmax=%d rho32=%d exceptional=%d agree=1' % (L2, n32, len(found)))
    else:
        for q in (int(v) for v in sys.argv[1:]):
            best, bad = report(q, 375)
            print(q, 'rho', rho(q), 'least lengths (c: N, first root):', {c: best[c] for c in sorted(best) if c >= 5}, 'bad:', bad)
