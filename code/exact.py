# exact.py: checks in exact integer arithmetic, with no pruning bound, for the moduli 2..QMAX (argument, default 400):
# the formula for rho(q), Theorem 10 of Cilleruelo-Granville (called Lemma B in first-session/NOTES.md), the bounds called
# Proposition A and Theorem C there, the absence of bad windows among all roots below 40 q, and, for q <= 120, the
# progressions with gcd(a, q) > 1 directly from their terms.
import math, sys
from itertools import combinations
QMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 400
def f24(N): Y = math.isqrt(24 * N - 23); return 2 * (Y // 6) + (Y % 6 >= 1) + (Y % 6 >= 5)
def rho_formula(q):
    r = 1; n = q; e = 0
    while n % 2 == 0: n //= 2; e += 1
    r *= (1, 1, 2)[e] if e <= 2 else 4
    p = 3
    while p * p <= n:
        if n % p == 0:
            while n % p == 0: n //= p
            r *= 2
        p += 2
    if n > 1: r *= 2
    return r
worst = (0, 0); bad_rho = 0; lemB = 0; lemB_tight = (9e9, 0, 0); propA = 0; thmC = 0; viol = []; redfail = 0; nwin = 0
for q in range(2, QMAX + 1):
    cls = {}
    for x in range(1, q): cls.setdefault(x * x % q, []).append(x)
    for a, rt in cls.items():
        if math.gcd(a, q) != 1: continue
        rho = len(rt)
        if rho != rho_formula(q): bad_rho += 1
        if rho / math.sqrt(q) > worst[0] and q != 24: worst = (rho / math.sqrt(q), q)
        allr = [x + q * t for t in range(0, 40) for x in rt]; allr.sort()          # positive roots up to 40 q: no pruning formula at all
        for i in range(rho):
            for j in range(2, 9):                                                    # Lemma B, exact integers
                span = allr[i + j - 1] - allr[i]
                if span ** (2 * j - 2) < q ** (j - 2): lemB += 1
                if j >= 3:
                    t = (2 * j - 2) * math.log(span) / ((j - 2) * math.log(q))
                    if t < lemB_tight[0]: lemB_tight = (t, q, j)
            for m in range(i + 1, len(allr)):
                x0, x1 = allr[i], allr[m]; N = (x1 * x1 - x0 * x0) // q + 1; c = m - i + 1; nwin += 1
                if c > f24(N) and N != 5: viol.append((q, a, x0, c, N))
                if c * c > rho * rho * (1 + math.sqrt((N - 1) / q)) ** 2 * (1 + 1e-12): propA += 1          # Proposition A
                jj = max(2, math.ceil(0.5 * math.log(q)) + 1)
                if c > (jj - 1) * (math.sqrt(N - 1) * q ** (1 / (2 * jj - 2)) + 1) * (1 + 1e-12): thmC += 1   # Theorem C
# the reduction to coprime classes, tested directly: every progression a + q n with gcd(a, q) > 1, brute force
RQ = min(QMAX, 120)
for q in range(2, RQ + 1):
    for a in range(1, 4 * q + 1):
        if math.gcd(a, q) == 1: continue
        sq = [n for n in range(0, 400) if math.isqrt(a + q * n) ** 2 == a + q * n]
        for i in range(len(sq)):
            for m in range(i, len(sq)):
                N = sq[m] - sq[i] + 1; c = m - i + 1
                if N >= 6 and c > f24(N): redfail += 1
print('moduli 2..%d, every coprime class, every window of roots below 40 q (%d windows), exact integers:' % (QMAX, nwin))
print('  rho(q) differs from the product formula in %d classes ; largest rho/sqrt(q) apart from q = 24: %.4f at q = %d (sqrt(8/3) = %.4f, 16/sqrt(120) = %.4f)' % (bad_rho, worst[0], worst[1], math.sqrt(8 / 3), 16 / math.sqrt(120)))
print('  Lemma B failures (j = 2..8): %d ; tightest case: log span^(2j-2) / log q^(j-2) = %.3f at q = %d, j = %d' % (lemB, *lemB_tight))
print('  Proposition A failures: %d ; Theorem C failures: %d' % (propA, thmC))
print('  windows with more squares than 24n+1 and N != 5: %d %s' % (len(viol), viol[:5]))
print('  non-coprime progressions (q <= %d, a <= 4q, n < 400, brute force on the terms themselves): windows with N >= 6 beating 24n+1: %d' % (RQ, redfail))
print('  f(N) for N = 1..9: %s' % [f24(N) for N in range(1, 10)])
