# Checks for the structural statements (the lemmas behind "a counterexample uses at most half of the classes").
#   part 1: the two arithmetic inequalities, for every q up to QA (sieve):
#           (H1) sqrt(8q/3) >= 2 rho(q) + 2/3        (H2) q/P*(q) >= (3/4) rho(q)^2  when rho(q) >= 8
#           and the list of q with rho(q) > 0.8 sqrt(q), which must all divide 2^6 3^2 5 7 11 13 = 2882880
#   part 2: on every window of roots in pairwise distinct classes, for every q up to QB (exact integers):
#           window lemma   X/(N-1) < gcd(x+y, q) < 2X  for every pair of roots x < y of the window (X = largest root)
#           proposition    if the window holds more than rho/2 roots then gcd(u-1, q) < 2(N-1) for every u != 1 with u^2 = 1
import sys, math, numpy as np
from numba import njit
QA = int(sys.argv[1]) if len(sys.argv) > 1 else 3000000
QB = int(sys.argv[2]) if len(sys.argv) > 2 else 2500

def rho_pstar(Q):
    # rho(q) = number of square roots of 1 mod q; pstar = 2 if 4 | q, else the least odd prime power exactly dividing q (0 if none)
    rho = np.ones(Q + 1, np.int64); pstar = np.zeros(Q + 1, np.int64); rest = np.arange(Q + 1, dtype=np.int64)
    for p in range(3, Q + 1, 2):
        if rest[p] != p: continue                    # p is not prime (already divided out)
        idx = np.arange(p, Q + 1, p); pe = np.ones(len(idx), np.int64); r = rest[idx]
        while True:
            m = (r % p == 0)
            if not m.any(): break
            r = np.where(m, r // p, r); pe = np.where(m, pe * p, pe)
        rest[idx] = r; rho[idx] *= 2
        cur = pstar[idx]; pstar[idx] = np.where((cur == 0) | (pe < cur), pe, cur)
    q = np.arange(Q + 1); e2 = np.zeros(Q + 1, np.int64); t = q.copy(); t[0] = 1
    for _ in range(25):
        m = (t % 2 == 0); e2 += m; t = np.where(m, t // 2, t)
    rho *= np.where(e2 >= 3, 4, np.where(e2 == 2, 2, 1)); pstar = np.where(e2 >= 2, 2, pstar)
    return rho, pstar

rho, pstar = rho_pstar(QA); q = np.arange(QA + 1)
h1 = [int(v) for v in q[2:][np.sqrt(8 * q[2:] / 3) < 2 * rho[2:] + 2 / 3]]
big = [int(v) for v in q[1:][rho[1:] > 0.8 * np.sqrt(q[1:])]]
m2 = (rho >= 8) & (q >= 1); h2 = [int(v) for v in q[m2][4 * q[m2] < 3 * rho[m2] ** 2 * pstar[m2]]]
print('part 1, q <= %d' % QA)
print('  (H1) fails for %d values of q, the largest %d; those above 400: %s' % (len(h1), max(h1), [v for v in h1 if v > 400]))
print('  rho(q) > 0.8 sqrt(q) for %d values of q, the largest %d; all divide 2882880: %s' % (len(big), max(big), all(2882880 % v == 0 for v in big)))
print('  (H2) fails for %d values of q with rho(q) >= 8: %s' % (len(h2), h2))
print('  largest rho(q)/sqrt(q): %s' % sorted(((round(float(rho[v] / math.sqrt(v)), 4), int(v)) for v in big), reverse=True)[:4])
# brute-force check of the sieve itself on small q
def rho_brute(n): return max((sum(1 for x in range(n) if x * x % n == a) for a in range(n) if math.gcd(a, n) == 1), default=1)
assert all(rho_brute(n) == rho[n] for n in range(1, 700)), 'sieve'
print('  sieve agrees with brute force for q < 700')

@njit(cache=True)
def gcd(a, b):
    while b: a, b = b, a % b
    return a

@njit(cache=True)
def part2(QB, rho, pstar):
    nw = 0; nbig = 0; lemfail = 0; propfail = 0; pstarfail = 0; minmargin = 1e18; mq = 0
    roots = np.empty(4096, np.int64); units = np.empty(4096, np.int64)
    for q in range(3, QB + 1):
        nu = 0
        for u in range(2, q):
            if (u * u) % q == 1: units[nu] = u; nu += 1          # the units u != 1 with u^2 = 1
        for a in range(1, q):
            if gcd(a, q) != 1: continue
            r = 0
            for x in range(1, q):
                if (x * x) % q == a: roots[r] = x; r += 1
            if r == 0: continue
            for i in range(r):
                for m in range(i + 1, i + r):                    # at most r roots, span below q: pairwise distinct classes
                    xm = roots[m % r] + q * (m // r); xi = roots[i]
                    if xm - xi >= q: break
                    N = (xm * xm - xi * xi) // q + 1; c = m - i + 1; nw += 1
                    if N < 2: continue
                    for s in range(i, m + 1):
                        xs = roots[s % r] + q * (s // r)
                        for t in range(s + 1, m + 1):
                            xt = roots[t % r] + q * (t // r); g = gcd(xs + xt, q)
                            if not (g * (N - 1) > xm and g < 2 * xm): lemfail += 1
                    if 2 * c > r:
                        nbig += 1
                        for k in range(nu):
                            if gcd(units[k] - 1, q) >= 2 * (N - 1): propfail += 1
                        if pstar[q] > 0:
                            if q >= 2 * (N - 1) * pstar[q]: pstarfail += 1
                            mg = 2.0 * (N - 1) * pstar[q] / q
                            if mg < minmargin: minmargin = mg; mq = q
    return nw, nbig, lemfail, propfail, pstarfail, minmargin, mq

nw, nbig, lemfail, propfail, pstarfail, minmargin, mq = part2(QB, rho, pstar)
print('part 2, 3 <= q <= %d: %d windows of roots in distinct classes, %d of them with more than rho/2 roots' % (QB, nw, nbig))
print('  window lemma failures: %d ; proposition failures: %d ; failures of q/P* < 2(N-1): %d' % (lemfail, propfail, pstarfail))
print('  smallest value of 2(N-1) P*/q on a window with more than rho/2 roots: %.4f (q = %d)' % (minmargin, mq))
