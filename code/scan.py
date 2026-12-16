# scan.py: checks the strong Rudin conjecture for every common difference q in [qlo, qhi] with q % step == offset.
#   usage: scan.py qlo qhi step offset [factor [CM]]
# For every q (q = 24 and q = 1 are treated by hand in the paper) and every class a mod q with gcd(a, q) = 1 that
# contains squares, the program runs through the windows of consecutive positive roots x_i < ... < x_m of
# x^2 = a (mod q) with x_i < q and x_m - x_i <= dmax, where dmax >= d*(q) of Lemma 10 of the paper, and compares the
# length N = (x_m^2 - x_i^2)/q + 1 with n(c), the least number of terms of 24n+1 holding c = m - i + 1 squares.
# All comparisons are in 64-bit integers.  factor > 1 multiplies dmax (and adds 100 q) to test the pruning bound.
# This program was written independently of first-session/strong_scan.c, from the description of the method: roots
# are kept in linked lists, and N is compared with n(c) instead of computing f(N) with a square root.
# Output lines:
#   VIOL q a x_lo c N     a window with N < n(c) and N != 5 (none found)
#   EX c N q x_lo         least N over windows with c elements and q > N        (same as strong_scan.c)
#   RU c N q x_lo         least N over all windows with c elements (q = 24 is not scanned)
#   SUMMARY ...           numbers of classes and windows, violations with N = 5 and with N != 5, failures of
#                         span(j roots)^(2j-2) >= q^(j-2) for j = 3..8 (Theorem 10 of Cilleruelo and Granville)
#   EXTRA ...             classes with a non-positive pruning denominator (none), largest rho, last N = 5 violation
#   TIES n ...            windows with c >= 5 and N = n(c)
import sys, math, numpy as np
from numba import njit

@njit(cache=True)
def gcd(a, b):
    while b: a, b = b, a % b
    return a

@njit(cache=True)
def n24(c):                     # fewest terms of 24n+1 that hold c squares: the c-th integer prime to 6 is y
    y = 3 * c - 1 if c % 2 == 0 else 3 * c - 2
    return (y * y - 1) // 24 + 1

@njit(cache=True)
def scan(qlo, qhi, step, off, factor, CM):
    head = np.empty(qhi + 2, np.int64); nxt = np.empty(qhi + 2, np.int64); roots = np.empty(8192, np.int64)
    bestN = np.full(CM + 1, np.iinfo(np.int64).max, np.int64); bestq = np.zeros(CM + 1, np.int64); bestx = np.zeros(CM + 1, np.int64)
    ruN = np.full(CM + 1, np.iinfo(np.int64).max, np.int64); ruq = np.zeros(CM + 1, np.int64); rux = np.zeros(CM + 1, np.int64); ties = 0; tq = 0; tx = 0; tc = 0
    viol5 = 0; viol_other = 0; lemma_fail = 0; windows = 0; classes = 0; badden = 0; maxrho = 0; n5q = 0; n5a = 0
    vq = np.zeros(64, np.int64); va = np.zeros(64, np.int64); vx = np.zeros(64, np.int64); vc = np.zeros(64, np.int64); vN = np.zeros(64, np.int64)
    for q in range(qlo, qhi + 1):
        if q % step != off or q < 2 or q == 24: continue
        for r in range(q): head[r] = -1
        for x in range(q - 1, 0, -1):          # descending, so that each list comes out ascending
            r = (x * x) % q; nxt[x] = head[r]; head[r] = x
        lq = math.log(q)
        for a in range(1, q):
            if head[a] < 0 or gcd(a, q) != 1: continue
            rho = 0; x = head[a]
            while x >= 0: roots[rho] = x; rho += 1; x = nxt[x]
            classes += 1
            if rho > maxrho: maxrho = rho
            den = math.sqrt(8.0 / (3.0 * q)) - rho / q
            if den <= 1e-12: badden += 1; continue
            dmax = (rho + 1.0) / den + 2.0
            if factor > 1.0: dmax = factor * dmax + 100.0 * q
            for i in range(rho):
                xi = roots[i]
                for j in range(3, 9):
                    m = i + j - 1; xx = roots[m % rho] + q * (m // rho)
                    if (2.0 * j - 2.0) * math.log(xx - xi) < (j - 2.0) * lq - 1e-9: lemma_fail += 1
                m = i + 1
                while True:
                    xx = roots[m % rho] + q * (m // rho); d = xx - xi
                    if d > dmax: break
                    N = (xx * xx - xi * xi) // q + 1; c = m - i + 1; windows += 1
                    n0 = n24(c)
                    if c >= 5 and N == n0: ties += 1; tq = q; tx = xi; tc = c
                    if c <= CM and N < ruN[c]: ruN[c] = N; ruq[c] = q; rux[c] = xi
                    if N < n0:                                   # more squares than 24n+1 has in N terms
                        if N == 5: viol5 += 1; n5q = q; n5a = a
                        else:
                            if viol_other < 64: vq[viol_other] = q; va[viol_other] = a; vx[viol_other] = xi; vc[viol_other] = c; vN[viol_other] = N
                            viol_other += 1
                    if q > N and c <= CM and N < bestN[c]: bestN[c] = N; bestq[c] = q; bestx[c] = xi
                    m += 1
    return bestN, bestq, bestx, viol5, viol_other, lemma_fail, windows, classes, badden, maxrho, n5q, n5a, vq, va, vx, vc, vN, ruN, ruq, rux, ties, tq, tx, tc

if __name__ == '__main__':
    qlo, qhi, step, off = (int(v) for v in sys.argv[1:5]); factor = float(sys.argv[5]) if len(sys.argv) > 5 else 1.0; CM = int(sys.argv[6]) if len(sys.argv) > 6 else 64
    bestN, bestq, bestx, viol5, viol_other, lemma_fail, windows, classes, badden, maxrho, n5q, n5a, vq, va, vx, vc, vN, ruN, ruq, rux, ties, tq, tx, tc = scan(qlo, qhi, step, off, factor, CM)
    for k in range(min(viol_other, 64)): print('VIOL q=%d a=%d x_lo=%d c=%d N=%d' % (vq[k], va[k], vx[k], vc[k], vN[k]))
    for c in range(2, CM + 1):
        if bestN[c] != np.iinfo(np.int64).max: print('EX %d %d %d %d' % (c, bestN[c], bestq[c], bestx[c]))
    print('SUMMARY off=%d classes=%d windows=%d viol_N5=%d viol_other=%d lemma_fail=%d' % (off, classes, windows, viol5, viol_other, lemma_fail))
    print('EXTRA badden=%d maxrho=%d last_N5_violation=%dn+%d' % (badden, maxrho, n5q, (n5a if n5q else 0)))
    for c in range(2, CM + 1):
        if ruN[c] != np.iinfo(np.int64).max: print('RU %d %d %d %d' % (c, ruN[c], ruq[c], rux[c]))
    print('TIES %d last q=%d x_lo=%d c=%d' % (ties, tq, tx, tc))
