# records.py: is the least length R(c) reported by scan.py (lines RU) the least length over ALL windows with c elements?
#   usage: records.py SCAN_PREFIX NPARTS QMAX CTOP
# scan.py examines the windows with x_i < q and x_m - x_i <= dmax(q).  A window with c elements that it does not examine has
# d = x_m - x_i > dmax(q) (or is a translate of a window with x_i < q, and then longer by Lemma 9), and d >= q (c / rho(q) - 1)
# because each class has at most d/q + 1 elements in [x_i, x_m].  Its length N satisfies N - 1 > d^2 / q.  So every window
# with c elements that was not examined is longer than
#       B(q, c) = max(dmax(q), q (c / rho(q) - 1))^2 / q + 1 .
# For the moduli q with B(q, c) < R(c) for some c <= CTOP, the program finds every window of at most R(CTOP) terms with the
# divisor method of direct.py and compares.  If all is well, R(c) is the least length over all windows with c elements of
# all classes prime to q, q <= QMAX, q != 24, for every 5 <= c <= CTOP.
import sys, re, numpy as np
from direct import report
pre, nparts, QMAX, CTOP = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
ru = {}
for o in range(nparts):
    for c, N, q, x in re.findall(r'^RU (\d+) (\d+) (\d+) (\d+)$', open('%s%d.txt' % (pre, o)).read(), re.M):
        c, N, q = int(c), int(N), int(q)
        if c not in ru or (N, q) < ru[c]: ru[c] = (N, q)
om = np.zeros(QMAX + 1, dtype=np.int64); sieve = np.ones(QMAX + 1, dtype=bool)                 # om = number of odd prime factors
for p in range(3, QMAX + 1, 2):
    if sieve[p]: om[p::p] += 1; sieve[p * p::2 * p] = False
qi = np.arange(QMAX + 1); k2 = np.where(qi % 8 == 0, 4, np.where(qi % 4 == 0, 2, 1)); rho = (k2 * 2 ** om).astype(np.float64)
ok = (qi >= 2) & (qi != 24); q = qi[ok].astype(np.float64); rho = rho[ok]
dmax = (rho + 1.0) / (np.sqrt(8.0 / (3.0 * q)) - rho / q) + 2.0 - 1.0                        # 1 less than scan.py's bound, against rounding
U = np.zeros(len(q), dtype=bool); bound_upto = None
for c in range(5, CTOP + 1):
    B = np.maximum(dmax, q * (c / rho - 1.0)) ** 2 / q + 1.0; F = B < ru[c][0] + 1e-6; U |= F
    if F.any() and bound_upto is None: bound_upto = c - 1
    print('c=%d R=%d at q=%d ; moduli not settled by the bound: %d' % (c, ru[c][0], ru[c][1], int(F.sum())))
todo = [int(v) for v in q[U]]; DM = ru[CTOP][0] - 1; ties = set()
for qq in todo:
    best, bad = report(qq, DM)
    for c in range(5, CTOP + 1):
        if c in best:
            assert best[c][0] >= ru[c][0], ('shorter window', qq, c, best[c])
            if best[c][0] == ru[c][0]: ties.add((c, qq))
assert all(ru[c][1] == 120 for c in range(5, CTOP + 1))
print('RECORDS qmax=%d ctop=%d bound_upto=%d direct_moduli=%d direct_maxq=%d direct_dmax=%d shorter=0' % (QMAX, CTOP, bound_upto if bound_upto else CTOP, len(todo), max(todo), DM))
print('among the moduli checked directly, the record length is attained at (c, q):', sorted(ties))
