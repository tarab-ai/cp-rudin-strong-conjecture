# Reads the scan outputs and the output of structure.py and writes numbers.tex for the paper
# (every figure in the body of the paper that comes from a run is defined here, none is typed).
#   usage: mk_numbers.py SCAN_PREFIX NPARTS STRUCTURE_TXT DIRECT_TXT DIRECT_TEST_TXT DIRECT_VERIFY_TXT RECORDS_TXT OUT_TEX [C_PREFIX]
# DIRECT_TXT is the output of 'direct.py list', DIRECT_TEST_TXT of 'direct.py test QMAX', DIRECT_VERIFY_TXT of 'direct.py verify L1 L2',
# RECORDS_TXT of 'records.py SCAN_PREFIX NPARTS QMAX CTOP'.
# SCAN_PREFIX + '<part>.txt' are outputs of scan3.py; C_PREFIX + '<part>.txt' (optional) outputs of strong_scan.c,
# whose SUMMARY and EX lines must agree with those of scan3.py part by part.
import re, sys
pre, nparts, struct, direct, dtest, dver, rec, out = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4], sys.argv[5], sys.argv[6], sys.argv[7], sys.argv[8]; cpre = sys.argv[9] if len(sys.argv) > 9 else None
def n24(c): y = 3 * c - 1 if c % 2 == 0 else 3 * c - 2; return (y * y - 1) // 24 + 1
def th(n): return '{:,}'.format(n).replace(',', '\\,')
tot = dict(classes=0, windows=0, viol_N5=0, viol_other=0, lemma_fail=0); ex = {}; ru = {}; ties = 0; viol = []; n5 = set(); badden = 0; maxrho = 0; agree = 0
for o in range(nparts):
    T = open('%s%d.txt' % (pre, o)).read()
    m = re.search(r'SUMMARY off=(\d+) classes=(\d+) windows=(\d+) viol_N5=(\d+) viol_other=(\d+) lemma_fail=(\d+)', T); assert m, o
    for k, v in zip(tot, m.groups()[1:]): tot[k] += int(v)
    viol += re.findall(r'^VIOL.*$', T, re.M)
    e = re.search(r'EXTRA badden=(\d+) maxrho=(\d+) last_N5_violation=(\d+)n\+(\d+)', T); badden += int(e.group(1)); maxrho = max(maxrho, int(e.group(2)))
    if int(m.group(4)) > 0: n5.add((int(e.group(3)), int(e.group(4))))
    ties += int(re.search(r'^TIES (\d+)', T, re.M).group(1))
    for tag, d in (('EX', ex), ('RU', ru)):
        for c, N, q, x in re.findall(r'^%s (\d+) (\d+) (\d+) (\d+)$' % tag, T, re.M):
            c, N, q, x = int(c), int(N), int(q), int(x)
            if c not in d or (N, q) < d[c][:2]: d[c] = (N, q, x)
    if cpre:
        C = open('%s%d.txt' % (cpre, o)).read(); mc = re.search(r'SUMMARY off=\d+ classes=(\d+) windows=(\d+) viol_N5=(\d+) viol_other=(\d+) lemma_fail=(\d+)', C)
        assert mc and mc.groups() == m.groups()[1:], ('C and Python SUMMARY differ in part', o)
        exC = sorted(l for l in re.findall(r'^EX \d+ \d+ \d+ \d+$', C, re.M)); exP = sorted(l for l in re.findall(r'^EX \d+ \d+ \d+ \d+$', T, re.M) if int(l.split()[1]) <= 64)
        assert exC == exP, ('C and Python EX lines differ in part', o); agree += 1
S = open(struct).read()
big = int(re.search(r'rho\(q\) > 0\.8 sqrt\(q\) for (\d+) values of q, the largest (\d+)', S).group(1)); biglargest = int(re.search(r'rho\(q\) > 0\.8 sqrt\(q\) for (\d+) values of q, the largest (\d+)', S).group(2))
sw = re.search(r'part 2, 3 <= q <= (\d+): (\d+) windows', S); sm = re.search(r'smallest value of 2\(N-1\) P\*/q .*?: ([0-9.]+)', S)
sf = re.search(r'window lemma failures: (\d+) ; proposition failures: (\d+) ; failures of q/P\* < 2\(N-1\): (\d+)', S)
h1 = re.search(r'\(H1\) fails for (\d+) values of q, the largest (\d+)', S); h2 = re.search(r'\(H2\) fails for (\d+) values of q with rho\(q\) >= 8: \[(.*?)\]', S)
rc = {k: int(v) for k, v in re.findall(r'(\w+)=(\d+)', re.search(r'^RECORDS (.*)$', open(rec).read(), re.M).group(1))}; CTOP = rc['ctop']
assert rc['shorter'] == 0 and rc['qmax'] == 1000000 and CTOP == 30                                 # 30 is typed in the paper
cs = sorted(c for c in ru if 5 <= c <= CTOP); allq = sorted(set(ru[c][1] for c in cs)); exq = sorted(set(ex[c][1] for c in ex if c >= 5))
margin = min((ru[c][0] - n24(c), c) for c in cs)
print('parts %d ; totals %s ; VIOL lines %d ; N=5 violations at (q, a) = %s ; ties (c >= 5) %d ; badden %d ; max rho %d' % (nparts, tot, len(viol), sorted(n5), ties, badden, maxrho))
print('C program agrees (SUMMARY and EX lines) in %d of %d parts' % (agree, nparts) if cpre else 'no C outputs given')
print('records: %s' % rc)
print('runner-up: c from %d to %d ; moduli attaining the minimum: %s ; least margin over 24n+1: %d terms at c = %d' % (cs[0], cs[-1], allq, margin[0], margin[1]))
print('records with q > N: c up to %d ; moduli: %s' % (max(ex), exq))
print('structure: rho > 0.8 sqrt(q) for %d values (largest %d) ; H1 fails %s times (largest %s) ; H2 fails for [%s] ; part 2 q <= %s, %s windows, failures %s, margin %s' % (big, biglargest, h1.group(1), h1.group(2), h2.group(2), sw.group(1), sw.group(2), sf.groups(), sm.group(1)))
assert tot['viol_other'] == 0 and len(viol) == 0 and badden == 0 and biglargest == 1560 and int(h1.group(2)) == 1560 and sf.groups() == ('0', '0', '0')
assert max(int(v) for v in h2.group(2).split(',')) < 1536
D = open(direct).read(); DT = open(dtest).read()
ec = {k: int(v) for k, v in re.findall(r'(\w+)=(\d+)', re.search(r'^EXC (.*)$', D, re.M).group(1))}
ek = {k: int(v) for k, v in re.findall(r'(\w+)=(\d+)', re.search(r'^EXCCHECK (.*)$', D, re.M).group(1))}
cr = {k: int(v) for k, v in re.findall(r'(\w+)=(\d+)', re.search(r'^CROSS (.*)$', D, re.M).group(1))}
dt = {k: int(v) for k, v in re.findall(r'(\w+)=(\d+)', re.search(r'^TEST (.*)$', DT, re.M).group(1))}
DV = open(dver).read()
v1 = {k: int(v) for k, v in re.findall(r'(\w+)=(\d+)', re.search(r'^VERIFY1 (.*)$', DV, re.M).group(1))}
v2 = {k: int(v) for k, v in re.findall(r'(\w+)=(\d+)', re.search(r'^VERIFY2 (.*)$', DV, re.M).group(1))}
print('direct check: %s ; %s ; %s ; %s ; %s ; %s' % (ec, ek, cr, dt, v1, v2))
assert v1['agree'] == 1 and v2['agree'] == 1 and v2['qmax'] == 3000000
assert ec['count'] == 463 and ec['count'] == ec['typeA'] + ec['typeB'] + ec['typeC'] and ec['smallest'] == 840      # 463 and 840 are typed in the paper
assert ek['bad'] == 0 and ek['dmax'] == n24(32) - 2 == 375 and 'BAD' not in D and cr['agree'] == 1 and cr['limit'] == 100000 and dt['agree'] == 1 and dt['dmax'] == n24(16) - 2 == 91
assert len(re.search(r'^exceptional moduli: (.*)$', D, re.M).group(1).split()) == ec['count']
rows = []
half = (CTOP - 4 + 1) // 2                                                                         # two blocks of columns side by side
for k in range(half):
    a, b = 5 + k, 5 + half + k
    rows.append('%d & %d & %d & %d & & %s \\\\' % (a, n24(a), ru[a][0], ru[a][1], ('%d & %d & %d & %d' % (b, n24(b), ru[b][0], ru[b][1])) if b <= CTOP else '& & &'))
NMAX = 210
def stairs(least):                       # least[c] = least number of terms holding c squares, c = 1, 2, ...
    pts = ['(1,1)']; c = 1
    while (c + 1) in least and least[c + 1] <= NMAX: pts += ['(%d,%d)' % (least[c + 1], c), '(%d,%d)' % (least[c + 1], c + 1)]; c += 1
    return ' -- '.join(pts + ['(%d,%d)' % (NMAX, c)])
A = {c: n24(c) for c in range(1, 60)}; B = {1: 1}; B.update({c: ru[c][0] for c in ru if c <= CTOP})
assert (ru[2][0], ru[3][0], ru[4][0]) == (2, 3, 5) and B[CTOP] > NMAX          # c <= 4: least possible; the drawing uses only certified records
assert all(B[c] < B[c + 1] for c in range(1, 40) if c + 1 in B)
later = all(ru[c][0] > n24(c) for c in cs)
if len(allq) == 1: rt = 'For every $%d\\le c\\le %d$ the minimum is attained with $q=%d$, and it exceeds $n(c)$ by at least $%d$ (at $c=%d$).' % (cs[0], cs[-1], allq[0], margin[0], margin[1])
else: rt = 'For $%d\\le c\\le %d$ the minimum is attained with $q\\in\\{%s\\}$, and it exceeds $n(c)$ by at least $%d$ (at $c=%d$).' % (cs[0], cs[-1], ',\\,'.join(str(v) for v in allq), margin[0], margin[1])
assert later
L = ['% written by code/mk_numbers.py from the scan outputs; do not edit',
     '\\newcommand{\\numClasses}{$%s$}' % th(tot['classes']), '\\newcommand{\\numWindows}{$%s$}' % th(tot['windows']), '\\newcommand{\\numBadFive}{$%d$}' % tot['viol_N5'],
     '\\newcommand{\\numTies}{$%d$}' % ties, '\\newcommand{\\numBigRho}{$%d$}' % big, '\\newcommand{\\numStructWindows}{$%s$}' % th(int(sw.group(2))), '\\newcommand{\\numStructQ}{%s}' % sw.group(1),
     '\\newcommand{\\numStructMargin}{$%s$}' % sm.group(1), '\\newcommand{\\numRunnerText}{%s}' % rt, '\\newcommand{\\numExModuli}{%s}' % ',\\,'.join(str(v) for v in exq),
     '\\newcommand{\\numExcCount}{$%d$}' % ec['count'], '\\newcommand{\\numExcA}{$%d$}' % ec['typeA'], '\\newcommand{\\numExcB}{%s}' % ('none' if ec['typeB'] == 0 else '$%d$' % ec['typeB']), '\\newcommand{\\numExcC}{$%d$}' % ec['typeC'],
     '\\newcommand{\\numExcLargest}{$%s$}' % th(ec['largest']), '\\newcommand{\\numExcAbove}{$%d$}' % ec['above1e6'], '\\newcommand{\\numExcWindows}{$%s$}' % th(ek['windows']),
     '\\newcommand{\\numExcMargin}{$%d$}' % ek['closest_margin'], '\\newcommand{\\numExcMarginC}{%d}' % ek['closest_c'], '\\newcommand{\\numExcMarginQ}{%d}' % ek['closest_q'],
     '\\newcommand{\\numCertBound}{%d}' % rc['bound_upto'], '\\newcommand{\\numCertModuli}{$%d$}' % rc['direct_moduli'], '\\newcommand{\\numCertMaxQ}{$%s$}' % th(rc['direct_maxq']),
     '\\newcommand{\\numCertLen}{$%d$}' % (rc['direct_dmax'] + 1), '\\newcommand{\\numExTop}{%d}' % max(ex),
     '\\newcommand{\\numVerifyQ}{%d}' % v1['qmax'], '\\newcommand{\\numVerifyRho}{$%s$}' % th(v2['rho32']), '\\newcommand{\\numVerifyExc}{$%d$}' % v2['exceptional'],
     '\\newcommand{\\numCrossModuli}{$%d$}' % cr['moduli'], '\\newcommand{\\numDirectTestQ}{%d}' % dt['qmax'],
     '\\newcommand{\\numTableRows}{%s}' % '\n'.join(rows), '\\newcommand{\\numStairA}{%s}' % stairs(A), '\\newcommand{\\numStairB}{%s}' % stairs(B)]
open(out, 'w').write('\n'.join(L) + '\n'); print('wrote', out)
