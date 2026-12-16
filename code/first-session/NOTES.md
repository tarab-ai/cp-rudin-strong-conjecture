# Rudin's conjecture — attempt of 2026-12-15

**Outcome: neither proved nor disproved.** What follows is what was actually established,
and exactly where the argument stops. Nothing here is claimed to be new; the elementary
results are very likely known to the people who work on this.

## 0. Statement

$Q(N;q,a)$ = number of squares among $a+qn$, $0\le n<N$ ($q,a\ge 1$); $Q(N)=\max_{q,a}Q(N;q,a)$.

- **Weak:** $Q(N)=O(\sqrt N)$.
- **Strong:** $Q(N)=Q(N;24,1)$ for $N>6$. Write $f(N):=Q(N;24,1)=\#\{y\ge1:\gcd(y,6)=1,\ y^2\le 24N-23\}$,
  so $f(N)\ge \sqrt{8(N-1)/3}-\tfrac23$.

## 1. Reformulation

If $x_1<\dots<x_k$ are positive integers whose squares lie in one progression of difference $q$,
then $q\mid x_i^2-x_j^2$ for all $i,j$, and the shortest progression holding them has
$N-1=(x_k^2-x_1^2)/q$ terms after the first. So

$$\text{weak Rudin}\iff \gcd_{i}\,(x_i^2-x_1^2)\ \le\ C\,\frac{x_k^2-x_1^2}{k^2}\quad\text{for every } k\text{-set of positive integers.}$$

For arbitrary integers the trivial bound is $\mathrm{diam}/(k-1)$; the conjecture says squares gain a full extra factor $k$.

**Reduction to $\gcd(a,q)=1$.** Let $g=\gcd(a,q)=g_0g_1^2$ with $g_0$ squarefree, $a=ga'$, $q=gq'$.
If $x^2=g(a'+q'n)$ then $g_0g_1\mid x$, $g_0\mid a'+q'n$, which forces $\gcd(g_0,q')=1$ and
$n\equiv n_0 \pmod{g_0}$. Writing $n=n_0+g_0n'$ gives $(x/g_0g_1)^2=a''+q'n'$ with $\gcd(a'',q')=1$ and
$n'$ ranging over at most $\lceil N/g_0\rceil$ consecutive values. Hence
$Q(N;q,a)\le Q(\lceil N/g_0\rceil;q',a'')$ with $q'\mid q$. From here on $\gcd(a,q)=1$.

**Structure.** For each odd $p^e\,\|\,q$ the roots of $x^2\equiv a$ form two classes $\pm r \pmod{p^e}$;
for $2^e\,\|\,q$, $e\ge3$, two classes mod $2^{e-1}$ (all roots odd). So each root carries a sign vector,
and for two roots the prime powers split into those dividing $x_i-x_j$ ("agree") and those dividing $x_i+x_j$.

## 2. What is proved

Let $\rho(q)$ = number of roots of $x^2\equiv a \pmod q$. Then $\rho(q)\le\sqrt{8q/3}$, with equality only at $q=24$
(the local factors $\rho(p^e)/\sqrt{p^e}$ exceed 1 only for $p^e=3$ and $p^e=8$); the next largest value of
$\rho/\sqrt q$ is $16/\sqrt{120}\approx1.461$.

**Proposition A (small modulus).** $Q(N;q,a)\le\rho(q)\bigl(1+\sqrt{(N-1)/q}\bigr)$.

*Proof.* If one class mod $q$ contains $c$ of the $x_i$, then $x_k-x_1\ge(c-1)q$, so
$q(N-1)\ge x_k^2-x_1^2\ge (x_k-x_1)^2\ge (c-1)^2q^2$. $\square$

Consequently $Q(N;q,a)\le 2\sqrt{8/3}\,\sqrt N<3.27\sqrt N$ whenever $q\le N$, and $Q(N;q,a)<2\rho(q)$ whenever $q>N$.

**Lemma B (larger sieve).** Any $j\ge2$ distinct positive roots of $x^2\equiv a \pmod q$ satisfy
$$x_j-x_1\ \ge\ q^{\frac{j-2}{2j-2}}=q^{\frac12-\frac1{2j-2}}.$$

*Proof.* Fix $p^e\,\|\,q$. The $j$ roots fall in two classes of sizes $u+v=j$, giving
$\binom u2+\binom v2\ge \frac{j^2}{4}-\frac j2$ agreeing pairs, each with $v_p(x_i-x_l)\ge e$.
(For $p=2$: $e=1$, all differences are even; $e=2$, agreeing pairs have $v_2\ge2$, the others $v_2\ge1$;
$e\ge3$, agreeing pairs have $v_2\ge e-1$ and the others $v_2=1$, and $(e-2)A+\binom j2\ge e(\frac{j^2}4-\frac j2)$.)
So $q^{j(j-2)/4}\le\prod_{i<l}(x_l-x_i)\le (x_j-x_1)^{j(j-1)/2}$. $\square$

**Theorem C.** For every $j\ge2$: $Q(N;q,a)\le (j-1)\bigl(\sqrt{N-1}\;q^{\frac1{2j-2}}+1\bigr)$. With $j-1=\lceil\tfrac12\ln q\rceil$:
$$Q(N;q,a)\ \le\ \bigl\lceil\tfrac12\ln q\bigr\rceil\,(e\sqrt N+1)\qquad\text{uniformly in } a.$$

*Proof.* $D:=x_k-x_1\le\sqrt{q(N-1)}$. Cut $[x_1,x_k]$ into $\lfloor D/h\rfloor+1$ half-open intervals of length
$h=q^{(j-2)/(2j-2)}$; by Lemma B each holds at most $j-1$ roots. $\square$

**Corollary.** The weak conjecture holds, with an explicit constant, for every progression with
$q\le N$, or $\rho(q)\le\sqrt N$, or $\ln q\le C$. The only open case is

$$q>N,\qquad \omega(q)>\tfrac12\log_2N-2,\qquad\text{where the bound above is } O(\sqrt N\,\ln q).$$

## 3. Where it stops

Removing the factor $\ln q$ is the whole problem, and the sieve cannot do it:

- Lemma B uses only differences. The sums $x_i+x_j$ carry the complementary divisibility, but combining both
  just reproduces $\prod_{i<j}(n_j-n_i)\le (N/4)^{\binom k2}$, which is attained by integers near Fekete points — no slack.
- For $q$ astronomically larger than $N$ the question is Diophantine: $k$ squares at fixed positions
  $n_1,\dots,n_k$ are rational points on the intersection of $k-2$ quadrics, of genus $1+2^{k-3}(k-4)$
  (genus 1 for $k=4$, genus 5 for $k=5$). Faltings gives finiteness for $k\ge5$ but nothing uniform in the positions;
  $\ln q$ is the height of the point. A proof needs a height bound uniform in the family. That is what
  abc / Bombieri–Lang supply conditionally, and what Bombieri–Granville–Pintz and Bombieri–Zannier supply
  partially ($N^{2/3+o(1)}$, $N^{3/5+o(1)}$) via rank bounds on the elliptic quotients.
- Concretely, for three roots the prime powers of $q$ split into four pairwise coprime blocks
  $\alpha\beta\gamma\delta=q$ satisfying four linear relations with coefficients $<N$
  (e.g. $\beta s_{ij}+\gamma s_{jl}=\delta s_{il}$). For three roots the system has rank 2 (a conic, infinitely
  many solutions); every additional root adds relations, and bounding the solutions uniformly is an S-unit
  problem with no known unconditional treatment.

I found no route around this, and no evidence of a counterexample.

## 4. Computation (`strong_scan.c`)

**Result.** For every common difference $q\le 200\,000$, every $a$, and every $N>6$: $Q(N;q,a)\le Q(N;24,1)$.
So the strong conjecture holds for all $q\le 2\cdot10^5$.

Why the finite scan covers all $N$: for coprime $a$ and a window of roots of width $d$ containing $c$ roots,
$c\le\rho(d/q+1)$ and $f(N)\ge\sqrt{8/3}\,d/\sqrt q-\tfrac23$, so a violation forces
$d<(\rho+\tfrac23)\big/\bigl(\sqrt{8/(3q)}-\rho/q\bigr)$, finite for $q\ne24$. Windows starting at $x\ge q$ are
dominated by their translate by $-q$. For $q=24$ (only class $a=1$): a window of $c\ge2$ consecutive integers
coprime to 6 starting at $y\ge5$ has span $\ge s-2$ and sum $\ge s+8$, where $s$ is the span of the first $c$
such integers, and $(s-2)(s+8)\ge s(s+2)$ for $s\ge4$. $q=1$: at most $\lfloor\sqrt N\rfloor\le f(N)$ squares.

Run: 10 processes, 162 s wall, $\approx2.8\cdot10^9$ residue classes, $\approx1.45\cdot10^9$ windows.
- Violations with $N\ne5$: **0**.
- Violations with $N=5$: exactly one, $120n+49$ (the known exception $Q(5)=4$) — a sanity check that the code can see one.
- Lemma B checked for $j=3,\dots,8$ on every root: 0 failures.

Caveats: single implementation, not independently reviewed; the pruning bound is evaluated in floating point
with a safety margin of $+2$ in $d$ and $+\tfrac13$ in the numerator.

Fewest terms $N$ needed for $c$ squares, restricted to progressions with $q>N$, versus $24n+1$:

| $c$ | 5 | 8 | 13 | 16 | 17 | 24 | 32 | 33 | 48 |
|---|---|---|---|---|---|---|---|---|---|
| best with $q>N$ | 9 | 24 | 70 | 107 | 212 | 439 | 795 | 2312 | 4759 |
| achieved by $q$ | 120 | 120 | 120 | 120 | 840 | 840 | 840 | 9240 | 9240 |
| $24n+1$ | 8 | 23 | 58 | 93 | 101 | 211 | 377 | 393 | 853 |

The large-modulus progressions lose by a widening margin; the only competitors are $120, 840, 9240$
($=24\cdot5$, $24\cdot5\cdot7$, $24\cdot5\cdot7\cdot11$), each paying a factor $2/\sqrt p<1$ per extra prime.

## 5. Reproduce

```
cc -O2 -o strong_scan strong_scan.c -lm
for o in 0 1 2 3 4 5 6 7 8 9; do ./strong_scan 2 200000 10 $o > out/scan_200k_$o.txt & done; wait
grep -h -E "VIOL|SUMMARY" out/scan_200k_*.txt
```
