// strong_scan.c
// Exhaustive check of the Strong Rudin Conjecture for all common differences q in [qlo, qhi]
// (restricted to q % step == offset, for running several processes in parallel).
//
// Setting. Only gcd(a,q)=1 needs checking (the non-coprime case reduces to a coprime one with
// q' | q and no more terms). For a fixed residue a mod q, the squares in ANY progression
// a' + q n (a' == a mod q) are the x^2 with x a positive root of x^2 == a (mod q). A window of
// c consecutive roots x_lo < ... < x_hi fits in a progression of length exactly
//     N = (x_hi^2 - x_lo^2)/q + 1
// and no shorter. The strong conjecture says c <= f(N) := #{n < N : 24n+1 is a square}, N > 6.
//
// Pruning (rigorous). Put d = x_hi - x_lo. Each residue class mod q has at most d/q + 1 points
// in the window, so c <= rho (d/q + 1). Also N - 1 >= d^2/q and f(N) >= sqrt(8(N-1)/3) - 2/3.
// A violation c > f(N) therefore forces
//     d < (rho + 2/3) / ( sqrt(8/(3q)) - rho/q ),
// which is finite because rho/sqrt(q) < sqrt(8/3) for every q != 24. (q = 24 is the conjectured
// extremal progression itself and is handled by a two-line argument in NOTES.md.)
// Windows whose start is >= q are dominated by the same window shifted down by q.
//
// Also checked on the fly: the "larger sieve" lemma  span(j roots)^(2j-2) >= q^(j-2), j = 3..8.
//
// Output lines:
//   VIOL q a x_lo c N f(N)      a violation with N != 5   (none expected)
//   EX c N q x_lo               fewest terms N holding c squares, among progressions with q > N
//   SUMMARY ...
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>

typedef int64_t i64;

static i64 isqrt64(i64 v) {
    i64 r = (i64)sqrt((double)v);
    while (r * r > v) r--;
    while ((r + 1) * (r + 1) <= v) r++;
    return r;
}

// number of squares among the first N terms of 24n+1
static i64 f24(i64 N) {
    i64 Y = isqrt64(24 * N - 23);
    i64 m = Y % 6;
    return 2 * (Y / 6) + (m >= 1) + (m >= 5);
}

static i64 gcd64(i64 a, i64 b) { while (b) { i64 t = a % b; a = b; b = t; } return a; }

#define CM 64

int main(int argc, char **argv) {
    if (argc < 5) { fprintf(stderr, "usage: %s qlo qhi step offset\n", argv[0]); return 1; }
    i64 qlo = atoll(argv[1]), qhi = atoll(argv[2]), step = atoll(argv[3]), off = atoll(argv[4]);

    int *cnt = malloc((qhi + 2) * sizeof(int));
    int *pos = malloc((qhi + 2) * sizeof(int));
    int *res = malloc((qhi + 2) * sizeof(int));
    int *xs  = malloc((qhi + 2) * sizeof(int));

    i64 bestN[CM + 1], bestq[CM + 1], bestx[CM + 1];
    for (int c = 0; c <= CM; c++) { bestN[c] = INT64_MAX; bestq[c] = bestx[c] = 0; }
    i64 viol5 = 0, viol_other = 0, lemma_fail = 0, windows = 0, classes = 0;

    for (i64 q = qlo; q <= qhi; q++) {
        if (q % step != off) continue;
        if (q < 2 || q == 24) continue;

        // bucket x in [1, q-1] by x^2 mod q
        for (i64 r = 0; r < q; r++) cnt[r] = 0;
        i64 r = 1 % q;
        for (i64 x = 1; x < q; x++) {
            res[x] = (int)r; cnt[r]++;
            r += 2 * x + 1; r %= q;
        }
        i64 acc = 0;
        for (i64 a = 0; a < q; a++) { pos[a] = (int)acc; acc += cnt[a]; }
        for (i64 x = 1; x < q; x++) xs[pos[res[x]]++] = (int)x;   // ascending inside each bucket
        // now bucket of a is xs[pos[a]-cnt[a] .. pos[a]-1]

        double lq = log((double)q);
        for (i64 a = 1; a < q; a++) {
            int rho = cnt[a];
            if (rho == 0) continue;
            if (gcd64(a, q) != 1) continue;
            classes++;
            const int *rt = xs + pos[a] - rho;
            double den = sqrt(8.0 / (3.0 * (double)q)) - (double)rho / (double)q;
            if (den <= 1e-12) { printf("BADDEN q=%lld a=%lld rho=%d\n", (long long)q, (long long)a, rho); continue; }
            double dmax = ((double)rho + 1.0) / den + 2.0;

            for (int i = 0; i < rho; i++) {
                i64 xi = rt[i];
                // larger-sieve lemma check: j roots span at least q^((j-2)/(2j-2))
                for (int j = 3; j <= 8; j++) {
                    int m = i + j - 1;
                    i64 x = rt[m % rho] + q * (m / rho);
                    double lhs = (2.0 * j - 2.0) * log((double)(x - xi));
                    if (lhs < (j - 2.0) * lq - 1e-9) lemma_fail++;
                }
                for (int m = i + 1;; m++) {
                    i64 x = rt[m % rho] + q * (m / rho);
                    i64 d = x - xi;
                    if ((double)d > dmax) break;
                    i64 N = (x * x - xi * xi) / q + 1;
                    i64 c = m - i + 1;
                    windows++;
                    if (c > f24(N)) {
                        if (N == 5) viol5++;
                        else {
                            viol_other++;
                            printf("VIOL q=%lld a=%lld x_lo=%lld c=%lld N=%lld f=%lld\n",
                                   (long long)q, (long long)a, (long long)xi, (long long)c,
                                   (long long)N, (long long)f24(N));
                        }
                    }
                    if (q > N && c <= CM && N < bestN[c]) { bestN[c] = N; bestq[c] = q; bestx[c] = xi; }
                }
            }
        }
    }
    for (int c = 2; c <= CM; c++)
        if (bestN[c] != INT64_MAX)
            printf("EX %d %lld %lld %lld\n", c, (long long)bestN[c], (long long)bestq[c], (long long)bestx[c]);
    printf("SUMMARY off=%lld classes=%lld windows=%lld viol_N5=%lld viol_other=%lld lemma_fail=%lld\n",
           (long long)off, (long long)classes, (long long)windows, (long long)viol5,
           (long long)viol_other, (long long)lemma_fail);
    return 0;
}
