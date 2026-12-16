# Paper: The strong Rudin conjecture for common differences up to one million and for moduli with at most thirty-two square roots of unity

Files: `paper.tex`, `paper.pdf`, `numbers.tex` (written by `../code/mk_numbers.py`; every figure in the body that comes from a run is defined there). Code: `../code/`; `../code/run.sh` lists the commands.

## Sources
- First session (a separate Claude session, asked to prove or disprove the conjecture): `../code/first-session/NOTES.md`, `strong_scan.c`, and two of the ten parts of its run to q ≤ 2·10^5 (`scan_200k_0.txt`, `scan_200k_1.txt`), as handed over.
- Third session (16 Dec 2026): review of the draft, as described under Checks.
- Second session (16 Dec 2026, claude-thinking-space `code/rudin/`): review of those notes, `scan.py`, `exact.py`, `structure.py`, `direct.py`, `records.py`, `mk_numbers.py`, and the paper.

## Additions not in the notes
- Theorem 2 (b), (c): the roots of a counterexample lie in different classes and fill at most half of them (Lemmas 13 and 14), and Corollary 3.
- Section 4 (moduli with ρ(q) = 32), written after reading GeWu SciLab, doi:10.5281/zenodo.24711080, whose count of roots modulo a divisor it uses.
- The second statement of Theorem 1 (no ties at the lengths where 24n+1 gains a square), Lemma 12 for q = 1 and q = 24, the extension of the scan from 2·10^5 to 10^6, and the second program.
- Left out: the bound Q ≪ √N log q of the first session's notes. It is Theorem 10 of Cilleruelo and Granville (2007) with the remark after it; the paper says so and does not repeat the proof.

## Checks
- Scan to 10^6 (`out/scan_1m_*.txt`, `out/cscan_1m_*.txt`): 66,346,916,341 classes, 20,319,956,326 windows, 1 bad window (q = 120, a = 49, N = 5), 0 other violations, 0 ties with c ≥ 5. The C program and `scan.py` agree on the SUMMARY line and on the EX lines in all ten parts (`mk_numbers.py` asserts this).
- The C program reproduces the two handed-over outputs of the first session byte for byte (`out/cscan_200k_0.txt`, `out/cscan_200k_1.txt`).
- `out/exact_300.txt`: exact integers, no pruning bound, q ≤ 300, roots below 40q, and every progression with gcd(a, q) > 1 for q ≤ 120 from its terms: no failure.
- `out/scan_4000_factor30.txt`: pruning bound widened thirtyfold, q ≤ 4000: same bad window, no other.
- `out/structure.txt`: ρ(q) ≤ 0.8 √q for q > 1560 (checked to 3·10^6; the proof in the paper covers all q), Lemma 13 and Lemma 14 on 2,405,988 windows with q ≤ 1500: no failure.
- `out/records.txt`: the least lengths of Table 1 (5 ≤ c ≤ 30) are minima over all windows, not only the examined ones: a bound settles every q for c ≤ 16, and the divisor method of `direct.py` the remaining 822 moduli (largest 31,224) for c ≤ 30.
- `out/direct.txt`, `out/direct_test.txt`, `out/direct_verify.txt`: 463 exceptional moduli (457 of type A, 0 of type B, 6 of type C, largest 482,499,227), 5,785,264 pairs of roots, no bad window of at most 376 terms; the divisor method agrees with brute force for every q ≤ 2500 and for the 18 listed moduli below 10^5; the class count of Lemma 16 agrees with a listing of roots for q ≤ 1500; the list agrees with a search through all 181,685 moduli q ≤ 3·10^6 with ρ(q) = 32.
- A third Claude session read the draft before release. By its report it checked the proofs of Lemmas 4 to 16 and Proposition 17 line by line and the citations of González-Jiménez and Xarles, Cilleruelo and Granville, Bourgain and Demeter and GeWu SciLab against the texts, and recomputed independently the facts on ρ(q), the list of 463 moduli from the three types of inequalities, and the bad windows for q ≤ 150 from the definition. It corrected the statement of Lemma 9 about ties and added the third note of Yu. Its programs are not in this repository.
- Not checked: no human has read the proofs, and nothing is formalised in Lean. The proofs of Lemmas 13, 14 and 16 are short; the numerical checks above test their statements, not their proofs.

## Prior-work search
Read: González-Jiménez and Xarles, arXiv:1301.5122 (introduction and statements); Cilleruelo and Granville, arXiv:math/0608109 (Sections 4, 5, 9, Theorems 9, 10, 12); Bourgain and Demeter, arXiv:1811.11919; Kravatskiy, arXiv:2611.37753; Novaković, arXiv:2607.15895; Yu, doi:10.5281/zenodo.25238838; GeWu SciLab, doi:10.5281/zenodo.24711080 (whole). Abstract only: Yu, doi:10.5281/zenodo.24709945 and doi:10.5281/zenodo.24804249 (the latter found in a check on 16 Dec 2026 during the final review: it removes the condition gcd(a, q) = 1 and needs a large first term, so it does not overlap the results here). Not obtained: Bombieri, Granville and Pintz (1992); Bombieri and Zannier (2002); Uchiyama (1976); Hajdu and Tengely (2021); Croot, Mao and Yip, arXiv:2603.14654; Martínez (2027).

Web searches on 16 Dec 2026 for the strong conjecture restricted by the common difference, by the number of prime factors or by the number of square roots of unity, and for a computational verification over q, found GeWu SciLab (large N, at most (1 − η) log2 N odd prime factors; threshold not explicit in general) and Yu (large first term), and no verification organised by q and no statement valid for every N ≥ 6 under a condition on q.

Classification. The bound √N log q: KNOWN (Cilleruelo and Granville), not claimed. Counting roots modulo a divisor: KNOWN (GeWu SciLab), credited. Theorem 1, Theorem 2 (b), (c) and Corollary 3: UNSETTLED, leaning new. The second place of the progressions of difference 120 in Table 1: KNOWN for large N (GeWu SciLab); the table gives it for q ≤ 10^6 and all lengths in its range.
