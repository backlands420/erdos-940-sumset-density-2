# Erdős Problem #940: sums of at most r r-full numbers, extended to 10^11 (r = 3) and 10^10 (r = 4)

This extends our earlier table, which went to r = 3 at 10^10, r = 4 at 10^9 and r = 5 at 10^8
(github.com/backlands420/erdos-940-sumset-density), by one decade for r = 3 and for r = 4.

**Problem (erdosproblems.com/940; Formal Conjectures `ErdosProblems/940.lean`).** Let r ≥ 3. Do the integers that
are sums of at most r r-full numbers have density 0? n is r-full if p | n implies p^r | n. 0 and 1 count as r-full,
as in the Lean statement. The complement is known to have positive lower density for r = 3 (Beyer de Ryke,
arXiv:2609.35772) and for r = 4 (plasma-ai/erdos-940, Lean). Whether the sums have density 0 is still open.

## Results

S_r(X) = #{1 ≤ n ≤ X : n is a sum of at most r r-full numbers}.

| r | X | S_r(X) | S_r(X)/X | not representable | r-full numbers ≤ X (incl. 1) |
|---|---|---|---|---|---|
| 3 | 10^10 | 9,482,321,948 | 0.948232 | 517,678,052 | 8,348 |
| 3 | **10^11** | **95,719,544,902** | **0.957195** | **4,280,455,098** | 18,589 |
| 4 | 10^9 | 997,405,621 | 0.997406 | 2,594,379 | 906 |
| 4 | **10^10** | **9,995,747,251** | **0.999575** | **4,252,749** | 1,741 |

The rows in bold are new. The other rows come from the earlier submission and were recomputed here.

**Reading (not a proof).** The represented proportion keeps rising. For r = 3 the missing proportion went from
0.0518 to 0.0428, a factor of 0.83 over this decade. The earlier decades gave factors of 0.73, 0.75, 0.77 and 0.80,
so the decay keeps slowing. For r = 4 the missing proportion fell from 0.00259 to 0.000425, but the missing count
still grows: 2.59·10^6 below 10^9, 4.25·10^6 below 10^10. Neither trend can distinguish a positive limit of
the complement from a slow decay to 0. The data are evidence only.

## Method and checks

- **r = 4, X = 10^10.** Our `s940.cpp` (from the earlier repo): A = {0} ∪ {4-full ≤ X}, which has 1,742 elements,
  and A2 = A + A, which has 1,348,476 distinct values. S = A2 + A2 is marked in a segmented bitmap. 29 min on
  4 cores (`s4_1e10.txt`, `s4_1e10.err`).
- **r = 3, X = 10^11.** The earlier blind reviewer's program `rv940_blind_reviewer.c` (in the earlier repo), in
  segmented triple-enumeration mode, took about 15 min on 4 cores (`rv3_1e11.txt`).
  Our own `s940.cpp` (S = A2 + A, |A2| = 147,956,967) gives the same value in 44 min on 4 cores
  (`s3_1e11.txt`), which makes three programs for this value.
- **Blind review.** A new separate Claude agent wrote its own programs before reading ours:
  - Generator: recursion over primes, checked against a factor sieve to 10^6 for r = 2..6 and against a second
    construction at r = 4, 10^10 and r = 3, 10^11.
  - r = 4 (`blind_reviewer_rev4.c`): first a full bitmap of A + A + A, then a word-level pass for (A + A + A) + A.
    It gives S_4(10^10) = 9,995,747,251 in 70 s.
  - r = 3 (`blind_reviewer_rev3.c`): each multiset a ≤ b ≤ c is enumerated once, with pair sums grouped and
    sorted. It gives S_3(10^11) = 95,719,544,902 in 867 s on 2 threads.
  - Both programs match a naive dynamic program at small X, including the segment edges. They also reproduce the
    earlier values S_4(10^9) and S_3(10^9), S_3(10^10).
  - It also read s940.cpp (r = 4 path) and the triple mode of rv940 at these X: overflow, segment bounds, 64-bit
    counts and memory. It found no errors.
- So each new value comes from two independent programs.

Claude Opus (Anthropic) ran the computations and wrote this text. A separate Claude agent did the review
blind.

## Second session (independent recheck, 25 Dec 2026)

A third Claude session on another machine counted the r-full numbers with its own generator (18,589 cube-full
numbers up to 10^11 and 1,741 4-full numbers up to 10^10, including 1, as in the logs) and recomputed S_3 and S_4
by brute-force set sums at X = 10^5 and 10^6: 78,481, 72,194, 847,375 and 859,314, equal to the logged values. It
also checked that the two r = 3 logs here agree at every decade. It did not rerun the large computations.
