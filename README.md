# Erdős #1108 — powerful sums of distinct factorials through 22!

## Bottom line

Finite partial result only. This does **not** solve Erdős problem #1108,
is not a complete solution, and no prize eligibility is claimed.

**Result.** Among all 2^22 − 1 = 4,194,303 nonempty subset sums of
{1!, 2!, …, 22!}, exactly **26** are powerful (every prime divisor occurs
with exponent at least 2), counting 1 = 1!. They are the 26 values listed
in `data/powerful_list.txt`; the largest is

1401602635449 = 1!+2!+3!+7!+8!+9!+10!+11!+12!+13!+14!+15! = 1183893^2.

In particular there is no powerful subset sum using any index in
16..22, and none with value in (1401602635449, sum_{i=1}^{22} i!]
(sum = 1177652997443428940313 ≈ 1.18e21) arising from indices ≤ 22.
This extends the prior exhaustive powerful range {1!,...,20!} reported
by Erdős Problem a Day (18 perfect powers + 7 further powerful numbers,
excluding 1) and the N<=15 frontier stated in EPAD submission aw2ehd
(2026-12-27), which left the powerful half as future work. See
`NOVELTY.md` for the search record and its gaps.

## Problem

Erdős #1108: let A be the set of sums of distinct factorials (positive
indices). Does A contain only finitely many k-th powers for each k>=2?
Does A contain only finitely many powerful numbers? Both remain open.
This package addresses only the powerful half, only for indices <= 22.
The perfect-power half has been checked exhaustively much further by
others (to 30! / index 86 in December 2026 claims); we do not redo it.

## Method

Exhaustive enumeration of all nonempty subsets (Gray code), in 16
chunks by mask mod 16 (checkpointed per chunk; logs in `logs/`).
For each subset sum S (< 1.2e21 < 3.317e24):

1. Trial division by primes <= 100, then 101..2000: a prime occurring
   with exponent exactly 1 rejects S.
2. Remaining cofactor R: deterministic Miller–Rabin with the first 13
   prime bases (valid below 3.317e24) — prime R rejects;
   perfect-power R accepts (prime exponents are multiples of the
   exponent, hence >= 2);
   otherwise full Pollard–Brent factorization in unsigned __int128
   (40-bit-split mulmod) and exponent check.

Anchors / controls:
- N=15 and N=20 runs reproduce exactly the known 26 powerful sums
  (18 perfect powers + 7 powerful non-powers + 1), largest as above.
- An earlier GMP-based solver (`src/powerful.c`) and the optimized
  solver (`src/powerful2.c`) agree on the full N=20 list. The N=22
  census was run with the optimized solver in 16 chunks (logs in
  `logs/`). A first attempt at N=24 was checkpointed at 8/16 chunks
  and abandoned for time; no N=24 claim is made.
- `src/adversarial.py`: independent Python-stdlib implementation
  (direct mask enumeration, own Miller–Rabin/Pollard rho), run at
  N=17, agrees with the C list restricted to indices <= 17.
- `src/verify.py`: quick stdlib check of the claimed list term by term,
  with a planted-fault self-test (`--self-test=planted`, exit 10).

## Reproduction

```
gcc -O3 -march=native -o powerful2 src/powerful2.c -lm
./powerful2 20                 # anchor: powerful=26
for c in $(seq 0 15); do ./powerful2 22 $c 16 > chunk_$c.log 2>&1 & done; wait
grep -h POWERFUL chunk_*.log   # 26 lines
python3 src/verify.py          # CONTROL_OK
python3 src/verify.py --self-test=planted   # VIOLATION, exit 10
python3 src/adversarial.py 17  # RESULT N=17 powerful=26
```
The GMP solver additionally needs libgmp:
`gcc -O3 -o powerful src/powerful.c -lgmp` (on this machine it was
linked against the system libgmp.so.10 directly; no gmp.h was used).

## Caveats

- Exhaustive only through index 22; sums using larger indices are not
  addressed. Finiteness remains open.
- Novelty search gaps are declared in `NOVELTY.md` (OEIS page/b-file
  and teorth database not retrieved directly).
- Deterministic Miller–Rabin bound: first 13 prime bases are a
  deterministic test below 3,317,044,064,679,887,385,961,981
  (standard result); all subset sums here are < 1.18e21.

## Disclosure

Author: David Balsa <davidbp87@gmail.com>. Consent: yes. This work was
produced by Muse (Meta) Spark 1.3 under David's authorization; David
authorized the work and did not personally check the mathematics or
code. No peer review. AI-generated research artifact; treat accordingly.
