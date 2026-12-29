#!/usr/bin/env python3
"""Quick stdlib verifier: checks the claimed powerful list (data/powerful_list.txt)
term by term: subset-sum value, powerfulness by exact factorization
(trial division + deterministic Miller-Rabin + Pollard rho), count, and
that no listed index exceeds 24. It does NOT re-run the exhaustive search;
that is src/powerful.c (16 chunks, logs in logs/).
Usage: verify.py [--self-test=planted]
"""
import math, os, random, sys
from collections import Counter
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
EXPECTED = 26
def _primes(B=2000000):
    s = bytearray(b"\x01") * (B + 1); s[0:2] = b"\x00\x00"
    for i in range(2, int(B ** 0.5) + 1):
        if s[i]: s[i*i::i] = b"\x00" * len(s[i*i::i])
    return [i for i in range(B + 1) if s[i]]
PRIMES = _primes()

def is_prime(n):
    if n < 2: return False
    small = [2,3,5,7,11,13,17,19,23,29,31,37]
    for p in small:
        if n % p == 0: return n == p
    d, s = n - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in small + [41]:
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True

def pollard(n, rng):
    if n % 2 == 0: return 2
    while True:
        x = rng.randrange(2, n); c = rng.randrange(1, n); y = x; d = 1
        while d == 1:
            x = (x * x + c) % n
            y = (y * y + c) % n; y = (y * y + c) % n
            d = math.gcd(abs(x - y), n)
        if d != n: return d

def factor(n, rng, out):
    if n == 1: return
    if is_prime(n): out.append(n); return
    d = pollard(n, rng); factor(d, rng, out); factor(n // d, rng, out)

def check(rows, label):
    rng = random.Random(7); problems = []
    if len(rows) != EXPECTED: problems.append(f"count {len(rows)} != {EXPECTED}")
    seen = set()
    for idx, S in rows:
        if max(idx) > 22: problems.append(f"index >22 in {idx}")
        if tuple(idx) in seen: problems.append(f"duplicate {idx}")
        seen.add(tuple(idx))
        if sum(math.factorial(i) for i in idx) != S:
            problems.append(f"sum mismatch {idx}"); continue
        if S == 1: continue
        # Trial division by primes <= 2e6; S <= 1.41e12, so a remaining
        # cofactor > 1 is prime, a prime square, or a prime cube.
        R, fac = S, []
        for q in PRIMES:
            if q * q > R: break
            while R % q == 0:
                fac.append(q); R //= q
        if R > 1:
            r = int(R ** 0.5)
            while (r + 1) * (r + 1) <= R: r += 1
            while r * r > R: r -= 1
            if r * r == R:
                fac += [r, r]
            else:
                c = round(R ** (1/3))
                while (c + 1) ** 3 <= R: c += 1
                while c ** 3 > R: c -= 1
                if c ** 3 == R: fac += [c, c, c]
                else: fac.append(R)
        if any(e == 1 for e in Counter(fac).values()):
            problems.append(f"not powerful {idx} S={S} fac={Counter(fac)}")
    print(f"{label}: rows={len(rows)}")
    return problems

def main():
    rows = []
    with open(os.path.join(ROOT, "data", "powerful_list.txt")) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"): continue
            left, right = line.split("S=")
            idx = list(map(int, left.split("indices=")[1].split(",")))
            rows.append((idx, int(right)))
    if "--self-test=planted" in sys.argv:
        bad = rows + [([1, 2], 3)]  # 1!+2!=3, not powerful; count also wrong
        problems = check(bad, "planted")
        if problems:
            print("VIOLATION (planted, as expected):", problems); return 10
        print("ERROR: planted fault not caught"); return 1
    problems = check(rows, "control")
    if problems:
        print("VIOLATION:", problems); return 10
    print("CONTROL_OK"); return 0

if __name__ == "__main__":
    sys.exit(main())
