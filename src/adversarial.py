#!/usr/bin/env python3
"""Independent adversarial implementation (Python stdlib only).

Enumerates nonempty subsets of {1!,...,N!} (default N=17) by direct mask
iteration, factors each subset-sum by trial division + deterministic
Miller-Rabin + Pollard rho (all written here, no shared code with the C
solver), and lists the powerful sums. Compare with the C solver output.
"""
import math, random, sys
from collections import Counter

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
        else:
            return False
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
    d = pollard(n, rng)
    factor(d, rng, out); factor(n // d, rng, out)

SMALL = [2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97]
def powerful(n, rng):
    if n == 1: return True
    R = n
    for p in SMALL:
        if R % p == 0:
            e = 0
            while R % p == 0: R //= p; e += 1
            if e == 1: return False
    if R == 1: return True
    fac = []
    factor(R, rng, fac)
    return all(e >= 2 for e in Counter(fac).values())

def main():
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 17
    rng = random.Random(20261229)
    fact = [math.factorial(i) for i in range(1, N + 1)]
    found = []
    for mask in range(1, 1 << N):
        S = sum(fact[i] for i in range(N) if mask >> i & 1)
        if powerful(S, rng):
            idx = [i + 1 for i in range(N) if mask >> i & 1]
            found.append((S, idx))
            print(f"POWERFUL indices={','.join(map(str,idx))} S={S}")
    print(f"RESULT N={N} powerful={len(found)}")
    return 0

if __name__ == "__main__":
    sys.exit(main())
