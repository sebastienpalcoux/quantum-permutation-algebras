#!/usr/bin/env python3
"""Divisibility tests for a finite quantum group S_n < K < S_n^+ of order D = n! I,
whose representation category is weakly group-theoretical (the symmetric-group restriction section).

If K agrees with S_n^+ through degree 2b,   then d_j divides D          for j <= b.
If K agrees with S_n^+ through degree 2b+1, then n e_j^2 divides D^2    for j <= b.
Here d_0 = 1, d_1 = n-1, e_0 = 1, e_1 = n-2, both with x_{j+1} = (n-2) x_j - x_{j-1}.
For each n and each degree the script prints the smallest I allowed by the first test
alone, and by both tests.  Output: divisibility.log.  Pure Python.
Run: python3 divisibility.py
"""
from math import factorial
LOG = open("divisibility.log", "w")
def say(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.write(s + "\n"); LOG.flush()
def factor(m):
    f = {}; p = 2
    while p * p <= m:
        while m % p == 0: f[p] = f.get(p, 0) + 1; m //= p
        p += 1
    if m > 1: f[m] = f.get(m, 0) + 1
    return f
def val(m, p):
    k = 0
    while m % p == 0: m //= p; k += 1
    return k
say("%3s %6s  %-28s %-24s %14s %14s" % ("n", "degree", "d_1..d_b", "e_1..e_c", "regular only", "both tests"))
for n in range(6, 11):
    d = [1, n - 1]; e = [1, n - 2]
    for j in range(1, 5):
        d.append((n - 2) * d[j] - d[j - 1]); e.append((n - 2) * e[j] - e[j - 1])
    N = factorial(n)
    for t in (6, 7, 8, 9):
        b, c = t // 2, (t - 1) // 2
        primes = set(factor(n))
        for j in range(1, b + 1): primes |= set(factor(d[j]))
        for j in range(1, c + 1): primes |= set(factor(e[j]))
        I1 = I2 = 1
        for p in sorted(primes):
            reg = max(val(d[j], p) for j in range(1, b + 1))
            mod = max(-(-(val(n, p) + 2 * val(e[j], p)) // 2) for j in range(0, c + 1))
            I1 *= p ** max(0, reg - val(N, p))
            I2 *= p ** max(0, max(reg, mod) - val(N, p))
        # direct verification of the two divisibilities for D = n! I2
        D = N * I2
        assert all(D % d[j] == 0 for j in range(1, b + 1)) and all((D * D) % (n * e[j] ** 2) == 0 for j in range(1, c + 1))
        say("%3d %6d  %-28s %-24s %14d %14d" % (n, t, d[1:b + 1], e[1:c + 1], I1, I2))
