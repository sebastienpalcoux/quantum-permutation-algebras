#!/usr/bin/env python3
"""Exact targeted checks accompanying the version-18 audit.

Uses rational arithmetic throughout the symmetric C2-cocycle counterexample.
No manuscript or bundled ancillary program is modified.
"""
from fractions import Fraction
from itertools import permutations, product
from pathlib import Path


def mul(p, q):
    return tuple(p[q[i]] for i in range(len(p)))


S3 = tuple(permutations(range(3)))
identity = (0, 1, 2)
swap = (1, 0, 2)
powers = (identity, swap)
bits = (0, 1)


def psi(a, b):
    return (-1) ** (a * b)


assert all(psi(a, b) == psi(b, a) for a, b in product(bits, repeat=2))
assert all(
    psi(a, b) * psi(a ^ b, c) == psi(b, c) * psi(a, b ^ c)
    for a, b, c in product(bits, repeat=3)
)


def project(f, a, b):
    return {
        g: sum(
            Fraction((-1) ** (a * i + b * j), 4)
            * f[mul(mul(powers[i], g), powers[j])]
            for i, j in product(bits, repeat=2)
        )
        for g in S3
    }


def star(f, h):
    fp = {(a, b): project(f, a, b) for a, b in product(bits, repeat=2)}
    hp = {(a, b): project(h, a, b) for a, b in product(bits, repeat=2)}
    # psi^{-1}=psi for this sign-valued cocycle.
    return {
        g: sum(
            psi(a, c) * psi(b, d) * fp[a, b][g] * hp[c, d][g]
            for a, b, c, d in product(bits, repeat=4)
        )
        for g in S3
    }


u13 = {g: Fraction(g[2] == 0) for g in S3}
u23 = {g: Fraction(g[2] == 1) for g in S3}
square = star(u13, u13)
expected = {g: (u13[g] - u23[g]) / 2 for g in S3}
assert square == expected
assert square != u13
print("PASS: symmetric normalized C2 cocycle satisfies every cocycle identity.")
print("PASS: on C(S3), u_13 star u_13 = (u_13-u_23)/2 != u_13, exactly.")
print("      g=(13): u_13=1, twisted square=1/2.")

# The code's V4 representative is psi((a,b),(c,d))=(-1)^(a*d).
V4 = tuple(product(bits, repeat=2))


def add(x, y):
    return (x[0] ^ y[0], x[1] ^ y[1])


def psi_v4(x, y):
    return (-1) ** (x[0] * y[1])


assert all(
    psi_v4(x, y) * psi_v4(add(x, y), z)
    == psi_v4(y, z) * psi_v4(x, add(y, z))
    for x, y, z in product(V4, repeat=3)
)
axes = (((0, 0), (1, 0)), ((0, 0), (0, 1)))
assert all(psi_v4(x, y) == 1 for axis in axes for x, y in product(axis, repeat=2))
assert psi_v4((1, 0), (0, 1)) / psi_v4((0, 1), (1, 0)) == -1
source = Path(__file__).resolve().parents[1] / "code/rank_matrices.py"
assert "al[0] * al2[1] + be[0] * be2[1]" in source.read_text()
print("PASS: the actual V4 code representative has trivial restriction to each axis.")
print("PASS: its alternating commutator is nontrivial, so the V4 class is nondegenerate.")

# Aff(9) diagnostic: a Singer generator reverses a nontrivial alternating form.
def matrix_product(A, B):
    return tuple(tuple(sum(A[i][k] * B[k][j] for k in range(2)) % 3 for j in range(2)) for i in range(2))


A = ((0, 1), (1, 1))
I = ((1, 0), (0, 1))
power = I
order = None
for j in range(1, 9):
    power = matrix_product(power, A)
    if power == I:
        order = j
        break
assert order == 8
assert (A[0][0] * A[1][1] - A[0][1] * A[1][0]) % 3 == 2


def act(A, x):
    return tuple(sum(A[i][k] * x[k] for k in range(2)) % 3 for i in range(2))


def alternating_exponent(x, y):
    return (x[0] * y[1] - x[1] * y[0]) % 3


N = tuple(product(range(3), repeat=2))
assert all(
    alternating_exponent(act(A, x), act(A, y))
    == (-alternating_exponent(x, y)) % 3
    for x, y in product(N, repeat=2)
)
assert alternating_exponent((1, 0), (0, 1)) != alternating_exponent(act(A, (1, 0)), act(A, (0, 1)))
print("PASS: the Aff(9) Singer matrix has order 8 and reverses the nontrivial alternating class.")
print("      Its Drinfeld twist is therefore not cocommutative, although its algebra remains C[Aff(9)].")
