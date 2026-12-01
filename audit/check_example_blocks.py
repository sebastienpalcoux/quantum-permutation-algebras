#!/usr/bin/env python3
"""Exact finite-set checks of the block degrees in the example table.

This independent program uses no numerical linear algebra or reproduction
program imports. For the Klein twists it lists every double coset M g M,
checks that the two transported cocycles have identical alternating forms
on M intersect g M g^-1, and applies the double-coset degree formula. Since
the intersection is abelian and the alternating form is trivial, its
projective representations are all one-dimensional over C.

For the bicrossed products C(L) # C[Z], it reconstructs the exact
factorization P = L Z and every Z-orbit on L. The cyclic stabilizers have
only one-dimensional representations, giving |Z_stab| blocks of degree
|orbit|. These are exact checks of block degrees, not of all fusion rules.

Run: python3 -B audit/check_example_blocks.py
The program writes only to stdout. Python standard library only.
"""

from collections import Counter
from itertools import permutations


def compose(p, q):
    return tuple(p[q[i]] for i in range(len(p)))


def inverse(p):
    return tuple(p.index(i) for i in range(len(p)))


def parity(p):
    return sum(p[i] > p[j] for i in range(len(p))
               for j in range(i + 1, len(p))) % 2


def group(n, alternating=False):
    return set(p for p in permutations(range(n))
               if not alternating or parity(p) == 0)


def permutation(n, *cycles):
    p = list(range(n))
    for cycle in cycles:
        for a, b in zip(cycle, cycle[1:] + cycle[:1]):
            p[a] = b
    return tuple(p)


def display(degrees):
    return " ".join(f"{d}^{count}" for d, count in sorted(degrees.items()))


def twist_blocks(name, P, a, b, expected):
    e = tuple(range(len(a)))
    assert compose(a, a) == compose(b, b) == e
    assert compose(a, b) == compose(b, a)
    coordinates = {e: (0, 0), a: (1, 0), b: (0, 1),
                   compose(a, b): (1, 1)}
    assert len(coordinates) == 4
    M = set(coordinates)
    assert M <= P

    def alternating(h, k):
        x, y = coordinates[h], coordinates[k]
        return (x[0] * y[1] - x[1] * y[0]) % 2

    remaining = set(P)
    degrees, intersections = Counter(), Counter()
    print(name)
    while remaining:
        g = min(remaining)
        gi = inverse(g)
        coset = {compose(compose(h, g), k) for h in M for k in M}
        assert coset <= remaining
        remaining -= coset
        I = M & {compose(compose(g, h), gi) for h in M}
        assert len(coset) * len(I) == 16
        transported = {h: compose(compose(gi, h), g) for h in I}
        assert set(transported.values()) <= M
        for h in I:
            for k in I:
                assert alternating(h, k) == alternating(transported[h],
                                                        transported[k])
        degree = 4 // len(I)
        degrees[degree] += len(I)
        intersections[len(I)] += 1
        print("  representative", "".join(str(i + 1) for i in g),
              "double_coset_size", len(coset), "intersection_order", len(I),
              "block_degree", degree, "multiplicity", len(I))
    assert sum(d * d * count for d, count in degrees.items()) == len(P)
    assert degrees == expected, (name, degrees, expected)
    print("  block degrees:", display(degrees))
    print("  double cosets by intersection order:", dict(sorted(intersections.items())))


def bicrossed_blocks(name, P, n, expected):
    e = tuple(range(n))
    z = tuple(list(range(1, n)) + [0])
    Z, power = [], e
    for _ in range(n):
        Z.append(power)
        power = compose(z, power)
    assert power == e and len(set(Z)) == n
    L = {p for p in P if p[-1] == n - 1}
    decomposition = {}
    for s in L:
        for x in Z:
            value = compose(s, x)
            assert value not in decomposition
            decomposition[value] = (s, x)
    assert set(decomposition) == P
    action = {(x, s): decomposition[compose(x, s)][0] for x in Z for s in L}
    for x in Z:
        for y in Z:
            for s in L:
                assert action[compose(x, y), s] == action[x, action[y, s]]
    remaining, degrees = set(L), Counter()
    print(name)
    while remaining:
        s = min(remaining)
        orbit = {action[x, s] for x in Z}
        assert orbit <= remaining
        remaining -= orbit
        stabilizer = sum(action[x, s] == s for x in Z)
        assert len(orbit) * stabilizer == len(Z)
        degrees[len(orbit)] += stabilizer
        print("  representative", "".join(str(i + 1) for i in s),
              "orbit_size", len(orbit), "stabilizer_order", stabilizer)
    normalizer = {g for g in P
                  if {compose(compose(g, x), inverse(g)) for x in Z} == set(Z)}
    assert degrees[1] == len(normalizer)
    assert sum(d * d * count for d, count in degrees.items()) == len(P)
    assert degrees == expected, (name, degrees, expected)
    print("  block degrees:", display(degrees), "; normalizer order:", len(normalizer))


def main():
    S4, A5, S5 = group(4), group(5, True), group(5)
    twist_blocks("S4 twist along <(12),(34)>", S4,
                 permutation(4, (0, 1)), permutation(4, (2, 3)), {1: 8, 4: 1})
    twist_blocks("S5 twist along <(12),(34)>", S5,
                 permutation(5, (0, 1)), permutation(5, (2, 3)), {1: 8, 2: 8, 4: 5})
    twist_blocks("A5 twist along its Klein subgroup", A5,
                 permutation(5, (0, 1), (2, 3)),
                 permutation(5, (0, 2), (1, 3)), {1: 12, 4: 3})
    bicrossed_blocks("K(S4,S3,C4)", S4, 4, {1: 8, 4: 1})
    bicrossed_blocks("K(A5,A4,C5)", A5, 5, {1: 10, 5: 2})
    bicrossed_blocks("K(S5,S4,C5)", S5, 5, {1: 20, 5: 4})
    print("All six exact block decompositions agree with the manuscript.")


if __name__ == "__main__":
    main()
