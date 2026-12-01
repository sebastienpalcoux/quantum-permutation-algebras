#!/usr/bin/env python3
"""Fiber functors used in the marked group-theoretical examples in the paper.

A fiber functor on the group-theoretical category C(P,1,L,1), of L-biequivariant
bundles on P, is given by a subgroup M of P with L M = P and a cocycle on M which is
nondegenerate on L n M.  A nondegenerate cocycle needs |L n M| to be a square, and
among groups of order 4 only the Klein group has one.  The script lists, for each
pair (P,L) used in the paper, the conjugacy classes of such M.  For L = P this lists
the twists of P itself, and for them we print the orbits of the Klein group on the points.
All subgroups are enumerated by adjoining elements until the subgroup lattice
closes; no bound on the number of generators is assumed.  The transitive
subgroup classes of S5 are computed and matched to the named examples.
Output: fiber_functors.log.  Pure Python.  Run: python3 fiber_functors.py
"""
LOG = open("fiber_functors.log", "w")
def say(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.write(s + "\n"); LOG.flush()
def mul(p, q): return tuple(p[i] for i in q)
def inv(p):
    r = [0] * len(p)
    for i, a in enumerate(p): r[a] = i
    return tuple(r)
def cyc(n, *cycles):
    p = list(range(n))
    for c in cycles:
        for a, b in zip(c, c[1:] + c[:1]): p[a - 1] = b - 1
    return tuple(p)
def closure(gens, n):
    e = tuple(range(n)); G = {e}; front = [e]
    while front:
        new = []
        for g in front:
            for s in gens:
                h = mul(s, g)
                if h not in G: G.add(h); new.append(h)
        front = new
    return frozenset(G)
_subgroup_cache = {}
def subgroups(P, n):
    """Enumerate the entire subgroup lattice, without a generator bound.

    Starting with the trivial group, adjoin every outside element to each
    discovered subgroup.  Any subgroup is reached along a chain of its own
    generators, so closure of this search proves completeness.  Elements in
    the same right H-coset give the same <H,g>, so one representative suffices.
    """
    key = (frozenset(P), n)
    if key in _subgroup_cache:
        return _subgroup_cache[key]
    elements = sorted(P)
    index = {g: i for i, g in enumerate(elements)}
    product = [[index[mul(a, b)] for b in elements] for a in elements]
    identity = index[tuple(range(n))]
    trivial = frozenset([identity])
    generators = {trivial: ()}
    pending = [trivial]
    for H in pending:
        covered = set(H)
        for g in range(len(elements)):
            if g in covered:
                continue
            covered.update(product[h][g] for h in H)
            gens = generators[H] + (g,)
            K = {identity}
            frontier = [identity]
            for x in frontier:
                for s in gens:
                    y = product[s][x]
                    if y not in K:
                        K.add(y)
                        frontier.append(y)
            K = frozenset(K)
            if K not in generators:
                generators[K] = gens
                pending.append(K)
    result = {frozenset(elements[i] for i in H) for H in pending}
    _subgroup_cache[key] = result
    return result
def classes(S, P):
    seen = set(); out = []
    for H in sorted(S, key=lambda H: (len(H), sorted(H))):
        if H in seen: continue
        orb = {frozenset(mul(mul(g, h), inv(g)) for h in H) for g in P}
        seen |= orb; out.append((H, len(orb)))
    return out
def is_klein(H): return len(H) == 4 and all(mul(h, h) == tuple(range(len(h))) for h in H)
def orbits(H, n):
    seen = set(); out = []
    for i in range(n):
        if i not in seen:
            O = {h[i] for h in H}; seen |= O; out.append(len(O))
    return sorted(out, reverse=True)
def name(H, n):
    return "order %d, orbits %s" % (len(H), orbits(H, n))

def report(title, P, L, n):
    say(title)
    S = subgroups(P, n)
    say("  subgroups of P: %d, of orders %s" % (len(S), sorted(set(len(H) for H in S))))
    found = 0; total = 0
    for M, size in classes(S, P):
        if len({mul(l, m) for l in L for m in M}) != len(P): continue
        I = frozenset(L) & M
        if len(I) == 1 or is_klein(I):
            found += 1
            # cocycle classes on M: the groups M met here are 1, C4, C5, S3 (trivial Schur multiplier)
            # and the Klein group (2 classes, one of them nondegenerate)
            abelian = all(mul(a, b) == mul(b, a) for a in M for b in M)
            if is_klein(M): mult = 2
            elif (abelian and len(M) in (1, 4, 5)) or (len(M) == 6 and not abelian): mult = 1
            else: raise ValueError("unexpected subgroup")
            nfun = mult if len(I) == 1 else 1
            total += nfun
            say("  M of %s, class of size %d, L n M of order %d%s: %d fiber functor(s)" % (name(M, n), size, len(I),
                "" if len(I) == 1 else ", Klein with orbits %s" % orbits(I, n), nfun))
    say("  admissible classes: %d, fiber functors: at most %d" % (found, total)); say("")

c = cyc
S4 = closure([c(4, (1, 2)), c(4, (1, 2, 3, 4))], 4)
S5 = closure([c(5, (1, 2)), c(5, (1, 2, 3, 4, 5))], 5)
A5 = closure([c(5, (1, 2, 3)), c(5, (1, 2, 3, 4, 5))], 5)
r, s, f = c(5, (1, 2, 3, 4, 5)), c(5, (2, 5), (3, 4)), c(5, (2, 3, 5, 4))
named_transitive = [("C5", closure([r], 5)),
                    ("D10", closure([r, s], 5)),
                    ("C5:C4", closure([r, f], 5)),
                    ("A5", A5), ("S5", S5)]
all_s5_subgroups = subgroups(S5, 5)
transitive_classes = [(M, size) for M, size in classes(all_s5_subgroups, S5)
                      if orbits(M, 5) == [5]]
say("Exhaustive transitive subgroup classes of S5")
say("  subgroup lattice size:", len(all_s5_subgroups))
matched_names = set()
for M, size in transitive_classes:
    matches = [label for label, candidate in named_transitive
               if any(frozenset(mul(mul(g, h), inv(g)) for h in M) == candidate
                      for g in S5)]
    assert len(matches) == 1, "Unclassified or multiply labelled transitive subgroup"
    label = matches[0]
    assert label not in matched_names, "Repeated named conjugacy class"
    matched_names.add(label)
    say("  %s: order %d, conjugacy class size %d" % (label, len(M), size))
assert matched_names == {label for label, _ in named_transitive}
say("  complete:", len(transitive_classes), "conjugacy classes"); say("")
report("P = S4, L = Z4: Rep(E_4)", S4, closure([c(4, (1, 2, 3, 4))], 4), 4)
report("P = S4, L = S3: Rep(S_4), in its realization as Rep of the dual of E_4", S4, closure([c(4, (1, 2)), c(4, (1, 2, 3))], 4), 4)
report("P = A5, L = A4: reversed entry of (A5,A4)", A5, closure([c(5, (1, 2, 3)), c(5, (2, 3, 4))], 5), 5)
report("P = S5, L = S4: reversed entry of (S5,S4)", S5, closure([c(5, (1, 2)), c(5, (1, 2, 3, 4))], 5), 5)
say("Twists of the transitive groups of degree 5 (L = P, so L n M = M must be a Klein group, or M = 1)"); say("")
for label, P in named_transitive:
    report("P = " + label, P, P, 5)
