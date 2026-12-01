#!/usr/bin/env python3
"""Rank matrices of finite quantum permutation groups.

For a finite quantum group K in S_n^+ with H = C(K) = sum of matrix blocks Y,
the rank matrix of Y is R_Y(i,j) = rank pi_Y(u_ij).  This script builds H by
structure constants in 3 families (group duals, bicrossed products, cocycle
twists of finite groups), checks that u is a magic matrix generating H, splits
H into blocks through its center, and verifies

    sum_Y d_Y R_Y = (D/m) J  on each orbit of size m,

together with the row and column sums d_Y, and the fact that the products R_X R_Y
stay in the linear span of the rank matrices.

These are numerical consistency checks with floating-point tolerances.
Associativity is sampled; the largest bialgebra test is also sampled.
Linear-span closure does not certify nonnegative integral fusion coefficients.

Output: the table of examples in the paper, written to rank_matrices.log.
Needs numpy only.  Run: python3 rank_matrices.py
"""
import itertools, sys, time
import numpy as np

LOG = open("rank_matrices.log", "w") if __name__ == "__main__" else None
def say(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    if LOG: LOG.write(s + "\n"); LOG.flush()

# ---------------------------------------------------------------- permutations
def mul(p, q):                      # (p*q)(i) = p(q(i))
    return tuple(p[i] for i in q)
def inv(p):
    r = [0] * len(p)
    for i, a in enumerate(p): r[a] = i
    return tuple(r)
def cyc(n, *cycles):                # permutation of {0..n-1} from cycles on {1..n}
    p = list(range(n))
    for c in cycles:
        for a, b in zip(c, c[1:] + c[:1]): p[a - 1] = b - 1
    return tuple(p)
def closure(gens):
    n = len(gens[0]); e = tuple(range(n)); G = {e}; front = [e]
    while front:
        new = []
        for g in front:
            for s in gens:
                h = mul(s, g)
                if h not in G: G.add(h); new.append(h)
        front = new
    return sorted(G)

# ---------------------------------------------------------------- algebras
class Algebra:
    """Finite dimensional algebra, T[a,b,:] = coordinates of basis_a * basis_b."""
    def __init__(self, T, unit, name):
        self.T = T; self.D = T.shape[0]; self.unit = unit; self.name = name
    def L(self, x): return np.einsum('a,abc->cb', x, self.T)
    def R(self, x): return np.einsum('b,abc->ca', x, self.T)
    def prod(self, x, y): return np.einsum('a,b,abc->c', x, y, self.T)
    def check_assoc(self, trials=20, rng=np.random.default_rng(1)):
        err = 0
        for _ in range(trials):
            x, y, z = (rng.standard_normal(self.D) for _ in range(3))
            err = max(err, np.abs(self.prod(self.prod(x, y), z) - self.prod(x, self.prod(y, z))).max())
        return err
    def blocks(self, rng=np.random.default_rng(2)):
        """minimal central idempotents and block sizes"""
        D = self.D
        M = np.concatenate([np.transpose(self.T[:, b, :]) - np.transpose(self.T[b, :, :]) for b in range(D)])
        # rows: coordinates of a*e_b - e_b*a, linear in a
        _, s, vh = np.linalg.svd(M, full_matrices=True)
        r = D - int((s > 1e-8 * s[0]).sum())
        Z = vh[D - r:].conj().T                       # D x r, basis of the center
        z = Z @ (rng.standard_normal(r) + 1j * rng.standard_normal(r))
        Mz = np.linalg.lstsq(Z, self.L(z) @ Z, rcond=None)[0]
        _, W = np.linalg.eig(Mz)
        out = []
        for k in range(r):
            p = Z @ W[:, k]
            pp = self.prod(p, p)
            c = np.vdot(p, pp) / np.vdot(p, p)
            p = p / c
            assert np.abs(self.prod(p, p) - p).max() < 1e-7, "central idempotent"
            d2 = np.linalg.matrix_rank(self.L(p), tol=1e-7)
            d = int(round(d2 ** 0.5)); assert d * d == d2
            out.append((d, p))
        assert sum(d * d for d, _ in out) == D
        out.sort(key=lambda t: t[0])
        return out

def group_algebra(G):
    idx = {g: i for i, g in enumerate(G)}; D = len(G)
    T = np.zeros((D, D, D))
    for g in G:
        for h in G: T[idx[g], idx[h], idx[mul(g, h)]] = 1
    unit = np.zeros(D); unit[idx[tuple(range(len(G[0])))]] = 1
    return Algebra(T, unit, "group algebra"), idx

def fourier_family(G, idx, family):
    """family: list of lists of commuting generators; each generates H_i = product of cyclic groups.
    Returns the magic matrix of the group dual, as a dict (i,j) -> vector, and the orbits."""
    D = len(G); u = {}; orbits = []; base = 0
    for gens in family:
        orders = []
        for g in gens:
            k, h = 1, g
            while h != tuple(range(len(g))): h = mul(g, h); k += 1
            orders.append(k)
        labels = list(itertools.product(*[range(k) for k in orders]))      # elements and characters
        def elem(a):
            h = tuple(range(len(gens[0])))
            for g, m in zip(gens, a):
                for _ in range(m): h = mul(g, h)
            return h
        def chi(a, b):                                                      # character a at element b
            return np.exp(2j * np.pi * sum(x * y / k for x, y, k in zip(a, b, orders)))
        N = len(labels)
        P = {}
        for rho in labels:
            v = np.zeros(D, dtype=complex)
            for b in labels: v[idx[elem(b)]] += chi(rho, b) / N
            P[rho] = v
        for i, c in enumerate(labels):
            for j, d in enumerate(labels):
                rho = tuple((x - y) % k for x, y, k in zip(c, d, orders))
                u[(base + i, base + j)] = P[rho]
        orbits.append(list(range(base, base + N))); base += N
    return u, orbits, base

def bismash(G, F, Gam):
    """H = k^F # kGam for an exact factorization G = F Gam.  Basis (s,x) = e_s # x.
    x s = (x>s)(x<s), product (e_s#x)(e_t#y) = [s = x>t] e_s # xy,
    coproduct D(e_w#x) = sum_{pq=w} (e_p#x) (x) (e_q # ((x^-1 < p)^-1))."""
    dec = {}
    for f in F:
        for x in Gam: dec[mul(f, x)] = (f, x)
    assert len(dec) == len(G), "not an exact factorization"
    act = lambda x, s: dec[mul(x, s)]                 # x s = (x>s)(x<s)
    basis = [(s, x) for s in F for x in Gam]; idx = {b: i for i, b in enumerate(basis)}; D = len(basis)
    T = np.zeros((D, D, D))
    for (s, x) in basis:
        for (t, y) in basis:
            if s == act(x, t)[0]: T[idx[(s, x)], idx[(t, y)], idx[(s, mul(x, y))]] = 1
    e = tuple(range(len(G[0])))
    unit = np.zeros(D)
    for s in F: unit[idx[(s, e)]] = 1
    def second(x, p): return inv(act(inv(x), p)[1])
    def coproduct(w, x):
        return [((p, x), (mul(inv(p), w), second(x, p))) for p in F]
    return Algebra(T, unit, "bicrossed product"), idx, basis, coproduct, second

def bismash_magic(F, Gam, idx, second, gen):
    """magic matrix of the coideal kGam = C(dual of Gam), Gam cyclic generated by gen"""
    n = len(Gam); D = len(idx); e = tuple(range(len(gen)))
    powers = [e]
    for _ in range(n - 1): powers.append(mul(gen, powers[-1]))
    pos = {x: k for k, x in enumerate(powers)}
    a = np.zeros((n, n, D))                           # a[x,y] = sum_{p : second(x,p)=y} e_p # x
    for x in powers:
        for p in F: a[pos[x], pos[second(x, p)], idx[(p, x)]] += 1
    w = np.exp(2j * np.pi / n); u = {}
    for c in range(n):
        for d in range(n):
            v = np.zeros(D, dtype=complex)
            for kx in range(n):
                for ky in range(n): v += w ** (-c * kx + d * ky) / n * a[kx, ky]
            u[(c, d)] = v
    return u, [list(range(n))], n

def twisted_functions(G, a, b):
    """C(G) twisted by the bicharacter s(al,be) = (-1)^(al_1 be_2) on the dual of V = <a,b> = Z_2 x Z_2,
    on the left and on the right.  Basis: Dirac masses."""
    idx = {g: i for i, g in enumerate(G)}; D = len(G)
    V = [(i, j, mul(_pw(a, i), _pw(b, j))) for i in range(2) for j in range(2)]
    chars = [(p, q) for p in range(2) for q in range(2)]
    Q = np.zeros((16, D, D))                          # Q[(al,be), g, :] = bihomogeneous part of delta_g
    for ia, al in enumerate(chars):
        for ib, be in enumerate(chars):
            for g in G:
                for (i, j, v) in V:
                    for (k, l, w) in V:
                        sign = (-1) ** (al[0] * i + al[1] * j + be[0] * k + be[1] * l)
                        # (P f)(h) = 1/16 sum_{v,w} al(v) be(w) f(v h w), f = delta_g: h = v g w
                        Q[4 * ia + ib, idx[g], idx[mul(mul(v, g), w)]] += sign / 16
    S = np.zeros((16, 16))
    for ia, al in enumerate(chars):
        for ib, be in enumerate(chars):
            for ja, al2 in enumerate(chars):
                for jb, be2 in enumerate(chars):
                    S[4 * ia + ib, 4 * ja + jb] = (-1) ** (al[0] * al2[1] + be[0] * be2[1])
    T = np.einsum('igk,ihk->ghk', Q, np.einsum('ij,jhk->ihk', S, Q))
    return Algebra(T, np.ones(D), "twisted function algebra"), idx
def _pw(g, k):
    h = tuple(range(len(g)))
    for _ in range(k): h = mul(g, h)
    return h

def permutation_magic(G, idx, n):
    u = {}
    for i in range(n):
        for j in range(n):
            v = np.zeros(len(G))
            for g in G:
                if g[j] == i: v[idx[g]] = 1
            u[(i, j)] = v
    return u, [list(range(n))], n

# ---------------------------------------------------------------- the analysis
def analyze(name, A, u, orbits, n, extra=""):
    t0 = time.time(); D = A.D
    zero = np.zeros(D)
    U = lambda i, j: u.get((i, j), zero)
    # magic matrix
    err = 0
    for i in range(n):
        err = max(err, np.abs(sum(U(i, j) for j in range(n)) - A.unit).max(),
                  np.abs(sum(U(j, i) for j in range(n)) - A.unit).max())
        for j in range(n):
            err = max(err, np.abs(A.prod(U(i, j), U(i, j)) - U(i, j)).max())
            for k in range(n):
                if k != j:
                    err = max(err, np.abs(A.prod(U(i, j), U(i, k))).max(), np.abs(A.prod(U(j, i), U(k, i))).max())
    assert err < 1e-9, ("not magic", err)
    # generation
    S = np.array([A.unit] + [v for v in u.values()])
    def basis_of(S):
        _, s, vh = np.linalg.svd(S.astype(complex), full_matrices=False)
        return vh[: int((s > 1e-9 * s[0]).sum())]
    B = basis_of(S)
    while True:
        P = np.einsum('xa,yb,abc->xyc', B, np.array([v for v in u.values()], dtype=complex), A.T).reshape(-1, D)
        B2 = basis_of(np.concatenate([B, P]))
        if len(B2) == len(B): break
        B = B2
    assert len(B) == D, ("u does not generate", len(B), D)
    comm = max(np.abs(A.prod(x, y) - A.prod(y, x)).max() for x in list(u.values())[:n * n] for y in list(u.values())[:n * n])
    # blocks and rank matrices
    blocks = A.blocks()
    Rs = []
    for d, p in blocks:
        Lp = A.L(p); R = np.zeros((n, n), dtype=int)
        for (i, j), v in u.items():
            R[i, j] = round(np.linalg.matrix_rank(A.L(v) @ Lp, tol=1e-7) / d)
        Rs.append(R)
    tot = sum(d * R for (d, _), R in zip(blocks, Rs))
    qs = []
    for O in orbits:
        q = D // len(O); qs.append(q)
        assert D % len(O) == 0 and (tot[np.ix_(O, O)] == q).all(), "regular identity"
    mask = np.zeros((n, n), dtype=int)
    for O in orbits: mask[np.ix_(O, O)] = 1
    assert (tot * (1 - mask) == 0).all()
    for (d, _), R in zip(blocks, Rs):
        assert (R.sum(0) == d).all() and (R.sum(1) == d).all()
    # Numerical linear-span check only. Least squares does not establish
    # nonnegative integer fusion coefficients or identify the true fusion rules.
    distinct = []
    for R in Rs:
        if not any((R == S_).all() for S_ in distinct): distinct.append(R)
    basisR = np.array([R.flatten() for R in distinct], dtype=float).T
    worst = 0
    for X in distinct:
        for Y in distinct:
            c = np.linalg.lstsq(basisR, (X @ Y).flatten().astype(float), rcond=None)[0]
            worst = max(worst, np.abs(basisR @ c - (X @ Y).flatten()).max())
    assert worst < 1e-7, "products of rank matrices"
    degs = {}
    for d, _ in blocks: degs[d] = degs.get(d, 0) + 1
    perm = [R for (d, _), R in zip(blocks, Rs) if d == 1]
    # orbits of the classical subgroup on the points
    parent = list(range(n))
    def find(a):
        while parent[a] != a: a = parent[a]
        return a
    for R in perm:
        for i in range(n):
            for j in range(n):
                if R[i, j]: parent[find(i)] = find(j)
    cl_orb = sorted([sum(1 for i in range(n) if find(i) == r) for r in set(find(i) for i in range(n))], reverse=True)
    flat = sum(1 for (d, _), R in zip(blocks, Rs) if d > 1 and (R[np.ix_(orbits[0], orbits[0])] == 1).all() and len(orbits) == 1)
    maxentry = max(R.max() for R in Rs)
    say("%-22s n=%d  D=%d  orbits=%s  q=%s  degrees=%s  |K_class|=%d with orbits %s  commutative=%s  blocks with R=J: %d  max entry %d  (%.1fs) %s"
        % (name, n, D, [len(O) for O in orbits], qs, " ".join("%d^%d" % (d, m) for d, m in sorted(degs.items())),
           len(perm), cl_orb, comm < 1e-9, flat, maxentry, time.time() - t0, extra))
    return blocks, Rs

def check_bialgebra(A, idx, basis, coproduct, sample=None, rng=np.random.default_rng(3)):
    """D(ab) = D(a)D(b) on basis elements (all pairs, or a random sample)"""
    D = A.D
    def delta(k):
        M = np.zeros((D, D))
        for (l, r) in coproduct(*basis[k]): M[idx[l], idx[r]] += 1
        return M
    Dl = [delta(k) for k in range(D)]
    pairs = [(a, b) for a in range(D) for b in range(D)]
    if sample: pairs = [pairs[i] for i in rng.choice(len(pairs), sample, replace=False)]
    err = 0
    for a, b in pairs:
        lhs = np.zeros((D, D))
        for c in np.nonzero(A.T[a, b])[0]: lhs = lhs + A.T[a, b, c] * Dl[c]
        la, ra = np.nonzero(Dl[a]); lb, rb = np.nonzero(Dl[b])
        rhs = np.zeros((D, D))
        for x, y in zip(la, ra):
            for z, t in zip(lb, rb):
                p = np.nonzero(A.T[x, z])[0]; q = np.nonzero(A.T[y, t])[0]
                if len(p) and len(q): rhs[p[0], q[0]] += 1
        err = max(err, np.abs(lhs - rhs).max())
    return err

def check_corep(A, idx, basis, coproduct, u, n):
    """D(u_ij) = sum_k u_ik (x) u_kj"""
    D = A.D; err = 0
    Dl = np.zeros((D, D, D))
    for k in range(D):
        for (l, r) in coproduct(*basis[k]): Dl[k, idx[l], idx[r]] += 1
    for i in range(n):
        for j in range(n):
            lhs = np.einsum('k,kxy->xy', u[(i, j)], Dl)
            rhs = sum(np.outer(u[(i, k)], u[(k, j)]) for k in range(n))
            err = max(err, np.abs(lhs - rhs).max())
    return err

if __name__ == "__main__":
    say("Rank matrices of finite quantum permutation groups"); say("")
    say("Group duals, with their Fourier families")
    def dual(name, n, gens, family):
        G = closure(gens); A, idx = group_algebra(G)
        u, orbits, N = fourier_family(G, idx, family)
        return analyze(name, A, u, orbits, N)
    c = lambda n, *cy: cyc(n, *cy)
    dual("dual S3 (Z2,Z2)", 3, [c(3, (1, 2)), c(3, (2, 3))], [[c(3, (1, 2))], [c(3, (2, 3))]])
    dual("dual S3 (Z3,Z2)", 3, [c(3, (1, 2, 3)), c(3, (1, 2))], [[c(3, (1, 2, 3))], [c(3, (1, 2))]])
    r4, s4 = c(4, (1, 2, 3, 4)), c(4, (1, 3))
    dual("dual D4 (Z2,Z2)", 4, [r4, s4], [[s4], [mul(s4, r4)]])
    dual("dual Q8 (Z4,Z4)", 8, [c(8, (1, 2, 3, 4), (5, 6, 7, 8)), c(8, (1, 5, 3, 7), (2, 8, 4, 6))],
         [[c(8, (1, 2, 3, 4), (5, 6, 7, 8))], [c(8, (1, 5, 3, 7), (2, 8, 4, 6))]])
    r5, s5 = c(5, (1, 2, 3, 4, 5)), c(5, (2, 5), (3, 4))
    dual("dual D5 (Z2,Z2)", 5, [r5, s5], [[s5], [mul(s5, r5)]])
    f20 = [c(5, (1, 2, 3, 4, 5)), c(5, (2, 3, 5, 4))]
    dual("dual F20 (Z4,Z4)", 5, f20, [[f20[1]], [mul(mul(f20[0], f20[1]), inv(f20[0]))]])
    dic = [c(9, (1, 2, 3, 4, 5), (6, 8), (7, 9)), c(9, (2, 5), (3, 4), (6, 7, 8, 9))]
    dual("dual Dic5 (Z4,Z4)", 9, dic, [[dic[1]], [mul(mul(dic[0], dic[1]), inv(dic[0]))]])
    dual("dual A4 (Z3,Z3)", 4, [c(4, (1, 2, 3)), c(4, (2, 3, 4))], [[c(4, (1, 2, 3))], [c(4, (2, 3, 4))]])
    dual("dual A4 (Z3,Klein)", 4, [c(4, (1, 2, 3)), c(4, (2, 3, 4))],
         [[c(4, (1, 2, 3))], [c(4, (1, 2), (3, 4)), c(4, (1, 3), (2, 4))]])
    dual("dual A5 (Z3,Z3)", 5, [c(5, (1, 2, 3)), c(5, (3, 4, 5))], [[c(5, (1, 2, 3))], [c(5, (3, 4, 5))]])
    say(""); say("Bicrossed products C(F) # C*(Z_n), duals of E_n, acting on the n points of the dual of Z_n")
    def bicrossed(name, n, Ggens, Fgens):
        G = closure(Ggens); F = closure(Fgens); gen = c(n, tuple(range(1, n + 1))); Gam = closure([gen])
        A, idx, basis, coproduct, second = bismash(G, F, Gam)
        e1 = A.check_assoc()
        e2 = check_bialgebra(A, idx, basis, coproduct, sample=None if A.D <= 60 else 600)
        u, orbits, N = bismash_magic(F, Gam, idx, second, gen)
        e3 = check_corep(A, idx, basis, coproduct, u, N)
        assert max(e1, e2, e3) < 1e-9, (e1, e2, e3)
        return analyze(name, A, u, orbits, N, extra="bialgebra and corepresentation checked")
    bicrossed("dual E4  (S4=S3.Z4)", 4, [c(4, (1, 2)), c(4, (1, 2, 3, 4))], [c(4, (1, 2)), c(4, (1, 2, 3))])
    bicrossed("dual E5' (A5=A4.Z5)", 5, [c(5, (1, 2, 3)), c(5, (1, 2, 3, 4, 5))], [c(5, (1, 2, 3)), c(5, (2, 3, 4))])
    bicrossed("dual E5  (S5=S4.Z5)", 5, [c(5, (1, 2)), c(5, (1, 2, 3, 4, 5))], [c(5, (1, 2)), c(5, (1, 2, 3, 4))])
    say(""); say("Twists of S_n along the Klein group <(12),(34)>")
    def twist(name, n):
        G = closure([c(n, (1, 2)), c(n, tuple(range(1, n + 1)))])
        A, idx = twisted_functions(G, c(n, (1, 2)), c(n, (3, 4)))
        assert A.check_assoc() < 1e-9
        u, orbits, N = permutation_magic(G, idx, n)
        return analyze(name, A, u, orbits, N)
    twist("twist of S4", 4)
    twist("twist of S5", 5)
    # the twist of A5 along its Klein subgroup acts on 4 points; here only the algebra structure
    G = closure([c(5, (1, 2, 3)), c(5, (1, 2, 3, 4, 5))])
    A, idx = twisted_functions(G, c(5, (1, 2), (3, 4)), c(5, (1, 3), (2, 4)))
    assert A.check_assoc() < 1e-9
    degs = {}
    for d, _ in A.blocks(): degs[d] = degs.get(d, 0) + 1
    say("%-22s D=%d  degrees=%s  (algebra structure only)" % ("twist of A5", A.D, " ".join("%d^%d" % (d, m) for d, m in sorted(degs.items()))))
    # the twist of S4 along its normal Klein subgroup is classical
    G = closure([c(4, (1, 2)), c(4, (1, 2, 3, 4))])
    A, idx = twisted_functions(G, c(4, (1, 2), (3, 4)), c(4, (1, 3), (2, 4)))
    assert A.check_assoc() < 1e-9
    say("%-22s D=%d  commutative=%s" % ("S4, normal Klein", A.D, bool(np.abs(A.T - A.T.transpose(1, 0, 2)).max() < 1e-12)))
    say(""); say("all checks passed")
