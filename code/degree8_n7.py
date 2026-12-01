#!/usr/bin/env python3
"""Degree-eight exclusion at n=7, modulo p=1048433.

Adapted from Claude and Teo, anc/tyson.py (Hexagon 2611.00001v1),
https://hexagonmath.org/api/v1/works/2611.00001v1/source?path=anc%2Ftyson.py
Source-text SHA-256: 71a56958b037a12f7a895b0f750402905f2a021d2e199933ba810f8f15f30014
The partition-contraction routines, rotation decomposition and Macaulay
elimination below are their method. The n=7 adaptation fixes the unique
Möbius relation by the rotation-orbit normalization described in the paper.

Run: python3 degree8_n7.py > degree8_n7.out
Requires Python 3, NumPy, SciPy. No input data or internet access needed.
The exact half-turn theorem (Claude--Teo, Theorem 9.9) is used by reference;
this script verifies the normalized even-sector elimination from scratch.
The integral homogeneous system is in all 2710 crossing coordinates: all
single-leg sums and adjacent merges have zero crossing part, L(x)=0,
(R^4-I)x=0, and every used quadratic/triple contraction and all eight
simultaneous rotations have zero final crossing coordinates. Computations
in rotation eigen-coordinates concern its special fibre. Sector coordinate
cubes are used only over F_p; their individual memberships are not lifted.

All arithmetic is exact modulo p. On this path the longest cubic character
block has 4089 columns. Each float64 dot product has fewer than 8192
products of residues <2^20 (the second cubic contraction uses at most 60
terms with one factor<2p), hence every sum is <2^53. float32 arrays only
store integer residues or sums <2p<2^21. Integer products stay <2^63.
The symmetrized first_forms_g outputs twice the contraction, a unit factor.
"""
import sys, os, time, itertools, random
for _v in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_v] = '3'
import numpy as np
import scipy.sparse as sp

# ======================================================================= partitions
def set_partitions(k):
    def rec(l):
        if l == 0:
            yield []; return
        for q in rec(l - 1):
            for i in range(len(q)): yield q[:i] + [q[i] + [l - 1]] + q[i + 1:]
            yield q + [[l - 1]]
    return list(rec(k))
def canon(blocks): return tuple(sorted(tuple(sorted(b)) for b in blocks if b))
def noncrossing(P):
    for A, B in itertools.permutations(P, 2):
        for a1, a2 in itertools.combinations(A, 2):
            for b1, b2 in itertools.combinations(B, 2):
                if a1 < b1 < a2 < b2: return False
    return True
_PARTS = {}
def parts(k):
    if k not in _PARTS: _PARTS[k] = sorted(canon([set(b) for b in q]) for q in set_partitions(k))
    return _PARTS[k]
def crossing_parts(k): return [q for q in parts(k) if not noncrossing(q)]
def delete_leg(P, i, k):
    sing = any(b == (i,) for b in P)
    return sing, canon([set(x if x < i else x - 1 for x in b if x != i) for b in P])
def merge(P, i, j, k):
    bi = [b for b in P if i in b][0]; bj = [b for b in P if j in b][0]
    blocks = [set(b) for b in P if b not in (bi, bj)] + [set(bi) | set(bj)]
    if j == i + 1:
        f = lambda x: x if x < j else x - 1
        return canon([set(f(x) for x in b if x != j) for b in blocks])
    return canon([set(x for x in b if x != i) for b in blocks])
def labels(P_list, k):
    L = np.zeros((len(P_list), k), dtype=np.int8); nb = np.zeros(len(P_list), dtype=np.int8)
    for a, P in enumerate(P_list):
        for bi, B in enumerate(sorted(P)):
            for x in B: L[a, x] = bi
        nb[a] = len(P)
    return L, nb
def decode(code, nout):
    r = []
    for _ in range(nout): r.append(int(code % 16)); code //= 16
    return tuple(reversed(r))
def rgs_partition(rgs):
    bl = {}
    for i, l in enumerate(rgs): bl.setdefault(l, set()).add(i)
    return canon(list(bl.values()))

# ======================================================================= linear algebra mod p
class BatchRank:
    """Row space mod p (p < 2^20), kept in reduced row echelon form; rows added in batches (float64 GEMMs)."""
    def __init__(self, dim, p):
        self.p = p; self.dim = dim; self.B = np.zeros((0, dim)); self.piv = []
    def reduce(self, X):
        p = self.p; X = np.mod(np.asarray(X, dtype=np.float64), p)
        if self.B.shape[0]:
            for c0 in range(0, len(self.piv), 4096):          # chunks of <= 4096 terms keep sums < 2^53
                pv = self.piv[c0:c0 + 4096]
                X = np.mod(X - np.mod(X[:, pv] @ self.B[c0:c0 + 4096], p), p)
        return X
    def add(self, X):
        p = self.p
        if len(X) == 0 or len(self.piv) == self.dim: return 0
        X = self.reduce(X)
        X = X[np.any(X != 0, axis=1)]
        if len(X) == 0: return 0
        X = X.astype(np.int64); newrows = []; newpiv = []
        for i in range(X.shape[0]):
            v = X[i]
            for c, r in zip(newpiv, newrows):
                if v[c]: v = (v - v[c] * r) % p
            nz = np.flatnonzero(v)
            if len(nz) == 0: continue
            c = nz[0]; v = (v * pow(int(v[c]), p - 2, p)) % p
            for t in range(len(newrows)):
                if newrows[t][c]: newrows[t] = (newrows[t] - newrows[t][c] * v) % p
            newrows.append(v); newpiv.append(c)
            if len(newpiv) + len(self.piv) == self.dim: break
        if not newrows: return 0
        Nw = np.array(newrows, dtype=np.float64)
        if self.B.shape[0]: self.B = np.mod(self.B - np.mod(self.B[:, newpiv] @ Nw, p), p)
        self.B = np.vstack([self.B, Nw]); self.piv += newpiv
        return len(newrows)
    def contains(self, v):
        return not np.any(self.reduce(np.asarray(v, dtype=np.float64)[None, :]))
    @property
    def rank(self): return len(self.piv)
    @property
    def gap(self): return self.dim - len(self.piv)

def nullspace_mod(M, p):
    M = np.mod(M, p).astype(np.float64); rows, cols = M.shape; r = 0; piv = []
    for c in range(cols):
        if r == rows: break
        nz = np.flatnonzero(M[r:, c])
        if len(nz) == 0: continue
        pr = r + nz[0]
        if pr != r: M[[r, pr]] = M[[pr, r]]
        M[r] = np.mod(M[r] * pow(int(M[r, c]), p - 2, p), p)
        oth = np.flatnonzero(M[:, c]); oth = oth[oth != r]
        if len(oth): M[oth] = np.mod(M[oth] - np.mod(np.outer(M[oth, c], M[r]), p), p)
        piv.append(c); r += 1
    ps = set(piv); fr = [c for c in range(cols) if c not in ps]
    Nm = np.zeros((cols, len(fr)), dtype=np.int64)
    for b, f in enumerate(fr):
        Nm[f, b] = 1
        for i, pc in enumerate(piv): Nm[pc, b] = int(-M[i, f]) % p
    return Nm

# ======================================================================= K_k(N) in the rotation eigenbasis
def eigenbasis(k, N, p):
    """Basis of K_k(N) mod p by eigenvectors of the rotation of the k legs: R w_b = omega^chars[b] w_b.
    On the omega^j eigenspace the leg-sums and merges at all legs reduce to those at leg 0."""
    crk = crossing_parts(k); crl = crossing_parts(k - 1)
    idx = {P: a for a, P in enumerate(crk)}; il = {q: a for a, q in enumerate(crl)}
    rot = lambda P: canon([set((x + 1) % k for x in B) for B in P])
    seen = set(); orbits = []
    for P in crk:
        if P in seen: continue
        orb = [P]; Q = rot(P)
        while Q != P: orb.append(Q); Q = rot(Q)
        seen.update(orb); orbits.append(orb)
    img = {}
    for P in crk:
        s, q = delete_leg(P, 0, k); m = merge(P, 0, 1, k); img[P] = (il.get(q, -1), s, il.get(m, -1))
    primes = [r for r in range(2, k + 1) if k % r == 0 and all(r % s for s in range(2, r))]
    g = next(x for x in range(2, p) if all(pow(x, (p - 1) // r, p) != 1 for r in set(primes + [2])))
    om = pow(g, (p - 1) // k, p)
    cols_all = []; chars = []; dims = []
    for j in range(k):
        cols = [o for o in orbits if (j * len(o)) % k == 0]
        V = []; M = np.zeros((2 * len(crl), len(cols)), dtype=np.int64)
        for c, orb in enumerate(cols):
            ent = []
            for t, Q in enumerate(orb):
                w = sum(pow(om, (-j * (t + u * len(orb))) % k, p) for u in range(k // len(orb))) % p
                ent.append((idx[Q], w)); a, s, b = img[Q]
                if a >= 0: M[a, c] = (M[a, c] + w * (N if s else 1)) % p
                if b >= 0: M[len(crl) + b, c] = (M[len(crl) + b, c] + w) % p
            V.append(ent)
        Nm = nullspace_mod(M, p); dims.append(Nm.shape[1])
        for b in range(Nm.shape[1]):
            v = np.zeros(len(crk), dtype=np.int64)
            for c in np.flatnonzero(Nm[:, b]):
                for a, w in V[c]: v[a] = (v[a] + int(Nm[c, b]) * w) % p
            cols_all.append(v); chars.append(j)
    W = np.array(cols_all, dtype=np.float64).T if cols_all else np.zeros((len(crk), 0))
    return crk, W, np.array(chars, dtype=int), dims

def check_kernel(crk, W, k, N, p):
    """Independent check: all leg-sums and merges of every basis vector have zero crossing part mod p."""
    crl = crossing_parts(k - 1); il = {q: a for a, q in enumerate(crl)}
    for i in range(k):
        for typ in 'dm':
            rows, cols, vals = [], [], []
            for a, P in enumerate(crk):
                if typ == 'd':
                    s, q = delete_leg(P, i, k); c = N if s else 1
                else:
                    q = merge(P, i, (i + 1) % k, k); c = 1
                if q in il: rows.append(il[q]); cols.append(a); vals.append(c)
            A = sp.csr_matrix((np.array(vals, dtype=np.float64), (rows, cols)), shape=(len(crl), len(crk)))
            if np.any(np.mod(A @ W, p)): return False
    return True

# ======================================================================= ribbons (asymmetric)
def outs_g(kx, ky, conf):
    s, t, j, o1, o2 = conf
    xs = [(s + i) % kx for i in range(j)]; ys = [(t + j - 1 - i) % ky for i in range(j)]
    outs = [('x', (s + j + i) % kx) for i in range(kx - j)]
    if o1: outs.append(('x', xs[0]))
    outs += [('y', (t + j + i) % ky) for i in range(ky - j)]
    if o2 and j > 1: outs.append(('x', xs[-1]))
    return xs, ys, outs

def pair_keys_g(Lp, nbp, kx, Lq, nbq, ky, conf, prow):
    """For partitions prow of the x side against all partitions of the y side: output partition code, closed loops."""
    xs, ys, outs = outs_g(kx, ky, conf)
    m = len(prow); n = Lq.shape[0]; T = kx + ky
    lab = np.empty((m, n, T), dtype=np.int8); lab[:] = np.arange(T, dtype=np.int8)
    lx = Lp[prow]; ly = Lq + kx
    for x, y in zip(xs, ys):
        u = np.broadcast_to(lx[:, x][:, None], (m, n)); v = np.broadcast_to(ly[:, y][None, :], (m, n))
        ru = np.take_along_axis(lab, u[:, :, None].astype(np.int64), 2)[:, :, 0]
        rv = np.take_along_axis(lab, v[:, :, None].astype(np.int64), 2)[:, :, 0]
        lab = np.where(lab == rv[:, :, None], ru[:, :, None], lab)
    oc = []
    for side, v in outs:
        node = np.broadcast_to(lx[:, v][:, None], (m, n)) if side == 'x' else np.broadcast_to(ly[:, v][None, :], (m, n))
        oc.append(np.take_along_axis(lab, node[:, :, None].astype(np.int64), 2)[:, :, 0])
    oc = np.stack(oc, axis=2); nout = oc.shape[2]
    rgs = np.zeros_like(oc); seen = np.full((m, n, T), -1, dtype=np.int8); cnt = np.zeros((m, n), dtype=np.int8)
    ii, jj = np.meshgrid(np.arange(m), np.arange(n), indexing='ij')
    for o in range(nout):
        lbl = oc[:, :, o].astype(np.int64); cur = seen[ii, jj, lbl]; new = cur < 0
        seen[ii[new], jj[new], lbl[new]] = cnt[new]; rgs[:, :, o] = np.where(new, cnt, cur); cnt = cnt + new
    code = np.zeros((m, n), dtype=np.int64)
    for o in range(nout): code = code * 16 + rgs[:, :, o]
    valid = np.zeros((m, n, T), dtype=bool)
    valid[:, :, :kx] = (np.arange(kx)[None, :] < nbp[prow][:, None])[:, None, :]
    valid[:, :, kx:] = (np.arange(ky)[None, :] < nbq[:, None])[None, :, :]
    isroot = valid & (lab == np.arange(T, dtype=np.int8)[None, None, :])
    closed = (isroot.sum(axis=2) - cnt).astype(np.int8)
    return code, closed, nout

def is_crossing(cache, u, nout):
    key = (int(u), nout)
    if key not in cache: cache[key] = nout >= 4 and not noncrossing(rgs_partition(decode(int(u), nout)))
    return cache[key]

def config_quadrics(L, nb, k, conf, Wy, N, p, cache, chunk=50, kbatch=64):
    """Ribbon conf on x (x) x (x with k legs): for every crossing output partition, the coefficients of
    y_a y_b (a <= b) of its coordinate, mod p.  Returns dict code -> float32 row."""
    n, d = Wy.shape
    iu0, iu1 = np.triu_indices(d); offd = (iu0 != iu1).astype(np.float64)
    Npow = np.array([pow(N, e, p) for e in range(2 * k + 2)], dtype=np.float64)
    acc = {}
    for c0 in range(0, n, chunk):
        prow = np.arange(c0, min(n, c0 + chunk)); m = len(prow)
        code, closed, nout = pair_keys_g(L, nb, k, L, nb, k, conf, prow)
        if nout < 4: return {}
        uc, inv = np.unique(code.ravel(), return_inverse=True)
        keep = np.array([i for i, u in enumerate(uc) if is_crossing(cache, u, nout)], dtype=np.int64)
        if len(keep) == 0: continue
        kmap = -np.ones(len(uc), dtype=np.int64); kmap[keep] = np.arange(len(keep))
        kidx = kmap[inv.ravel()]; sel = kidx >= 0
        P_ = np.repeat(np.arange(m), n)[sel]; Q_ = np.tile(np.arange(n), m)[sel]
        S = sp.csr_matrix((Npow[closed.ravel()[sel]], (kidx[sel] * m + P_, Q_)), shape=(len(keep) * m, n))
        SW = np.mod(S @ Wy, p).reshape(len(keep), m, d)
        WpT = Wy[prow].T
        for b0 in range(0, len(keep), kbatch):
            blk = SW[b0:b0 + kbatch]; nbk = blk.shape[0]
            G = np.mod(WpT @ blk.transpose(1, 0, 2).reshape(m, nbk * d), p).reshape(d, nbk, d).transpose(1, 0, 2)
            Tm = np.mod(G[:, iu0, iu1] + G[:, iu1, iu0] * offd[None, :], p).astype(np.float32)
            for t in range(nbk):
                u = int(uc[keep[b0 + t]])
                if u in acc: acc[u] = np.mod(acc[u] + Tm[t], p)
                else: acc[u] = Tm[t]
    return acc

def first_forms_g(Lc, nbc, k, conf, Wy, N, outP_index, p, chunk=100):
    """rho1(x (x) x) for x with k legs, all output partitions: Y[pi] = quadratic form (d x d, mod p)."""
    n, d = Wy.shape
    Npow = np.array([pow(N, e, p) for e in range(2 * k + 2)], dtype=np.float64)
    Y = np.zeros((len(outP_index), d, d))
    for c0 in range(0, n, chunk):
        prow = np.arange(c0, min(n, c0 + chunk))
        code, closed, nout = pair_keys_g(Lc, nbc, k, Lc, nbc, k, conf, prow)
        uc, inv = np.unique(code.ravel(), return_inverse=True)
        pidx = np.array([outP_index[rgs_partition(decode(int(u), nout))] for u in uc])
        P_ = np.repeat(prow, n); Q_ = np.tile(np.arange(n), len(prow))
        S = sp.csr_matrix((Npow[closed.ravel()], (inv.ravel() * len(prow) + (P_ - c0), Q_)), shape=(len(uc) * len(prow), n))
        SW = np.mod(S @ Wy, p).reshape(len(uc), len(prow), d); Wp = Wy[prow]
        for ui in range(len(uc)):
            Y[pidx[ui]] = np.mod(Y[pidx[ui]] + Wp.T @ SW[ui], p)
    return np.mod(Y + np.transpose(Y, (0, 2, 1)), p)

def second_cubics_g(Lout, nbout, k1, Lc, nbc, k, conf, Yflat, Wy, N, mmap, ncub, p, cache, chunk=60):
    """rho2 joining rho1(x (x) x) (k1 legs) with x (k legs): crossing coordinates, as rows over cubic monomials."""
    n, d = Wy.shape
    nz = np.flatnonzero(np.abs(Yflat).sum(axis=1) > 0)
    Npow = np.array([pow(N, e, p) for e in range(2 * k1 + 2)], dtype=np.float64)
    acc = {}
    for c0 in range(0, len(nz), chunk):
        prow = nz[c0:c0 + chunk]
        code, closed, nout = pair_keys_g(Lout, nbout, k1, Lc, nbc, k, conf, prow)
        if nout < 4: return []
        uc, inv = np.unique(code.ravel(), return_inverse=True)
        keep = np.array([i for i, u in enumerate(uc) if is_crossing(cache, u, nout)], dtype=np.int64)
        if len(keep) == 0: continue
        kmap = -np.ones(len(uc), dtype=np.int64); kmap[keep] = np.arange(len(keep))
        kidx = kmap[inv.ravel()]; sel = kidx >= 0
        P_ = np.repeat(np.arange(len(prow)), n)[sel]; Q_ = np.tile(np.arange(n), len(prow))[sel]
        S = sp.csr_matrix((Npow[closed.ravel()[sel]], (kidx[sel] * len(prow) + P_, Q_)), shape=(len(keep) * len(prow), n))
        SW = np.mod(S @ Wy, p).reshape(len(keep), len(prow), d)
        Yc = Yflat[prow]
        for ki in range(len(keep)):
            C = np.mod(Yc.T @ SW[ki], p); u = int(uc[keep[ki]])
            acc[u] = np.mod(acc[u] + C, p) if u in acc else C
    rows = []
    for u, C in acc.items():
        v = np.zeros(ncub); np.add.at(v, mmap.ravel(), C.ravel()); rows.append(np.mod(v, p))
    return rows

# ======================================================================= level 8
K8 = 8
def confs8(target):
    k = K8
    return [(s, t, j, o1, o2) for s in range(k) for t in range(k) for j in range(1, k + 1) for o1 in (0, 1) for o2 in (0, 1)
            if not (o2 and j == 1) and target(2 * k - 2 * j + o1 + o2)]

class Ring:
    """Polynomial constraints on the coordinates vars_ (rotation eigen-coordinates of K_8), split by character."""
    def __init__(self, ctx, vars_):
        self.c = ctx; self.vars = np.array(vars_); self.e = e = len(vars_)
        self.chars = ctx['chars'][self.vars]; self.Wy = ctx['Wy'][:, self.vars].copy()
        ch = self.chars
        self.period = next(m for m in (1, 2, 4, 8) if all((c * m) % 8 == 0 for c in ch))   # R^period x = x
        self.mon = {dg: list(itertools.combinations_with_replacement(range(e), dg)) for dg in (1, 2, 3, 4)}
        self.mchar = {dg: np.array([int(sum(ch[list(m)]) % 8) for m in self.mon[dg]]) for dg in (2, 3)}
        self.idx = {dg: {m: i for i, m in enumerate(self.mon[dg])} for dg in (2, 3)}
        self.sec3 = sorted(set(self.mchar[3].tolist()))
        self.col3 = {s: np.flatnonzero(self.mchar[3] == s) for s in self.sec3}
        self.loc3 = np.zeros(len(self.mon[3]), dtype=np.int64)
        for s in self.sec3: self.loc3[self.col3[s]] = np.arange(len(self.col3[s]))
        self.mul23 = np.array([[self.idx[3][tuple(sorted((a, b, i)))] for i in range(e)] for a, b in self.mon[2]])
        self.qspan = {}; self.blocks = {}; self.cubic_count = 0
    def quadrics(self):
        c = self.c; p = c['p']; e = self.e
        self.qspan = {chi: BatchRank(len(self.mon[2]), p) for chi in range(8)}
        qconfs = [(0, t, j, o1, o2) for t in range(self.period) for j in range(1, K8 + 1) for o1 in (0, 1) for o2 in (0, 1)
                  if not (o2 and j == 1) and 4 <= 2 * K8 - 2 * j + o1 + o2 <= K8 - 1]
        for conf in qconfs:
            acc = config_quadrics(c['L'], c['nb'], K8, conf, self.Wy, c['N'], p, c['cache'])
            if not acc: continue
            X = np.array(list(acc.values()), dtype=np.float64)
            for chi in range(8):
                Xc = np.where(self.mchar[2][None, :] == chi, X, 0.0)
                Xc = Xc[np.any(Xc != 0, axis=1)]
                if len(Xc): self.qspan[chi].add(Xc)
        self.blocks = {s: BatchRank(len(self.col3[s]), p) for s in self.sec3}
        for s in self.sec3:
            for i in range(e):
                chi = (s - self.chars[i]) % 8; Q = self.qspan[chi].B
                if Q.shape[0] == 0: continue
                pm = np.flatnonzero(self.mchar[2] == chi)
                R = np.zeros((Q.shape[0], len(self.col3[s]))); R[:, self.loc3[self.mul23[pm, i]]] = Q[:, pm]
                self.blocks[s].add(R)
    def add_cubics(self, rows):
        if not len(rows): return
        R = np.array(rows); self.cubic_count += len(rows)
        for s in self.sec3:
            Rc = R[:, self.col3[s]]; Rc = Rc[np.any(Rc != 0, axis=1)]
            if len(Rc): self.blocks[s].add(Rc)
    def gaps(self): return {int(s): self.blocks[s].gap for s in self.sec3}
    def closed(self): return all(b.gap == 0 for b in self.blocks.values())
    def cubes(self):
        out = []
        for a in range(self.e):
            s = (3 * self.chars[a]) % 8; v = np.zeros(len(self.col3[s])); v[self.loc3[self.idx[3][(a, a, a)]]] = 1
            if self.blocks[s].contains(v): out.append(a)
        return out
    def quartic_test(self):
        """Degree-4 Macaulay test: quadrics x quadratic monomials + cubic span x linear forms, by character."""
        p = self.c['p']; e = self.e; ch = self.chars
        m4 = self.mon[4]; c4 = np.array([int(sum(ch[list(m)]) % 8) for m in m4]); i4 = {m: i for i, m in enumerate(m4)}
        res = {}; fourth = set()
        for s in sorted(set(c4.tolist())):
            cols = np.flatnonzero(c4 == s); loc = -np.ones(len(m4), dtype=np.int64); loc[cols] = np.arange(len(cols))
            BR = BatchRank(len(cols), p)
            for m2i, m2 in enumerate(self.mon[2]):            # quadric (char chi) times monomial m2
                chi = (s - int(self.mchar[2][m2i])) % 8; Q = self.qspan[chi].B
                if Q.shape[0] == 0: continue
                pm = np.flatnonzero(self.mchar[2] == chi)
                tgt = loc[[i4[tuple(sorted(self.mon[2][q] + m2))] for q in pm]]
                R = np.zeros((Q.shape[0], len(cols))); R[:, tgt] = Q[:, pm]; BR.add(R)
                if BR.gap == 0: break
            for i in range(e):                                 # cubic span (char s - chi_i) times y_i
                if BR.gap == 0: break
                s3 = (s - ch[i]) % 8
                if s3 not in self.blocks: continue
                Bc = self.blocks[s3].B
                if Bc.shape[0] == 0: continue
                cm = self.col3[s3]
                tgt = loc[[i4[tuple(sorted(self.mon[3][q] + (i,)))] for q in cm]]
                for r0 in range(0, Bc.shape[0], 2000):
                    R = np.zeros((min(2000, Bc.shape[0] - r0), len(cols))); R[:, tgt] = Bc[r0:r0 + 2000]; BR.add(R)
            res[int(s)] = BR.gap
            for a in range(e):
                if (4 * ch[a]) % 8 == s:
                    v = np.zeros(len(cols)); v[loc[i4[(a, a, a, a)]]] = 1
                    if BR.contains(v): fourth.add(a)
            del BR
        return res, sorted(fourth)

def triple_family(ring):
    """Eight-leg first ribbons, then outputs of degrees 4--7.

    Configurations are (s,t,j,o1,o2): identify j consecutive legs of
    the first tensor, starting at s, with j reversed consecutive legs
    of the second, starting at t; retain an endpoint if its o-bit is 1.
    Closed components contribute n. Rotate both inputs simultaneously
    through all eight positions when forming the original integral
    polynomial system. Fourier components of these rotated equations
    are what the character blocks below compute.
    """
    m = ring.period
    firsts = [c for c in confs8(lambda l: l == K8) if c[0] == 0 and c[1] < m]
    fam = []
    for f in firsts:
        seconds = [(s,t,j,o1,o2) for s in range(K8) for t in range(m)
                   for j in range(1,K8+1) for o1 in (0,1) for o2 in (0,1)
                   if not (o2 and j == 1) and 4 <= 2*K8-2*j+o1+o2 <= 7]
        fam.append((f,K8,seconds))
    rng = random.Random(8)
    for f in fam: rng.shuffle(f[2])
    rng.shuffle(fam)
    return fam


def main():
    import math
    N, p, k = 7, 1048433, 8
    t0 = time.time()
    def report(*args): print(*args, flush=True)
    assert all(p % d for d in range(2, math.isqrt(p) + 1))
    report('Degree-eight calculation: n =', N, '; p =', p)
    report('Method: Claude and Teo, Theorem 9.9 and Proposition 9.12; adapted tyson.py')
    report('Half-turn theorem used by reference; its proof is not rerun.')
    report('Python', sys.version.split()[0], 'NumPy', np.__version__, 'SciPy', __import__('scipy').__version__)
    crk, W, chars, dims = eigenbasis(k, N, p)
    report('Crossing partitions:', len(crk), '; all partitions:', len(parts(k)))
    report('Unnormalized linear-kernel sector dimensions:', dims)
    assert check_kernel(crk, W, k, N, p)
    report('Independent all-leg deletion and adjacent-merge checks: PASS')
    idx = {P: a for a, P in enumerate(crk)}
    rot = lambda P: canon([set((x + 1) % k for x in B) for B in P])
    orbit = []
    q = canon([{0, 2}, {1, 3}, {4}, {5}, {6}, {7}])
    while q not in orbit:
        orbit.append(q); q = rot(q)
    assert len(orbit) == 8
    L = np.zeros(len(crk), dtype=np.int64)
    L[[idx[q] for q in orbit]] = 1
    mobius = np.array([(-1)**(k-len(P))*math.prod(math.factorial(len(B)-1) for B in P) for P in crk],dtype=np.int64)
    value = int(L @ mobius)
    report('Normalization orbit length:', len(orbit), '; L(r) =', value)
    assert value == 8
    assert np.array_equal(mobius, mobius[[idx[rot(P)] for P in crk]])
    assert check_kernel(crk, mobius[:,None].astype(np.float64), k, N, p)
    # The unique degree-eight relation removes precisely one rotation-fixed
    # direction. Apply the normalization over F_p only as a coordinate choice
    # for the special fibre of the original homogeneous integral system.
    columns, nchars, ndims = [], [], []
    for j in range(k):
        Wj = W[:, chars == j]
        V = nullspace_mod((L @ Wj)[None,:], p)
        Z = np.mod(Wj @ V, p)
        ndims.append(Z.shape[1])
        columns.append(Z); nchars.extend([j]*Z.shape[1])
    W = np.concatenate(columns,axis=1); chars = np.array(nchars,dtype=int)
    assert np.all(np.mod(L @ W,p) == 0)
    assert check_kernel(crk,W,k,N,p)
    report('Normalized linear-kernel sector dimensions:', ndims)
    even = [i for i in range(W.shape[1]) if chars[i] % 2 == 0]
    even_dims = [int(np.sum(chars[even] == j)) for j in (0,2,4,6)]
    report('After half-turn: sectors (0,2,4,6) =', tuple(even_dims), '; total =', len(even))
    assert even_dims == [13,10,12,10]
    ctx = {'N': N, 'p': p, 'Wy': W, 'chars': chars, 'cache': {}}
    ctx['L'], ctx['nb'] = labels(crk,k)
    allP = parts(k)
    ctx['Lall'], ctx['nball'] = labels(allP,k)
    ctx['allP_index'] = {P:i for i,P in enumerate(allP)}
    vars_ = even
    chain = [len(vars_)]
    step = 0
    while vars_:
        step += 1
        ring = Ring(ctx,vars_)
        report('\nSTEP',step,':',ring.e,'coordinates; rotation period',ring.period)
        ring.quadrics()
        report('Quadratic ranks by character:', {c:b.rank for c,b in ring.qspan.items() if b.rank})
        report('Degree-three gaps after quadratic multiples:',ring.gaps())
        killed = ring.cubes()
        combos = 0
        if not killed:
            fam = triple_family(ring)
            report('Triple configurations available:',sum(len(f[2]) for f in fam))
            iu = np.triu_indices(ring.e)
            weight = np.where(iu[0] == iu[1],1.0,2.0)
            mmap = np.array([[ring.idx[3][tuple(sorted((a,b,c)))] for c in range(ring.e)] for a,b in zip(*iu)])
            # Keep ALL degree-eight partitions in the first contraction.
            # Only the final output (degree <=7) is projected to crossing
            # coordinates, whose partition tensors are independent at n=7.
            first_cache = {}
            pos = [0]*len(fam)
            while not killed and not ring.closed() and any(pos[i] < len(fam[i][2]) for i in range(len(fam))):
                for fi,(f,k1,seconds) in enumerate(fam):
                    if pos[fi] >= len(seconds): continue
                    assert k1 == 8
                    if fi not in first_cache:
                        Y = first_forms_g(ctx['L'],ctx['nb'],k,f,ring.Wy,N,ctx['allP_index'],p)
                        first_cache[fi] = Y[:,iu[0],iu[1]]*weight[None,:]
                    Yflat = first_cache[fi]
                    for c2 in seconds[pos[fi]:pos[fi]+8]:
                        nout = k1+k-2*c2[2]+c2[3]+c2[4]
                        assert 4 <= nout <= 7
                        rows = second_cubics_g(ctx['Lall'],ctx['nball'],k1,ctx['L'],ctx['nb'],k,c2,Yflat,ring.Wy,N,mmap,len(ring.mon[3]),p,ctx['cache'])
                        ring.add_cubics(rows)
                        combos += 1
                    pos[fi] += 8
                    killed = ring.cubes()
                    report('Triple configurations used:',combos,'; cubic gaps:',ring.gaps(),'; cubes in ideal:',len(killed))
                    if killed or ring.closed(): break
            report('Triple stage:',combos,'of',sum(len(f[2]) for f in fam),'configurations; gaps',ring.gaps())
        if not killed:
            qgaps,fourth = ring.quartic_test()
            rank = len(ring.mon[4])-sum(qgaps.values())
            report('Quartic Macaulay rank:',rank,'of',len(ring.mon[4]),'; gaps:',qgaps)
            assert rank == len(ring.mon[4])
            killed = fourth
            how = 'quartic full rank'
        else:
            how = 'quadratic multiples' if combos == 0 else 'triple contractions'
        report('Coordinates eliminated:',len(killed),'; sectors:',sorted(set(int(ring.chars[a]) for a in killed)),'; by',how)
        if step == 1:
            assert len(killed) == 20 and set(ring.chars[killed]) == {2,6}
        if step == 2:
            assert combos == 80 and len(killed) == 12 and set(ring.chars[killed]) == {4}
        if step == 3:
            assert combos == 128 and ring.gaps() == {0:67} and rank == 1820 and len(killed) == 13
        vars_ = [v for i,v in enumerate(vars_) if i not in set(killed)]
        chain.append(len(vars_))
    assert chain == [45,25,13,0]
    report('\nVERIFIED CHAIN:', ' -> '.join(map(str,chain)))
    report('The entire special-fibre homogeneous projective zero locus is empty over the algebraic closure.')
    report('No individual modular ideal membership is asserted to lift to characteristic zero.')
    report('Elapsed seconds:',round(time.time()-t0,2))

if __name__ == '__main__':
    main()
