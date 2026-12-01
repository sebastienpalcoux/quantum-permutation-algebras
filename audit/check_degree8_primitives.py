"""Independent checks accompanying the version-18 degree-eight audit.

Checks contraction primitives and reconstructs the normalized linear sectors.
This does not repeat the full degree-eight elimination or its cited half-turn input.
"""
import importlib.util
import itertools
import random
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location(
    'd8', ROOT / 'code/degree8_n7.py')
d8 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(d8)
np = d8.np
p, N = 1048433, 7
rng = random.Random(316072)


def reference_pair(P, Q, kx, ky, conf):
    """Union-find on LEG positions, independent of the code's block labels."""
    s, t, j, o1, o2 = conf
    parent = list(range(kx + ky))
    def find(v):
        while parent[v] != v:
            v = parent[v]
        return v
    def union(a, b):
        a, b = find(a), find(b)
        parent[b] = a
    for off, partition in ((0, P), (kx, Q)):
        for block in partition:
            for v in block[1:]:
                union(block[0] + off, v + off)
    for i in range(j):
        union((s + i) % kx, kx + (t + j - 1 - i) % ky)
    output = [(s + j + i) % kx for i in range(kx - j)]
    if o1:
        output.append(s)
    output += [kx + (t + j + i) % ky for i in range(ky - j)]
    if o2 and j > 1:
        output.append((s + j - 1) % kx)
    groups = {}
    for i, v in enumerate(output):
        groups.setdefault(find(v), []).append(i)
    partition = tuple(sorted(tuple(block) for block in groups.values()))
    loops = len({find(v) for v in range(kx + ky)}) - len(groups)
    return partition, loops


count = 0
for kx, ky in ((4, 4), (5, 5), (7, 8), (8, 8)):
    px, py = d8.parts(kx), d8.parts(ky)
    for _ in range(400):
        P, Q = rng.choice(px), rng.choice(py)
        j = rng.randrange(1, min(kx, ky) + 1)
        o1, o2 = rng.randrange(2), rng.randrange(2) if j > 1 else 0
        conf = (rng.randrange(kx), rng.randrange(ky), j, o1, o2)
        if kx + ky - 2 * j + o1 + o2 == 0:
            continue  # pair_keys_g is used only for nonempty outputs.
        Lp, nbp = d8.labels([P], kx)
        Lq, nbq = d8.labels([Q], ky)
        codes, loops, nout = d8.pair_keys_g(Lp, nbp, kx, Lq, nbq, ky, conf, np.array([0]))
        actual = d8.rgs_partition(d8.decode(codes[0, 0], nout)), int(loops[0, 0])
        assert actual == reference_pair(P, Q, kx, ky, conf)
        count += 1
print('Independent leg-union contraction/closed-loop checks:', count, 'PASS')


k, e = 5, 3
cross = d8.crossing_parts(k)
L, nb = d8.labels(cross, k)
W = np.array([[rng.randrange(p) for _ in range(e)] for _ in cross], dtype=np.float64)
for conf in ((0, 0, 2, 0, 0), (4, 3, 3, 1, 0), (1, 4, 3, 1, 1)):
    actual = d8.config_quadrics(L, nb, k, conf, W, N, p, {})
    coeffs = {}
    mon = list(itertools.combinations_with_replacement(range(e), 2))
    for a, P in enumerate(cross):
        for b, Q in enumerate(cross):
            out, loops = reference_pair(P, Q, k, k, conf)
            if d8.noncrossing(out):
                continue
            vec = coeffs.setdefault(out, [0] * len(mon))
            for v, (i, j) in enumerate(mon):
                term = int(W[a, i]) * int(W[b, j])
                if i != j:
                    term += int(W[a, j]) * int(W[b, i])
                vec[v] = (vec[v] + N**loops * term) % p
    decoded = {d8.rgs_partition(d8.decode(code, 2*k-2*conf[2]+conf[3]+conf[4])):
               [int(v) for v in row] for code, row in actual.items()}
    assert decoded == coeffs
print('Independent full polynomial quadratic checks: 3 PASS')


allP = d8.parts(k)
index = {P: i for i, P in enumerate(allP)}
f = (4, 2, 3, 1, 0)  # five-leg intermediate.
Y = d8.first_forms_g(L, nb, k, f, W, N, index, p)
reference = np.zeros(Y.shape, dtype=np.int64)
for a, P in enumerate(cross):
    for b, Q in enumerate(cross):
        out, loops = reference_pair(P, Q, k, k, f)
        for i in range(e):
            for j in range(e):
                reference[index[out], i, j] = (reference[index[out], i, j]
                    + N**loops * int(W[a, i]) * int(W[b, j])) % p
assert np.array_equal(Y, (reference + reference.transpose(0, 2, 1)) % p)
print('Independent first triple contraction, retaining ALL partitions: PASS')


iu = np.triu_indices(e)
Yflat = Y[:, iu[0], iu[1]] * np.where(iu[0] == iu[1], 1, 2)[None, :]
mon3 = list(itertools.combinations_with_replacement(range(e), 3))
i3 = {m: i for i, m in enumerate(mon3)}
mmap = np.array([[i3[tuple(sorted((a, b, c)))] for c in range(e)] for a, b in zip(*iu)])
Lall, nball = d8.labels(allP, k)
for conf in ((3, 4, 3, 0, 0), (1, 0, 2, 0, 1)):
    actual = d8.second_cubics_g(Lall, nball, k, L, nb, k, conf,
                               Yflat, W, N, mmap, len(mon3), p, {})
    coeffs = {}
    for a, P in enumerate(allP):
        if not np.any(Yflat[a]):
            continue
        for b, Q in enumerate(cross):
            out, loops = reference_pair(P, Q, k, k, conf)
            if d8.noncrossing(out):
                continue
            vec = coeffs.setdefault(out, [0] * len(mon3))
            for v in range(len(iu[0])):
                for c in range(e):
                    target = mmap[v, c]
                    vec[target] = (vec[target] + N**loops * int(Yflat[a, v]) * int(W[b, c])) % p
    assert Counter(tuple(int(v) for v in row) for row in actual) == Counter(tuple(row) for row in coeffs.values())
print('Independent full polynomial second triple contraction checks: 2 PASS')


for length in (60, 2710, 4089, 4096):
    left = np.array([p-1-i%17 for i in range(length)], dtype=np.float64)
    right = np.array([p-1-i%23 for i in range(length)], dtype=np.float64)
    exact = sum(int(a) * int(b) for a, b in zip(left, right))
    assert int(left @ right) == exact and exact < 2**53
print('Exact float64 accumulation at maximum audited lengths: PASS')


def integer_rank(rows, width):
    rows = [[int(v) % p for v in row] for row in rows]
    pos = 0
    for c in range(width):
        pivot = next((i for i in range(pos, len(rows)) if rows[i][c]), None)
        if pivot is None:
            continue
        rows[pos], rows[pivot] = rows[pivot], rows[pos]
        inv = pow(rows[pos][c], -1, p)
        rows[pos] = [(v * inv) % p for v in rows[pos]]
        for i in range(pos+1, len(rows)):
            mul = rows[i][c]
            rows[i] = [(a - mul*b) % p for a, b in zip(rows[i], rows[pos])]
        pos += 1
    return pos


for _ in range(30):
    width, rank = rng.randrange(4, 30), rng.randrange(1, 4)
    base = [[rng.randrange(p) for _ in range(width)] for _ in range(rank)]
    rows = [[sum(rng.randrange(p) * base[j][c] for j in range(rank)) % p
             for c in range(width)] for _ in range(2)]
    # Then add genuinely rank-limited combinations, in independent batches.
    rows = []
    for i in range(20):
        weights = [rng.randrange(p) for _ in range(rank)]
        rows.append([sum(weights[j]*base[j][c] for j in range(rank)) % p for c in range(width)])
    br = d8.BatchRank(width, p)
    for start in range(0, 20, 3):
        br.add(np.array(rows[start:start+3], dtype=np.float64))
        assert br.rank == integer_rank(rows[:start+3], width)
    assert all(br.contains(row) for row in rows)
    assert np.array_equal(br.B[:, br.piv], np.eye(br.rank))
print('Independent integer Gaussian comparisons of batched rank/membership: 30 PASS')


# Reproduce the separate, short linear-sector check run during the audit.
# This does not call main() or repeat the nonlinear elimination.
import math

cr8, W8, chars8, dims8 = d8.eigenbasis(8, N, p)
assert d8.check_kernel(cr8, W8, 8, N, p)
idx8 = {P: i for i, P in enumerate(cr8)}
rotate8 = lambda P: d8.canon([set((x + 1) % 8 for x in B) for B in P])
permutation8 = [idx8[rotate8(P)] for P in cr8]
inverse8 = np.argsort(permutation8)
omega8 = next(pow(g, (p - 1) // 8, p)
              for g in range(2, p) if pow(g, (p - 1) // 2, p) != 1)
assert np.array_equal(
    W8[inverse8],
    np.mod(W8 * np.array([pow(omega8, int(c), p) for c in chars8])[None, :], p))
print('All-leg deletion/merge and rotation-eigenvector checks: PASS')
print('Unnormalized linear-kernel sector dimensions:', dims8)

q8 = d8.canon([{0, 2}, {1, 3}, {4}, {5}, {6}, {7}])
orbit8 = []
while q8 not in orbit8:
    orbit8.append(q8)
    q8 = rotate8(q8)
ell8 = np.zeros(len(cr8), dtype=np.int64)
ell8[[idx8[q] for q in orbit8]] = 1
relation8 = np.array([
    (-1)**(8-len(P)) * math.prod(math.factorial(len(B)-1) for B in P)
    for P in cr8])
assert int(ell8 @ relation8) == 8
normalized_dims8 = []
for j in range(8):
    Wj = W8[:, chars8 == j]
    Vj = d8.nullspace_mod((ell8 @ Wj)[None, :], p)
    normalized_dims8.append(Vj.shape[1])
assert normalized_dims8 == [13, 5, 10, 5, 12, 5, 10, 5]
print('Normalized linear-kernel sector dimensions:', normalized_dims8)
print('Half-turn even sectors:', normalized_dims8[::2], '; total:', sum(normalized_dims8[::2]), 'PASS')
