"""Dimension-3 exhaustive searches (own code, built on the lemma-free dimension-2 partitions of core.py).

Setting: q-1 full blocks U_i = {(f_i(x), g_i(x), x)} (every full block misses the line y3 = 0, which already has
weight 2 from the reference block(s)), plus
  mode 'points': the two points <e_1>, <e_2>             (profile (m^{q-1},1,1));
  mode 'V'     : the rank-2 block V = <e_1,e_2>_{F_q}     (profile (m^{q-1},2)).
Projection from <e_2> (resp. <e_1>) shows (f_i)_i and (g_i)_i are two-dimensional partitions (elements of P =
P0 + translations); the translations y_j -> y_j + z_j y_3 fix the reference blocks, so WLOG both in P0.
MSRD <=> for every beta in F^*, gamma in F: sum_i dim ker(f_i + beta g_i + gamma x) <= 2 - wt_ref(1,beta,gamma),
where wt_ref = 0 in mode 'points' and = [beta in F_q] in mode 'V'   (lines with alpha = 0 or beta = 0 are fine by
construction).  With q-1 blocks: sum_i (q^{d_i}-1) in {0,q-1,2(q-1),q^2-1} <=> sum d_i <= 2, and in {0,q-1} <=> <= 1.

Symmetry reduction on the first column only: per-block scalars a_i (U_i -> a_i U_i) send delta_i x^{q^{s_i}} to
a_i^{1-q^{s_i}} delta_i x^{q^{s_i}}, i.e. to any coefficient of the same norm.  So representatives of the first
column = one tuple per function (norm class c -> exponent s(c)); the second column runs over ALL of P0 and all
block alignments.  (The reduction needs P0 to consist of monomials, which core.partitions_dim2 established
lemma-free for the parameters used.)
"""
import itertools
import math
import sys
import time
import numpy as np
from core import Ctx, partitions_dim2, monomial_form, block_vectors_full, block_vectors_span, is_msrd, hyperplane_weights


def first_column_reps(ctx, P0):
    """one representative per orbit of block scalars: key = sorted tuple of (norm, s)"""
    reps = {}
    for tup in P0:
        key = []
        for c in tup:
            s, d = monomial_form(ctx, c)
            key.append((int(ctx.norm[d]), s))
        key = tuple(sorted(key))
        reps.setdefault(key, []).append(tup)
    return reps  # key -> list of tuples (orbit)


def search(ctx, P0, mode, verbose=True):
    q, m, Q, F = ctx.q, ctx.m, ctx.Q, ctx.F
    nb = q - 1
    nz = ctx.nz
    invx = F.invt[nz]
    reps = first_column_reps(ctx, P0)
    # tables of all polynomials occurring
    polys = sorted({c for tup in P0 for c in tup})
    pidx = {c: i for i, c in enumerate(polys)}
    T = np.stack([ctx.table(c) for c in polys]).astype(np.int64)   # npoly x Q
    Tn = F.mult[T[:, nz], invx[None, :]]                            # f(x)/x on x != 0 : npoly x (Q-1)
    # all (G, alignment) rows: index array rows x nb
    rows = []
    for tup in P0:
        ids = [pidx[c] for c in tup]
        for perm in itertools.permutations(ids):
            rows.append(perm)
    rows = np.array(rows, dtype=np.int64)
    if verbose:
        print(f"  first-column reps: {len(reps)} (orbit sizes {sorted(set(len(v) for v in reps.values()))}); "
              f"second-column rows: {len(rows)}", flush=True)
    Fq = set(ctx.Fq)
    allowed2 = np.zeros((nb * (Q - 1)) + 2, dtype=bool)
    for v in (0, q - 1, 2 * (q - 1), q * q - 1):
        if v < len(allowed2):
            allowed2[v] = True
    allowed1 = np.zeros_like(allowed2)
    allowed1[0] = True
    allowed1[q - 1] = True
    betas = [b for b in range(1, Q) if b in Fq] + [b for b in range(1, Q) if b not in Fq]
    results = []  # (key, F tuple, G tuple aligned, orbit size)
    for key, orbit in sorted(reps.items()):
        Ftup = orbit[0]
        fid = [pidx[c] for c in Ftup]
        alive = np.arange(len(rows))
        for b in betas:
            if len(alive) == 0:
                break
            al = allowed1 if (mode == 'V' and b in Fq) else allowed2
            # r[row, i, x] = f_i(x)/x + b * g_i(x)/x
            bg = F.mult[b][Tn[rows[alive]]]                      # alive x nb x (Q-1)
            r = F.addt[Tn[fid][None, :, :], bg]
            r = r.reshape(len(alive), -1)
            idx = (np.arange(len(alive))[:, None] * Q + r).ravel()
            cnt = np.bincount(idx, minlength=len(alive) * Q).reshape(len(alive), Q)
            ok = al[cnt].all(axis=1)
            alive = alive[ok]
        for rix in alive.tolist():
            Gtup = tuple(polys[i] for i in rows[rix])
            results.append((key, Ftup, Gtup, len(orbit)))
        if verbose:
            print(f"   rep {key}: survivors {len(alive)}", flush=True)
    return results


def system_blocks(ctx, Ftup, Gtup, mode, extra_points=()):
    blocks = []
    for cf, cg in zip(Ftup, Gtup):
        blocks.append(block_vectors_full(ctx, [ctx.table(cf), ctx.table(cg)]))
    if mode == 'points':
        blocks.append(block_vectors_span(ctx, [[1, 0, 0]]))
        blocks.append(block_vectors_span(ctx, [[0, 1, 0]]))
    else:
        blocks.append(block_vectors_span(ctx, [[1, 0, 0], [0, 1, 0]]))
    for p in extra_points:
        blocks.append(block_vectors_span(ctx, [list(p)]))
    return blocks


def third_points(ctx, Ftup, Gtup):
    """all points P such that (full blocks, e1, e2, P) is MSRD: P = <(p1,p2,1)> with every line through P of weight <= 1"""
    F, Q = ctx.F, ctx.Q
    blocks = system_blocks(ctx, Ftup, Gtup, 'points')
    reps, W = hyperplane_weights(ctx, blocks, 3)
    tot = W.sum(axis=1)
    assert tot.max() <= 2
    heavy = reps[tot == 2]           # lines of weight 2: P must avoid them
    # P = (p1,p2,1) lies on a = (a1,a2,a3) iff a1 p1 + a2 p2 + a3 = 0
    good = np.ones((Q, Q), dtype=bool)
    p1 = np.arange(Q)[:, None]
    p2 = np.arange(Q)[None, :]
    for a in heavy.tolist():
        val = F.addt[F.addt[F.mult[a[0]][p1], F.mult[a[1]][p2]], a[2]]
        good &= (val != 0)
    return [(int(i), int(j), 1) for i, j in zip(*np.nonzero(good))]


if __name__ == "__main__":
    q, m, mode = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    t0 = time.time()
    ctx = Ctx(q, m)
    print(f"== (q,m)=({q},{m}) mode={mode}", flush=True)
    P0, covers, bymask = partitions_dim2(ctx)
    res = search(ctx, P0, mode)
    total = sum(r[3] for r in res)
    print(f"  normalised MSRD systems (first column = representative): {len(res)}; "
          f"total over all first columns (ordered blocks): {total}; time {time.time()-t0:.1f}s", flush=True)
    # definition-level re-check of (a sample of) survivors
    rng = np.random.default_rng(1)
    sample = res if len(res) <= 40 else [res[i] for i in rng.choice(len(res), 40, replace=False)]
    bad = 0
    for key, Ft, Gt, _ in sample:
        if not is_msrd(ctx, system_blocks(ctx, Ft, Gt, mode), 3):
            bad += 1
    print(f"  definition-level re-check of {len(sample)} survivors: failures = {bad}")
    if mode == 'points' and res:
        cnt3 = {}
        ex = None
        for key, Ft, Gt, _ in res:
            pts = third_points(ctx, Ft, Gt)
            cnt3[tuple(pts)] = cnt3.get(tuple(pts), 0) + 1
            if pts and ex is None:
                ex = (Ft, Gt, pts)
        print(f"  third-point sets (set -> #systems): { {k: v for k, v in cnt3.items()} }")
        if ex:
            Ft, Gt, pts = ex
            ok = is_msrd(ctx, system_blocks(ctx, Ft, Gt, 'points', extra_points=[pts[0]]), 3)
            print(f"  example with third point: F={Ft} G={Gt} P={pts[0]}  definition-level MSRD: {ok}")
    print(f"  done in {time.time()-t0:.1f}s", flush=True)
