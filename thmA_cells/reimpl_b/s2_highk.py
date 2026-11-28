"""S2 in dimension k >= 3 (own code): q-1 full blocks U_i = {(f_{i,1}(x),...,f_{i,k-1}(x), x)} plus the block
V = <e_1..e_{k-1}>_{F_q} of rank k-1.  Directly from the definition (hyperplanes a = (lambda, gamma), lambda in
F_q^{k-1} \ 0, where V has weight k-2): every F_q-combination (sum_j lambda_j f_{i,j})_i is a two-dimensional
partition (element of P = P0 + translations).  Translations y_j -> y_j + z_j y_k fix V: WLOG every column in P0.
DFS over the columns with this necessary condition as pruning; survivors are checked at definition level.
First column: representatives modulo per-block scalars (as in dim3.py).  No use of the companion theorem."""
import itertools, sys, time
import numpy as np
from core import Ctx, partitions_dim2, monomial_form, block_vectors_full, block_vectors_span, is_msrd
from dim3 import first_column_reps


def run(q, m, k):
    t0 = time.time()
    ctx = Ctx(q, m)
    F, Q = ctx.F, ctx.Q
    nb = q - 1
    P0, covers, bymask = partitions_dim2(ctx, verbose=False)
    polys = sorted({c for tup in P0 for c in tup})
    tab = {c: ctx.table(c) for c in polys}
    invx = F.invt[ctx.nz]
    rows = [perm for tup in P0 for perm in itertools.permutations(tup)]
    reps = first_column_reps(ctx, P0)
    Fq = ctx.Fq

    def in_P(tabs):
        """tabs: list of nb value tables; scattered + pairwise disjoint (any translate)"""
        r = np.concatenate([F.mult[t[ctx.nz], invx] for t in tabs])
        cnt = np.bincount(r, minlength=Q)
        return bool(((cnt == 0) | (cnt == q - 1)).all())

    found = []
    nodes = [0] * (k + 1)

    def dfs(cols):
        # cols: list of columns, each a tuple of nb coefficient tuples
        j = len(cols)
        nodes[j] += 1
        if j == k - 1:
            blocks = [block_vectors_full(ctx, [tab[cols[c][i]] for c in range(k - 1)]) for i in range(nb)]
            basis = [[1 if a == b else 0 for b in range(k)] for a in range(k - 1)]
            blocks.append(block_vectors_span(ctx, basis))
            if is_msrd(ctx, blocks, k):
                found.append(tuple(cols))
            return
        cand = [orbit[0] for key, orbit in sorted(reps.items())] if j == 0 else rows
        for col in cand:
            ok = True
            if j > 0:
                # all combinations with coefficient 1 on the new column and arbitrary (not all zero handled: zero = new col alone, in P0)
                for lam in itertools.product(Fq, repeat=j):
                    if not any(lam):
                        continue
                    tabs = []
                    for i in range(nb):
                        t = tab[col[i]]
                        for l, c in zip(lam, cols):
                            if l:
                                t = F.addt[t, F.mult[l][tab[c[i]]]]
                        tabs.append(t)
                    if not in_P(tabs):
                        ok = False
                        break
            if ok:
                dfs(cols + [col])

    dfs([])
    print(f"(q,m,k)=({q},{m},{k}): |P0|={len(P0)}, DFS nodes per depth {nodes[:k]}, MSRD systems with q-1 full blocks + "
          f"block of rank k-1: {len(found)}   [{time.time()-t0:.1f}s]", flush=True)
    return found


if __name__ == "__main__":
    for q, m, k in [(2, 2, 3), (3, 2, 3), (2, 3, 3), (2, 3, 4), (2, 4, 3), (2, 4, 4), (2, 4, 5), (2, 5, 3), (2, 5, 4), (2, 5, 5),
                    (3, 3, 3), (3, 3, 4), (4, 2, 3)]:
        run(q, m, k)
