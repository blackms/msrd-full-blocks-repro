"""Positive control for the lifting search of full4_q4.py (definition-level weights only): three blocks
(U_1, U_2, U_j) of rank 2 in dimension 4 obtained as lifts of (point e_p, U'_a, U'_a'), q = 3, 5, 4."""
import numpy as np
from core import Ctx, block_vectors_span, hyperplane_weights

for q in (3, 5, 4):
    ctx = Ctx(q, 2)
    F, Q = ctx.F, ctx.Q
    reps = ctx.proj_reps(4)
    ar, seen = [], set()
    for a in range(1, Q):
        if int(ctx.norm[a]) not in seen:
            seen.add(int(ctx.norm[a]))
            ar.append(a)
    x = np.arange(Q)

    def blk(a, c, d):
        return np.stack([x, F.mult[a][ctx.frob[1]], F.mult[int(ctx.norm[a])][x],
                         F.addt[F.mult[c][x], F.mult[d][ctx.frob[1]]]], axis=1)

    for p in (0, 2):
        ep = [0, 0, 0, 0]
        ep[p] = 1
        U1 = block_vectors_span(ctx, [[0, 0, 0, 1], ep])
        _, W1 = hyperplane_weights(ctx, [U1, blk(ar[0], 0, 0)], 4, reps=reps)
        W12 = W1.sum(axis=1)
        res = {}
        for j in range(1, len(ar)):
            good = 0
            for c in range(Q):
                for d in range(Q):
                    _, W = hyperplane_weights(ctx, [blk(ar[j], c, d)], 4, reps=reps)
                    if (W12 + W[:, 0]).max() <= 3:
                        good += 1
            res[j] = good
        print(f"q={q}, point e_{p+1}: lifts phi with (U_1, U_2, U_j) MSRD in dimension 4, j -> count: {res} (of {Q*Q})", flush=True)
