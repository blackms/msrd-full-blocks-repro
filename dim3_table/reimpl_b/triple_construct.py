"""Existence side of S3 by an explicit system, checked at definition level (all lines of PG(2,Q)):
U_a = {(a x^{q^s}, a^{1+q^s} x^{q^{2s}}, x)}, a running over representatives of the q-1 norm classes, with the three
points <e_1>, <e_2>, <e_3>.  Expected MSRD iff q even and m odd (for s = 1)."""
import sys, time
import numpy as np
from core import Ctx, block_vectors_full, block_vectors_span, hyperplane_weights


def run(q, m, s=1):
    t0 = time.time()
    ctx = Ctx(q, m)
    F, Q = ctx.F, ctx.Q
    reps_norm = {}
    for a in range(1, Q):
        reps_norm.setdefault(int(ctx.norm[a]), a)
    assert len(reps_norm) == q - 1
    blocks = []
    for c, a in sorted(reps_norm.items()):
        f = F.mult[a][ctx.frob[s % m]]
        a2 = F.mul(a, F.pw(a, q ** s))
        g = F.mult[a2][ctx.frob[(2 * s) % m]]
        blocks.append(block_vectors_full(ctx, [f, g]))
    for p in ([1, 0, 0], [0, 1, 0], [0, 0, 1]):
        blocks.append(block_vectors_span(ctx, [p]))
    reps = ctx.proj_reps(3)
    mx = 0
    hist = {}
    for lo in range(0, len(reps), 8192):
        _, W = hyperplane_weights(ctx, blocks, 3, reps=reps[lo:lo + 8192])
        tot = W.sum(axis=1)
        mx = max(mx, int(tot.max()))
        for v, c in zip(*np.unique(tot, return_counts=True)):
            hist[int(v)] = hist.get(int(v), 0) + int(c)
    N = (q - 1) * m + 3
    print(f"(q,m,s)=({q},{m},{s}): profile (m^{q-1},1,1,1) N={N} M=Q+2={Q+2}: max line weight {mx} -> MSRD={mx<=2}; "
          f"line-weight histogram {dict(sorted(hist.items()))}; {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    for q, m in [(2, 3), (2, 5), (2, 7), (2, 9), (4, 3), (8, 3), (4, 5), (2, 4), (2, 6), (3, 3), (4, 2), (4, 4), (5, 3), (3, 5)]:
        run(q, m)
    run(4, 3, 2)
    run(2, 9, 3)
