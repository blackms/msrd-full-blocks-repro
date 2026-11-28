"""Check of the lemma on partitions of the projective line with a lemma-free enumeration:
all (q-1)-sets of scattered rank-m linear sets U_f avoiding <e_1>, pairwise disjoint, uncovered affine point 0."""
import sys, time
from core import Ctx, partitions_dim2, monomial_form
import math

for q, m in [(2, 2), (2, 3), (2, 4), (2, 5), (3, 2), (3, 3), (4, 2), (5, 2), (4, 3)]:
    t0 = time.time()
    ctx = Ctx(q, m)
    print(f"== (q,m)=({q},{m})", flush=True)
    P0, covers, bymask = partitions_dim2(ctx)
    phi = sum(1 for s in range(1, m + 1) if math.gcd(s, m) == 1)
    pred = (ctx.theta * phi) ** (q - 1)
    allmono = True
    normsok = True
    for tup in P0:
        ns = set()
        for c in tup:
            mf = monomial_form(ctx, c)
            if mf is None or math.gcd(mf[0], m) != 1:
                allmono = False
            else:
                ns.add(int(ctx.norm[mf[1]]))
        if len(ns) != q - 1:
            normsok = False
    print(f"  |P0| = {len(P0)} (lemma predicts {pred}); all monomial with gcd(s,m)=1: {allmono}; norms distinct: {normsok}; "
          f"{time.time()-t0:.1f}s", flush=True)
