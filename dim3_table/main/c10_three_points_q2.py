"""C10: Theorem 3(i) at q = 2, m = 3 and m = 4, by brute force without Lemma GF.
The full block of rank m in dimension 3 is unique up to GL(3,Q) for m = 3, 4: U = {(x, x^2, x^4)}.
Count the sets of e points (rank-1 blocks) that can be added: all e-subsets of PG(2,Q) tested through line masks
(weight of a line = wt_U + number of chosen points on it <= 2)."""
import sys, itertools
from srk import Ctx
for m in (3, 4):
    C = Ctx(2, 1, m); F = C.F
    pts = list(C.proj_points(3)); lines = pts
    full = [(b, F.pow(b, 2), F.pow(b, 4)) for b in C.basis]
    wF = [len(full) - C.rank_q([C.dot(l, u) for u in full]) for l in lines]
    assert max(wF) <= 2 and C.is_msrd([full], 3)
    L1 = sum(1 << i for i, w in enumerate(wF) if w == 1); L2 = sum(1 << i for i, w in enumerate(wF) if w == 2)
    thru = [sum(1 << li for li, l in enumerate(lines) if C.dot(l, P) == 0) for P in pts]
    adm = [i for i in range(len(pts)) if thru[i] & L2 == 0]
    pairs = [(a, b) for a, b in itertools.combinations(adm, 2) if thru[a] & thru[b] & (L1 | L2) == 0]
    pset = set(pairs)
    triples = 0; example = None
    for (a, b) in pairs:
        for c in adm:
            if c > b and (a, c) in pset and (b, c) in pset and thru[a] & thru[b] & thru[c] == 0:
                triples += 1
                example = example or (pts[a], pts[b], pts[c])
    ok = None
    if example:
        ok = C.is_msrd([full] + [[P] for P in example], 3)
    print("q=2 m=%d: admissible points %d, pairs (profile (m,1,1)) %d, triples (profile (m,1,1,1)) %d; example validated from the definition: %s"
          % (m, len(adm), len(pairs), triples, ok))
