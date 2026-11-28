#!/usr/bin/env python3
"""bfq2.py m -- definition-level brute force, q = 2, one full block + three points in dimension 4,
no normal form.  F = F_{2^m}, m in {3,4}.
Reduction (justified): in an MSRD system of dimension 4 every 4 F_2-independent vectors of a block are
F-independent (else a hyperplane has weight >= 4), so for m = 4 the block is the F_2-span of an F-basis and for
m = 3 it is the F_2-span of 3 F-independent vectors; GL(4,F) is transitive on such tuples:
U = <e_1..e_m>_{F_2}.  Then all point triples are searched: wt(H) = wt_U(H) + #points in H <= 3 for all H.
Counts of admissible single points / pairs / triples are printed (pairs and singles are positive controls)."""
import sys, itertools
import numpy as np
m = int(sys.argv[1]); Q = 2 ** m
poly = {3: 0b1011, 4: 0b10011}[m]
exp = [0] * (2 * Q); log = [0] * Q
a = 1
for i in range(Q - 1):
    exp[i] = a; log[a] = i
    a <<= 1
    if a & Q: a ^= poly
for i in range(Q - 1, 2 * Q): exp[i] = exp[i - (Q - 1)]
mul = np.zeros((Q, Q), dtype=np.int64)
for x in range(1, Q):
    for y in range(1, Q): mul[x, y] = exp[log[x] + log[y]]
# projective points of PG(3,Q): first non-zero coordinate 1
pts = []
for v in itertools.product(range(Q), repeat=4):
    nz = [c for c in v if c]
    if nz and nz[0] == 1: pts.append(v)
P = np.array(pts, dtype=np.int64); n = len(pts)
print(f"F_{Q}, q=2, m={m}: {n} points / hyperplanes")
def f2rank(vals):
    basis = []
    for v in vals:
        for b in basis: v = min(v, v ^ b)
        if v: basis.append(v)
    return len(basis)
# U-weight of hyperplane lambda: dim U - rank_{F_2}(lambda . e_i) = m - rank(lambda_1..lambda_m)
wU = np.array([m - f2rank(list(v[:m])) for v in pts])
print("hyperplane U-weights histogram:", {int(k): int((wU == k).sum()) for k in np.unique(wU)})
assert wU.max() <= 3
# incidence: point p on hyperplane h iff sum p_i h_i = 0
inc = np.zeros((n, n), dtype=bool)
for h in range(n):
    s = np.zeros(n, dtype=np.int64)
    for i in range(4): s ^= mul[P[:, i], P[h, i]]
    inc[:, h] = (s == 0)
# single points: all hyperplanes through p have U-weight <= 2
ok1 = [p for p in range(n) if wU[inc[p]].max() <= 2]
print("admissible single points:", len(ok1))
pairs = 0; triples = 0
ok1set = np.zeros(n, dtype=bool); ok1set[ok1] = True
for p in ok1:
    # p2 must not lie on any hyperplane through p of U-weight >= 2
    bad2 = inc[:, inc[p] & (wU >= 2)].any(axis=1)
    cand2 = [x for x in ok1 if x > p and not bad2[x]]
    for p2 in cand2:
        pairs += 1
        common = inc[p] & inc[p2]
        bad3 = inc[:, common & (wU >= 1)].any(axis=1)          # a hyperplane through p,p2 of U-weight >= 1
        # p3 pairwise admissible with p and p2, and not on such a hyperplane; also p,p2,p3 not collinear
        bad2b = inc[:, inc[p2] & (wU >= 2)].any(axis=1)
        for p3 in ok1:
            if p3 <= p2 or bad2[p3] or bad2b[p3] or bad3[p3]: continue
            c3 = common & inc[p3]
            if c3.sum() != 1: continue                         # collinear points: weight >= 3 + ... on a pencil
            # the unique hyperplane through the three points has weight 3 + wU <= 3 (checked by bad3);
            # hyperplanes through exactly two of them: checked by bad3 for (p,p2); check the other two pairs
            okk = True
            for (x, y) in ((p, p3), (p2, p3)):
                cm = inc[x] & inc[y]
                if wU[cm].max() >= 2: okk = False; break
            if okk: triples += 1
print("admissible pairs of points:", pairs, " admissible triples (MSRD systems (m,1,1,1), k=4):", triples)
