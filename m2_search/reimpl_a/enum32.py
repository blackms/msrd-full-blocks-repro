"""Exhaustive enumeration of [(2,2,2),3]_{9/3} MSRD systems with U_0 fixed (own code).
Prediction from phase 1: 15552 ordered pairs (U_1,U_2); 486 ordered triangles; all monomial w.r.t. triangle."""
import sys, os, itertools, time
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
from ff import GF

q, m, k = 3, 2, 3
Q = q ** m
F = GF(Q)
mul = np.array([[F.mul(a, b) for b in range(Q)] for a in range(Q)], dtype=np.int16)
add = np.array(F.addt, dtype=np.int16)
Fq = F.subfield(q)

vecs = list(itertools.product(range(Q), repeat=k))
def vadd(u, v): return tuple(F.addt[a][b] for a, b in zip(u, v))
def smul(c, u): return tuple(F.mul(c, a) for a in u)
def dot(h, u):
    s = 0
    for a, b in zip(h, u):
        s = F.addt[s][F.mul(a, b)]
    return s

# hyperplanes = points of dual, normalised (first nonzero coordinate 1)
hyps = [h for h in vecs if any(h) and h[next(i for i, a in enumerate(h) if a)] == 1]
assert len(hyps) == (Q ** k - 1) // (Q - 1)

def span_q(u, v):
    return frozenset(vadd(smul(a, u), smul(b, v)) for a in Fq for b in Fq)

t0 = time.time()
subs = set()
nz = [v for v in vecs if any(v)]
for u in nz:
    for v in nz:
        S = span_q(u, v)
        if len(S) == q * q:
            subs.add(S)
print("2-dim F_3-subspaces of F_9^3:", len(subs), flush=True)
subs = sorted(subs, key=lambda S: sorted(S))
def weights(S):
    w = []
    for h in hyps:
        c = sum(1 for u in S if dot(h, u) == 0)
        w.append({1: 0, 3: 1, 9: 2}[c])
    return w
W = np.array([weights(S) for S in subs], dtype=np.int8)
# discard F-points (subspaces U = F u): they have weight 2 on (Q^2-1)/(Q-1)=10 lines
is_line_span = (W == 2).sum(axis=1) == 1
print("spanning an F-line:", int(is_line_span.sum()), " time %.1fs" % (time.time() - t0), flush=True)
idx = np.nonzero(is_line_span)[0]
W = W[idx]
subs = [subs[i] for i in idx]
# fix U_0 = F_3 e_1 + F_3 e_2
U0 = span_q((0, 1, 0), (0, 0, 1))
i0 = subs.index(U0)
w0 = W[i0]
C = np.nonzero(((W + w0) <= 2).all(axis=1))[0]
print("blocks compatible with U_0:", len(C), flush=True)
WC = W[C] + w0
sols = []
for a, i1 in enumerate(C):
    ok = ((WC + W[i1]) <= 2).all(axis=1)
    for b in np.nonzero(ok)[0]:
        sols.append((i1, C[b]))
print("ordered MSRD pairs (U_1,U_2) with U_0 fixed:", len(sols), "(predicted 15552)", flush=True)

# structure check
def fspan_line(S):
    # the hyperplane (line of PG(2,9)) containing S: unique h with weight 2
    for h in hyps:
        if all(dot(h, u) == 0 for u in S):
            return h
tri = set()
allmono = True
hline = {i: fspan_line(subs[i]) for i in set([i0] + [s for p in sols for s in p])}
def det3(a, b, c):
    def m2(x, y, z, w): return F.sub(F.mul(x, w), F.mul(y, z))
    t = F.mul(a[0], m2(b[1], b[2], c[1], c[2]))
    t = F.sub(t, F.mul(a[1], m2(b[0], b[2], c[0], c[2])))
    t = F.add(t, F.mul(a[2], m2(b[0], b[1], c[0], c[1])))
    return t
nontri = 0
normprod = {}
for (i1, i2) in sols:
    l0, l1, l2 = hline[i0], hline[i1], hline[i2]
    if det3(l0, l1, l2) == 0:
        nontri += 1
        continue
    tri.add((l1, l2))
    # coordinates x_j = l_j(u). In these coordinates U_0={(0,y,g0(y))}: check g0(y)=a y^3 etc.
    lam = [l0, l1, l2]
    def coords(u): return tuple(dot(l, u) for l in lam)
    prod = 1
    for (S, (ia, ib)) in ((subs[i0], (1, 2)), (subs[i1], (2, 0)), (subs[i2], (0, 1))):
        cs = [coords(u) for u in S if any(u)]
        # block j: coordinates (y at position ia, g(y) at position ib), g(y) = a y^3 ?
        ratios = set(F.mul(c[ib], F.inv(F.pow(c[ia], 3))) for c in cs)
        if len(ratios) != 1:
            allmono = False
        else:
            prod = F.mul(prod, next(iter(ratios)))
    normprod[F.norm(prod, q)] = normprod.get(F.norm(prod, q), 0) + 1
print("solutions with non-triangle lines:", nontri)
print("distinct ordered (Pi_1,Pi_2):", len(tri), "(predicted 486); all blocks monomial y->a y^3 in triangle coords:", allmono)
print("N(a_0 a_1 a_2) histogram (element -> count); -1 is", F.neg(1), ":", normprod)
# pairs modulo scalar multiples of blocks (linear sets with their F_q-structure up to F^*)
def scal_class(S):
    return min(tuple(sorted(tuple(sorted(smul(c, u) for u in S)))) for c in range(1, Q))
cls = set()
for (i1, i2) in sols:
    cls.add((scal_class(subs[i1]), scal_class(subs[i2])))
print("ordered pairs modulo F^*-scaling of each block:", len(cls), "; unordered:", len(set(frozenset(c) for c in cls)))
print("total time %.1fs" % (time.time() - t0))
