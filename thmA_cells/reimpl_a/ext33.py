"""Structured test of Theorem B at (q,m)=(3,3) [also usable for (2,3),(2,4)]: can the linearized-RS system with q-1 full
blocks in dimension m+1 be completed by one more FULL block?  (Cor. 6.14 of the source allows t=q at kappa=m+1.)
Exhaustive over all third blocks.  Own code.  usage: ext33.py q m
Method: w(h) = weight of hyperplane h w.r.t. the LRS blocks.  A new block U (m-dim F_q-space) is admissible iff
dim_{F_q}(U cap h) <= m - w(h) for all h.  In particular (w = m) no vector of U lies on a weight-m hyperplane:
candidate points C1.  <U>_F = Pi must be a weight-0 hyperplane.  Inside each weight-0 Pi we enumerate all m-dim
F_q-subspaces all of whose points lie in C1 (incremental, canonical bases), then test all hyperplanes."""
import sys, os, itertools, time
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
from ff import GF
from check_T import lrs_blocks, fq_span

q, m = int(sys.argv[1]), int(sys.argv[2])
Q = q ** m
k = m + 1
F = GF(Q)
t0 = time.time()
MUL = np.array([[F.mul(a, b) for b in range(Q)] for a in range(Q)], dtype=np.int16)
ADD = np.array(F.addt, dtype=np.int16)
Fq = F.subfield(q)
Fqs = [c for c in Fq if c]

def dots(H, U):
    """H: (nh,k), U: (nu,k) -> (nh,nu) matrix of h.u"""
    acc = np.zeros((H.shape[0], U.shape[0]), dtype=np.int16)
    for c in range(H.shape[1]):
        acc = ADD[acc, MUL[H[:, c][:, None], U[:, c][None, :]]]
    return acc

pts = np.array([v for v in itertools.product(range(Q), repeat=k)
                if any(v) and v[next(i for i, a in enumerate(v) if a)] == 1], dtype=np.int16)
NP = len(pts)
avals = [next(x for x in range(1, Q) if F.norm(x, q) == c) for c in Fqs]
blocks = lrs_blocks(F, q, m, k, avals)
elems = [np.array(fq_span(F, q, b), dtype=np.int16) for b in blocks]
logq = {q ** d: d for d in range(m + 1)}
w = np.zeros(NP, dtype=np.int16)
for E in elems:
    z = (dots(pts, E) == 0).sum(axis=1)
    w += np.array([logq[int(x)] for x in z], dtype=np.int16)
print(f"(q,m)=({q},{m}) LRS with {q-1} blocks in dim {k}: hyperplane weight histogram {dict(zip(*np.unique(w, return_counts=True)))} "
      f"(MSRD: max <= {k-1})  [{time.time()-t0:.1f}s]", flush=True)
assert w.max() <= k - 1
Hm = pts[w == m]
# candidate points: on no weight-m hyperplane
onHm = np.zeros(NP, dtype=bool)
for s in range(0, NP, 4000):
    onHm[s:s + 4000] = (dots(Hm, pts[s:s + 4000]) == 0).any(axis=0)
C1 = np.nonzero(~onHm)[0]
print(f"weight-{m} hyperplanes: {len(Hm)}; points on none of them (admissible as a rank-1 block): {len(C1)}  [{time.time()-t0:.1f}s]", flush=True)
C1set = set(map(tuple, pts[C1].tolist()))

def normalise(v):
    i = next(i for i, a in enumerate(v) if a)
    c = F.inv(v[i])
    return tuple(F.mul(c, a) for a in v)
def vadd(u, v): return tuple(F.addt[a][b] for a, b in zip(u, v))
def smul(c, u): return tuple(F.mul(c, a) for a in u)

Pi0 = pts[w == 0]
print(f"weight-0 hyperplanes (possible spans of a new full block): {len(Pi0)}", flush=True)
# weight vectors for final test
Hlist = pts
need = (m - w)          # max allowed dim of U cap h
found = 0
tested = 0
partial_hist = {}
reps_scal = []          # representatives of F^*/F_q^*
seen = set()
for x in range(1, Q):
    if x not in seen:
        reps_scal.append(x)
        for c in Fqs:
            seen.add(F.mul(c, x))

def all_in_C1(vecs):
    return all(normalise(v) in C1set for v in vecs)

for ih, h in enumerate(Pi0.tolist()):
    # candidate points in Pi
    hv = np.array([h], dtype=np.int16)
    inPi = (dots(hv, pts[C1]) == 0)[0]
    S = [tuple(x) for x in pts[C1][inPi].tolist()]
    Sset = set(S)
    # incremental: U = <u_1,...,u_m>_{F_q}; u_1 = S[a] (normalised rep, canonical: smallest point of U),
    # u_r = c * S[b], c in F^*/F_q^*; all nonzero vectors of the span must be in C1 (points in Sset); canonical order to avoid repeats
    def extend(basis, span_vecs, start):
        global found, tested
        if len(basis) == m:
            tested += 1
            U = np.array(span_vecs, dtype=np.int16)
            z = (dots(Hlist, U) == 0).sum(axis=1)
            ok = True
            # dim(U cap h) <= need
            dims = np.array([logq[int(x)] for x in z])
            if (dims <= need).all():
                found += 1
                print("FOUND completion:", basis, flush=True)
            return
        for b in range(start, len(S)):
            p = S[b]
            for c in reps_scal:
                u = smul(c, p)
                # new vectors: v + e*u, v in span, e in F_q^*  (v may be 0)
                newv = []
                ok = True
                for v in span_vecs:
                    for e in Fqs:
                        nv = vadd(v, smul(e, u))
                        if not any(nv) or normalise(nv) not in Sset:
                            ok = False
                            break
                        newv.append(nv)
                    if not ok:
                        break
                if not ok:
                    continue
                # canonical form: u's point must be larger than previous basis points' indices (start) -- fine, duplicates only cost time
                extend(basis + [u], span_vecs + newv, b + 1)
                partial_hist[len(basis) + 1] = partial_hist.get(len(basis) + 1, 0) + 1
    for a in range(len(S)):
        # u_1 = S[a] itself (scaling the whole block by F^* does not change weights)
        extend([S[a]], [tuple([0] * k), ] + [smul(e, S[a]) for e in Fqs], a + 1)
    if ih % 200 == 0:
        print(f"  Pi #{ih}/{len(Pi0)}: |C1 cap Pi|={len(S)}, partial counts {partial_hist}, full blocks tested {tested}, found {found}  [{time.time()-t0:.1f}s]", flush=True)
print(f"RESULT (q,m)=({q},{m}): F_q-subspaces of dim {m} with all points admissible, tested against all hyperplanes: {tested}; "
      f"completions of the LRS system by a full block: {found}  [{time.time()-t0:.1f}s]")
