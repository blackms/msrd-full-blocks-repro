"""C5: brute-force checks that do NOT use Lemma GF or any normal form (everything from the definition of weights).
 mode 'pts':  m = 2, dimension 3 over F_{q^2}: count all sets of q-1 Baer sublines (rank-2 blocks, up to block scalars) which together
              with the rank-1 blocks e_1, e_2 (and e_3 if npts = 3) form an MSRD system.  Prediction from Theorems 4/5/7:
              npts = 2:  q^4 * N_q  with N_3 = 24, N_q = q^2 - 1 for q >= 4 even (all LRS);  npts = 3: 0 for every q (m = 2 even).
 mode 'rank2': q = 2: one block of rank m in dimension 3 (unique up to GL: {(x, x^2, x^4)}), plus one block of rank 2: count (prediction: 0)."""
import sys, itertools, time
from srk import Ctx

def lines_and_points(C):
    return list(C.proj_points(3))

def mode_pts(p, e, npts):
    C = Ctx(p, e, 2)
    F, Q, q, Fq = C.F, C.Q, C.q, C.Fq
    t0 = time.time()
    lam = lines_and_points(C)                 # hyperplanes = lines, as normalized vectors
    nl = len(lam)
    # all Baer sublines: 2-dim F_q-subspaces <u,v>_{F_q} with u,v F-independent, up to F^*-scalar; key = frozenset of points
    pts = lam
    pidx = {P: i for i, P in enumerate(pts)}
    def normalize(v):
        for c in v:
            if c:
                iv = F.inv(c)
                return tuple(F.mul(iv, x) for x in v)
    subl = {}
    for i, j in itertools.combinations(range(len(pts)), 2):
        u, v = pts[i], pts[j]
        for c in range(1, Q):
            v2 = tuple(F.mul(c, x) for x in v)
            key = frozenset(pidx[normalize(tuple(F.add(F.mul(a, x), F.mul(b, y)) for x, y in zip(u, v2)))]
                            for a in Fq for b in Fq if (a or b))
            if key not in subl:
                subl[key] = (u, v2)
    print("q=%d: lines %d, Baer sublines %d (expected %d), time %.0fs" % (q, nl, len(subl), nl * q * (Q + 1), time.time() - t0), flush=True)
    def masks(basis):
        z1 = z2 = 0
        for li, l in enumerate(lam):
            w = len(basis) - C.rank_q([C.dot(l, u) for u in basis])
            if w == 1:
                z1 |= 1 << li
            elif w >= 2:
                z2 |= 1 << li
        return z1, z2
    W1 = W2 = 0
    for i in range(npts):
        z1, z2 = masks([tuple(1 if j == i else 0 for j in range(3))])
        nW2 = W2 | z2 | (W1 & z1)
        W1 = (W1 | z1) & ~nW2
        W2 = nW2
    cands = []
    for key, basis in subl.items():
        z1, z2 = masks(list(basis))
        if z2 & (W1 | W2) or z1 & W2:
            continue
        cands.append((z1, z2))
    print("sublines compatible with the points:", len(cands), "time %.0fs" % (time.time() - t0), flush=True)
    need = q - 1
    count = 0
    def rec(start, W1, W2, depth, avail):
        nonlocal count
        if depth == need:
            count += 1
            return
        for pos, i in enumerate(avail):
            z1, z2 = cands[i]
            if z2 & (W1 | W2) or z1 & W2:
                continue
            nW2 = W2 | z2 | (W1 & z1)
            nW1 = (W1 | z1) & ~nW2
            rest = [j for j in avail[pos + 1:] if not (cands[j][1] & (nW1 | nW2) or cands[j][0] & nW2)]
            if len(rest) >= need - depth - 1:
                rec(i + 1, nW1, nW2, depth + 1, rest)
    rec(0, W1, W2, 0, list(range(len(cands))))
    print("RESULT pts q=%d npts=%d: number of MSRD systems {q-1 Baer sublines} + e_1..e_%d (definition): %d   time %.0fs"
          % (q, npts, npts, count, time.time() - t0), flush=True)

def mode_rank2(m):
    C = Ctx(2, 1, m)
    F, Q = C.F, C.Q
    t0 = time.time()
    lam = list(C.proj_points(3))
    full = [(b, F.pow(b, 2), F.pow(b, 4)) for b in C.basis]
    wF = [len(full) - C.rank_q([C.dot(l, u) for u in full]) for l in lam]
    assert max(wF) <= 2
    vecs = [v for v in itertools.product(range(Q), repeat=3) if any(v)]
    hyp = {}
    L1 = sum(1 << i for i, w in enumerate(wF) if w >= 1)
    L2 = sum(1 << i for i, w in enumerate(wF) if w >= 2)
    for v in vecs:
        mk = 0
        for li, l in enumerate(lam):
            if C.dot(l, v) == 0:
                mk |= 1 << li
        hyp[v] = mk
    A = [v for v in vecs if hyp[v] & L2 == 0]
    Aset = set(A)
    cnt = 0
    for i, u in enumerate(A):
        hu = hyp[u]
        for v in A[i + 1:]:
            if hu & hyp[v] & L1:
                continue
            w = tuple(x ^ y for x, y in zip(u, v))
            if w not in Aset:
                continue
            cnt += 1
    print("RESULT rank2 q=2 m=%d: rank-2 blocks E with ({(x,x^2,x^4)}, E) MSRD in dimension 3: %d (each E counted 3 times as ordered pair base)  time %.0fs"
          % (m, cnt, time.time() - t0), flush=True)

if __name__ == "__main__":
    if sys.argv[1] == "pts":
        mode_pts(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]))
    else:
        mode_rank2(int(sys.argv[2]))
