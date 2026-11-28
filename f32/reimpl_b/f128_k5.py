"""Outside the range of the normal form with k-1 points: q = 2, m = 7, profile (7,1^e) in dimension K = 5
(e + 2 <= K <= m - 2: neither the system nor its dual has K-1 or K points, so the normal form does not apply).

The full block is a [7,5,3] MRD code over F_128; its dual is a 2-dimensional MRD code of length 7 = m, i.e. a scattered
7-dimensional F_2-subspace of F^2, which by Lemma L (q = 2) is {(delta x^{2^s}, x)}: a generalised Gabidulin code; so
the full block is U_s = {(x, x^S, x^{S^2}, x^{S^3}, x^{S^4})}, S = 2^s, s in {1,2,3} (s ~ -s by reversing coordinates).
A point P can be added iff P lies on no hyperplane a with dim ker(sum a_i x^{S^i}) = 4, i.e. a = c * (annihilator
polynomial of a 4-dimensional F_2-subspace W of F_128), 11811 subspaces.  The torus diag(l, l^S, .., l^{S^4}) fixes U_s:
points are searched modulo it (first two non-zero coordinates = 1).  Then pairs / triples of admissible points are
tested on all hyperplanes through them (kernel dimensions by root counting)."""
import itertools, sys, time
import numpy as np
from gf import GF

F = GF(128)
Q, m = 128, 7


def subspaces4():
    """bases (as ints) of all 4-dimensional subspaces of F_2^7 (RREF)"""
    out = []
    for piv in itertools.combinations(range(7), 4):
        free = []
        for r, p in enumerate(piv):
            free.append([c for c in range(p + 1, 7) if c not in piv])
        nfree = [len(f) for f in free]
        for fill in itertools.product(*[range(1 << n) for n in nfree]):
            basis = []
            for r, p in enumerate(piv):
                v = 1 << p
                for bi, c in enumerate(free[r]):
                    if (fill[r] >> bi) & 1:
                        v |= 1 << c
                basis.append(v)
            out.append(basis)
    return out


def det_rows(M):
    """determinant over F of square matrices given as array (n, r, r) in char 2 (Laplace, small r)"""
    n, r, _ = M.shape
    if r == 1:
        return M[:, 0, 0]
    acc = np.zeros(n, dtype=np.int64)
    for j in range(r):
        minor = np.delete(np.delete(M, 0, axis=1), j, axis=2)
        acc ^= F.mult[M[:, 0, j], det_rows(minor)]
    return acc


def run(s):
    t0 = time.time()
    S = [F.pw_table(2 ** ((s * i) % m)) for i in range(5)]
    subs = np.array(subspaces4(), dtype=np.int64)          # 11811 x 4
    assert len(subs) == 11811
    Mo = np.stack([S[i][subs] for i in range(5)], axis=2)   # n x 4 x 5 : w_j^{S^i}
    A = np.stack([det_rows(np.delete(Mo, i, axis=2)) for i in range(5)], axis=1)   # n x 5, a_i = minor without column i
    # check: sum_i a_i w^{S^i} = 0 for the basis vectors
    chk = np.zeros((len(subs), 4), dtype=np.int64)
    for i in range(5):
        chk ^= F.mult[A[:, i][:, None], Mo[:, :, i]]
    assert (chk == 0).all() and (A.any(axis=1)).all()
    # candidate points modulo the torus
    cands = []
    for i in range(5):
        cands.append(np.eye(5, dtype=np.int64)[i][None, :])
        for j in range(i + 1, 5):
            nfree = 4 - j
            idx = np.arange(Q ** nfree, dtype=np.int64)
            P = np.zeros((len(idx), 5), dtype=np.int64)
            P[:, i] = 1
            P[:, j] = 1
            for t in range(nfree):
                P[:, j + 1 + t] = (idx >> (7 * t)) & 127
            cands.append(P)
    P = np.concatenate(cands)
    ntot = len(P)
    order = np.arange(len(A))
    for lo, hi in ((0, 150), (150, 600), (600, 3000), (3000, len(A))):
        if len(P) == 0:
            break
        keep = np.ones(len(P), dtype=bool)
        for blk in range(lo, hi, 50):
            a = A[blk:min(hi, blk + 50)]                     # h x 5
            val = np.zeros((len(P), len(a)), dtype=np.int64)
            for i in range(5):
                val ^= F.mult[P[:, i][:, None], a[:, i][None, :]]
            keep &= (val != 0).all(axis=1)
        P = P[keep]
    print(f"s={s}: torus-representatives tested {ntot}; admissible single points (mod torus): {len(P)}  [{time.time()-t0:.1f}s]", flush=True)
    print("   admissible representatives:", P.tolist()[:40])
    return P, S


def kernel_dims(S, avecs):
    """dim ker of sum a_i x^{S^i} for each row a"""
    x = np.arange(Q)
    val = np.zeros((len(avecs), Q), dtype=np.int64)
    for i in range(5):
        val ^= F.mult[avecs[:, i][:, None], S[i][x][None, :]]
    z = (val == 0).sum(axis=1)
    return np.log2(z).astype(np.int64)


def torus_orbit(S, P):
    out = set()
    for lam in range(1, Q):
        v = [F.mul(int(S[i][lam]), int(P[i])) for i in range(5)]
        for xx in v:
            if xx:
                iv = F.inv(xx)
                break
        out.add(tuple(F.mul(iv, y) for y in v))
    return out


def nullspace(vectors):
    """basis of {a in F^5 : a.v = 0 for v in vectors} by Gaussian elimination over F"""
    rows = [list(v) for v in vectors]
    piv = []
    r = 0
    for c in range(5):
        pr = next((i for i in range(r, len(rows)) if rows[i][c]), None)
        if pr is None:
            continue
        rows[r], rows[pr] = rows[pr], rows[r]
        iv = F.inv(rows[r][c])
        rows[r] = [F.mul(iv, y) for y in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c]:
                f = rows[i][c]
                rows[i] = [F.add(y, F.mul(f, z)) for y, z in zip(rows[i], rows[r])]
        piv.append(c)
        r += 1
    rows = rows[:r]
    free = [c for c in range(5) if c not in piv]
    basis = []
    for fcol in free:
        v = [0] * 5
        v[fcol] = 1
        for i, pc in enumerate(piv):
            v[pc] = rows[i][fcol]          # char 2: minus = plus
        basis.append(v)
    return basis


def span_all(basis):
    vecs = np.zeros((1, 5), dtype=np.int64)
    for b in basis:
        b = np.array(b, dtype=np.int64)
        vecs = (F.mult[np.arange(Q)[:, None], b[None, :]][:, None, :] ^ vecs[None, :, :]).reshape(-1, 5)
    return vecs


def max_points(S, pts):
    """largest sets of admissible points compatible with U_s; pts = list of point tuples"""
    pts = sorted(pts)
    n = len(pts)
    # pairs: all hyperplanes through both have kernel dim <= 2
    good = np.zeros((n, n), dtype=bool)
    for i in range(n):
        for j in range(i + 1, n):
            ns = nullspace([pts[i], pts[j]])
            av = span_all(ns)
            av = av[av.any(axis=1)]
            kd = kernel_dims(S, av)
            if kd.max() <= 2:
                good[i, j] = good[j, i] = True
    npairs = int(good.sum() // 2)
    triples = []
    for i in range(n):
        for j in range(i + 1, n):
            if not good[i, j]:
                continue
            for k in range(j + 1, n):
                if good[i, k] and good[j, k]:
                    ns = nullspace([pts[i], pts[j], pts[k]])
                    if len(ns) != 2:
                        continue      # collinear points: line in a hyperplane family of dimension 3; treat as failure below
                    av = span_all(ns)
                    av = av[av.any(axis=1)]
                    if kernel_dims(S, av).max() <= 1:
                        triples.append((pts[i], pts[j], pts[k]))
    return npairs, triples


if __name__ == "__main__":
    for s in (1, 2, 3):
        P, S = run(s)
        allpts = set()
        for p in P.tolist():
            allpts |= torus_orbit(S, p)
        print(f"   admissible points (all): {len(allpts)}")
        if len(allpts) <= 400:
            npairs, triples = max_points(S, list(allpts))
            print(f"   compatible pairs: {npairs}; compatible triples (profile (7,1,1,1), K=5): {len(triples)}; examples {triples[:3]}", flush=True)
