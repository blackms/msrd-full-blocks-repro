"""Check of the duality step for q-1 full blocks in codimension 2 (own code): for q-1 full blocks and every generator sigma of the
Galois group, the dual of the linearized Reed-Solomon code of dimension N-2 is a 2-dimensional MSRD code; compute its
system, its two uncovered points, the normal form {(delta x^{q^s}, x)} of each block and the exponent function s.
Claim to be checked: s is constant (so the dual of an LRS code of codimension 2 is an LRS code, and conversely the dual
of a system with non-constant s is not an LRS code).  Also the F_27 example."""
import itertools, math, sys
import numpy as np
from core import Ctx


def nullspace(F, G):
    """basis of {v : G v^T = 0} over the field"""
    rows = [list(r) for r in G]
    ncol = len(rows[0])
    piv = []
    r = 0
    for c in range(ncol):
        pr = next((i for i in range(r, len(rows)) if rows[i][c]), None)
        if pr is None:
            continue
        rows[r], rows[pr] = rows[pr], rows[r]
        iv = F.inv(rows[r][c])
        rows[r] = [F.mul(iv, y) for y in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c]:
                f = rows[i][c]
                rows[i] = [F.sub(y, F.mul(f, z)) for y, z in zip(rows[i], rows[r])]
        piv.append(c)
        r += 1
    free = [c for c in range(ncol) if c not in piv]
    basis = []
    for fc in free:
        v = [0] * ncol
        v[fc] = 1
        for i, pc in enumerate(piv):
            v[pc] = int(F.negt[rows[i][fc]])
        basis.append(v)
    return basis


def fq_basis(ctx):
    """an F_q-basis of F: 1, g, g^2, .. (g primitive)"""
    F = ctx.F
    g = int(F.exp[1])
    return [F.pw(g, i) for i in range(ctx.m)]


def lrs_generator(ctx, s0, k, a_list):
    F, q, m = ctx.F, ctx.q, ctx.m
    beta = fq_basis(ctx)
    G = []
    for i in range(k):
        row = []
        for a in a_list:
            # N_i(a) = prod_{j<i} sigma^j(a)
            Ni = 1
            for j in range(i):
                Ni = F.mul(Ni, F.pw(a, q ** ((s0 * j) % m)))
            for b in beta:
                row.append(F.mul(F.pw(b, q ** ((s0 * i) % m)), Ni))
        G.append(row)
    return G


def system_dim2(ctx, H):
    """blocks of the 2 x N matrix H: all vectors of the F_q-span of the m columns of each block"""
    F, q, m, Q = ctx.F, ctx.q, ctx.m, ctx.Q
    blocks = []
    for j in range(len(H[0]) // m):
        cols = [(H[0][j * m + l], H[1][j * m + l]) for l in range(m)]
        vecs = {(0, 0)}
        for c in cols:
            vecs = {(F.add(v[0], F.mul(lam, c[0])), F.add(v[1], F.mul(lam, c[1]))) for v in vecs for lam in ctx.Fq}
        assert len(vecs) == Q
        blocks.append(vecs)
    return blocks


def exponent_function(ctx, blocks):
    F, q, m, Q = ctx.F, ctx.q, ctx.m, ctx.Q
    # weights of the points of PG(1,Q)
    pts = [(1, z) for z in range(Q)] + [(0, 1)]
    wt = {}
    for p in pts:
        w = 0
        for B in blocks:
            cnt = sum(1 for lam in range(Q) if (F.mul(lam, p[0]), F.mul(lam, p[1])) in B)
            w += int(round(math.log(cnt, q)))
        wt[p] = w
    assert max(wt.values()) <= 1, "not MSRD"
    unc = [p for p in pts if wt[p] == 0]
    assert len(unc) == 2, unc
    pinf, p0 = unc
    # linear map M with M pinf = (1,0), M p0 = (0,1): M = [pinf p0]^{-1}
    a, c = pinf
    b, d = p0
    det = F.sub(F.mul(a, d), F.mul(b, c))
    idet = F.inv(det)
    Minv = [[F.mul(d, idet), F.mul(int(F.negt[b]), idet)], [F.mul(int(F.negt[c]), idet), F.mul(a, idet)]]
    out = []
    for B in blocks:
        f = {}
        for v in B:
            x1 = F.add(F.mul(Minv[0][0], v[0]), F.mul(Minv[0][1], v[1]))
            x2 = F.add(F.mul(Minv[1][0], v[0]), F.mul(Minv[1][1], v[1]))
            f[x2] = x1
        assert len(f) == Q
        delta = f[1]
        ss = [s for s in range(m) if all(f[x] == F.mul(delta, F.pw(x, q ** s)) for x in range(Q))]
        assert len(ss) == 1, "block not monomial"
        out.append((int(ctx.norm[delta]), ss[0]))
    return sorted(out)


def run(q, m):
    ctx = Ctx(q, m)
    F, Q = ctx.F, ctx.Q
    a_list = []
    seen = set()
    for a in range(1, Q):
        n = int(ctx.norm[a])
        if n not in seen:
            seen.add(n)
            a_list.append(a)
    N = (q - 1) * m
    for s0 in [s for s in range(1, m) if math.gcd(s, m) == 1]:
        res = {}
        for k in (2, N - 2):
            G = lrs_generator(ctx, s0, k, a_list)
            if k == 2:
                H = G
            else:
                H = nullspace(F, G)
                assert len(H) == 2
            res[k] = exponent_function(ctx, system_dim2(ctx, H))
        print(f"(q,m)=({q},{m}) sigma=q^{s0}: LRS_2 itself -> (norm, s) per block {res[2]};  dual of LRS_{N-2} -> {res[N-2]}; "
              f"s constant on the dual: {len({s for _, s in res[N-2]}) == 1}", flush=True)


if __name__ == "__main__":
    for q, m in [(3, 3), (4, 3), (3, 4), (5, 3), (3, 5), (5, 2), (4, 2), (2, 5)]:
        run(q, m)
