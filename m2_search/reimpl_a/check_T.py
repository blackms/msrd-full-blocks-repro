"""Phase-2 numerical checks (own code): Lemma 0 / Lemma T / Theorem-B dimension step / by-product.
usage: check_T.py"""
import sys, os, itertools, time, random
sys.path.insert(0, os.path.dirname(__file__))
from ff import GF
from math import gcd

random.seed(20261127)


class LA:
    def __init__(self, F):
        self.F = F

    def dot(self, h, u):
        F = self.F
        s = 0
        for a, b in zip(h, u):
            if a and b:
                s = F.addt[s][F.mul(a, b)]
        return s

    def rref(self, rows):
        F = self.F
        rows = [list(r) for r in rows if any(r)]
        out = []
        ncol = len(rows[0]) if rows else 0
        col = 0
        piv = []
        while rows and col < ncol:
            p = next((r for r in rows if r[col]), None)
            if p is None:
                col += 1
                continue
            rows.remove(p)
            c = F.inv(p[col])
            p = [F.mul(c, a) for a in p]
            def red(r):
                if r[col]:
                    f = r[col]
                    return [F.sub(a, F.mul(f, b)) for a, b in zip(r, p)]
                return r
            rows = [red(r) for r in rows]
            rows = [r for r in rows if any(r)]
            out = [red(r) for r in out]
            out.append(p)
            piv.append(col)
            col += 1
        return tuple(tuple(r) for r in sorted(out, reverse=True)), piv

    def rank(self, rows):
        return len(self.rref(rows)[0])

    def nullspace(self, rows, n):
        """basis of {x in F^n : r.x = 0 for all rows r}"""
        F = self.F
        R, piv = self.rref(rows) if rows else ((), [])
        R = sorted(R, key=lambda r: next(i for i, a in enumerate(r) if a))
        piv = sorted(piv)
        free = [c for c in range(n) if c not in piv]
        basis = []
        for f in free:
            x = [0] * n
            x[f] = 1
            for r, pc in zip(R, piv):
                x[pc] = F.neg(r[f])
            basis.append(tuple(x))
        return basis

    def span_eq(self, A, B):
        return self.rref(A)[0] == self.rref(B)[0]


def fq_span(F, q, basis):
    Fq = F.subfield(q)
    k = len(basis[0])
    out = []
    for cs in itertools.product(Fq, repeat=len(basis)):
        v = [0] * k
        for c, b in zip(cs, basis):
            if c:
                v = [F.addt[x][F.mul(c, y)] for x, y in zip(v, b)]
        out.append(tuple(v))
    return out


def fq_hyperplanes(F, q, basis):
    """all F_q-hyperplanes of the F_q-space with the given basis, each as an F_q-basis (list of vectors)"""
    Fq = F.subfield(q)
    m = len(basis)
    k = len(basis[0])
    res = []
    # hyperplane = kernel of a nonzero F_q-functional c (normalised) on coordinates
    for c in itertools.product(Fq, repeat=m):
        nzi = next((i for i, a in enumerate(c) if a), None)
        if nzi is None or c[nzi] != 1:
            continue
        # basis of kernel: for l != nzi: e_l - c_l e_nzi
        hb = []
        for l in range(m):
            if l == nzi:
                continue
            v = [F.sub(x, F.mul(c[l], y)) for x, y in zip(basis[l], basis[nzi])]
            hb.append(tuple(v))
        res.append(hb)
    return res


def weight(la, q, h, elems):
    z = sum(1 for u in elems if la.dot(h, u) == 0)
    d = 0
    while z > 1:
        z //= q
        d += 1
    return d


def all_points(F, k):
    Q = F.Q
    for v in itertools.product(range(Q), repeat=k):
        nz = next((i for i, a in enumerate(v) if a), None)
        if nz is not None and v[nz] == 1:
            yield v


def lemmaT_report(F, q, m, blocks_basis, name, full_system):
    """blocks_basis: list of F_q-bases (lists of m vectors in F^{m+1}).
    full_system=True: q blocks (Lemma T applies).  False: q-1 blocks: report structure of tangents."""
    la = LA(F)
    Q = F.Q
    k = m + 1
    t = len(blocks_basis)
    theta = (Q - 1) // (q - 1)
    elems = [fq_span(F, q, b) for b in blocks_basis]
    t0 = time.time()
    # Lemma 0
    hs = []
    for b in blocks_basis:
        assert la.rank(b) == m, "block does not span a hyperplane"
        ns = la.nullspace(b, k)
        assert len(ns) == 1
        hs.append(ns[0])
    for i in range(t):
        for l in range(t):
            if l != i:
                assert weight(la, q, hs[i], elems[l]) == 0, "U_l meets Pi_i"
    units = [s for s in range(1, m) if gcd(s, m) == 1]
    stats = dict(A=0, tangents=0, tang_hist={}, b_ok=0, b_fail=0, c_ok=0, c_fail=0, Es_hits={}, maxA_same_F=0,
                 wA_weight_other=set())
    for i in range(t):
        Ahyps = fq_hyperplanes(F, q, blocks_basis[i])
        assert len(Ahyps) == theta
        countF = {}
        for A in Ahyps:
            stats['A'] += 1
            assert la.rank(A) == m - 1                           # Lemma 0(c)
            pencil = la.nullspace(A, k)                          # functionals vanishing on W_A
            assert len(pencil) == 2
            # points of the pencil
            tang = []
            for (a, b) in [(1, x) for x in range(Q)] + [(0, 1)]:
                h = tuple(F.addt[F.mul(a, x)][F.mul(b, y)] for x, y in zip(pencil[0], pencil[1]))
                ws = [weight(la, q, h, elems[l]) for l in range(t)]
                isPi = la.rank([h, hs[i]]) == 1
                if isPi:
                    assert ws[i] == m and sum(ws) == m
                    continue
                assert ws[i] == m - 1                            # U_i cap H = A
                stats['wA_weight_other'].add(sum(ws) - (m - 1))
                if sum(ws) == m - 1:
                    tang.append(h)
            stats['tang_hist'][len(tang)] = stats['tang_hist'].get(len(tang), 0) + 1
            stats['tangents'] += len(tang)
            WA = la.rref(A)[0]
            for j in range(t):
                if j == i:
                    continue
                bj = blocks_basis[j]
                lam0 = [la.dot(hs[i], b) for b in bj]            # lambda_0 on the F-basis b_l of Pi_j
                assert la.rank([tuple(lam0)]) == 1
                # D_ij = ker lambda_0 in Pi_j ; E^s = ker lambda_0^[s]
                def ker_in_Pij(vals):
                    ns = la.nullspace([tuple(vals)], m)          # coefficient vectors x with sum x_l vals_l = 0
                    vecs = []
                    for x in ns:
                        v = [0] * k
                        for c, b in zip(x, bj):
                            if c:
                                v = [F.addt[p][F.mul(c, r)] for p, r in zip(v, b)]
                        vecs.append(tuple(v))
                    return vecs
                D = ker_in_Pij(lam0)
                E = {s: ker_in_Pij([F.pow(x, q ** s) for x in lam0]) for s in units}
                # (i,j,s) -> F_s = D cap E^s ; count A with W_A containing F_s  (Theorem B step)
                WAcapPij = la.nullspace(list(pencil) + [hs[j]], k)
                assert len(WAcapPij) == m - 2
                for s in units:
                    Fs = [v for v in la.nullspace([hs[i], hs[j]] + [tuple(x) for x in la.nullspace(E[s], k)], k)]
                    assert len(Fs) == m - 2
                    inside = (m == 2) or la.span_eq(Fs, WAcapPij)
                    if inside:
                        countF[(j, s)] = countF.get((j, s), 0) + 1
                for h in tang:
                    TcapPij = la.nullspace([h, hs[j]], k)
                    hit = [s for s in units if la.span_eq(TcapPij, E[s])]
                    # independent graph test on all elements of U_j: h.u == delta * (h_i.u)^(q^s)
                    ghit = []
                    for s in units:
                        ratios = set()
                        for u in elems[j]:
                            if any(u):
                                ratios.add(F.mul(la.dot(h, u), F.inv(F.pow(la.dot(hs[i], u), q ** s))))
                        if len(ratios) == 1 and 0 not in ratios:
                            ghit.append(s)
                    assert hit == ghit, "(b): geometric and graph formulation disagree"
                    key = len(hit)
                    stats['Es_hits'][key] = stats['Es_hits'].get(key, 0) + 1
                    if hit:
                        stats['b_ok'] += 1
                        s = hit[0]
                        Fs = la.nullspace([hs[i], hs[j]] + [tuple(x) for x in la.nullspace(E[s], k)], k)
                        if m == 2 or la.span_eq(Fs, WAcapPij):
                            stats['c_ok'] += 1
                        else:
                            stats['c_fail'] += 1
                    else:
                        stats['b_fail'] += 1
        if countF:
            stats['maxA_same_F'] = max(stats['maxA_same_F'], max(countF.values()))
    print(f"[{name}] (q,m)=({q},{m}) t={t} blocks: Lemma 0 ok; #(i,A)={stats['A']}; "
          f"hyperplanes through W_A other than Pi_i have weight-(m-1) in {sorted(stats['wA_weight_other'])}; "
          f"#tangents per (i,A) histogram {stats['tang_hist']} (Lemma T(a) predicts 1 for q blocks; Thm 6.5 predicts theta+1={theta+1} for q-1 blocks); "
          f"(tangent,j) pairs with T cap Pi_j = E^s for some s: {stats['b_ok']}, none: {stats['b_fail']}; "
          f"(c) holds / fails when (b) holds: {stats['c_ok']}/{stats['c_fail']}; "
          f"max #A (fixed i,j,s) with W_A cap Pi_j = D cap E^s: {stats['maxA_same_F']}"
          f"  [{time.time()-t0:.1f}s]", flush=True)
    return stats


def lrs_blocks(F, q, m, k, avals):
    """linearized RS blocks: U_a = {(y, a y^q, N_2(a) y^{q^2}, ..., N_{k-1}(a) y^{q^{k-1}})}, F_q-basis via y in basis"""
    # F_q-basis of F: greedy
    Fq = F.subfield(q)
    basis = []
    span = {0}
    for x in range(1, F.Q):
        if x not in span:
            basis.append(x)
            span = {F.addt[s][F.mul(c, x)] for s in span for c in Fq}
    assert len(basis) == m
    blocks = []
    for a in avals:
        Nr = [1]
        for r in range(1, k):
            Nr.append(F.mul(Nr[-1], F.pow(a, q ** (r - 1))))
        blocks.append([tuple(F.mul(Nr[r], F.pow(y, q ** r)) for r in range(k)) for y in basis])
    return blocks


def is_msrd(F, q, blocks_basis, k):
    la = LA(F)
    elems = [fq_span(F, q, b) for b in blocks_basis]
    mx = 0
    for h in all_points(F, k):
        w = sum(weight(la, q, h, e) for e in elems)
        mx = max(mx, w)
        if w > k - 1:
            return False, w
    return True, mx


if __name__ == "__main__":
    which = sys.argv[1:] or ["32", "lrs", "tri"]
    if "32" in which:
        # ---- (3,2): Thm 6.18 system and random GL(3,9)-images / other admissible (a_0,a_1,a_2)
        q, m = 3, 2
        F = GF(9)
        la = LA(F)
        a = next(x for x in range(1, 9) if F.pow(x, 4) == F.neg(1))
        Fq = F.subfield(q)
        basis = [1, next(x for x in range(9) if x not in Fq)]
        def sys32(a0, a1, a2):
            U0 = [(0, y, F.mul(a0, F.pow(y, 3))) for y in basis]
            U1 = [(F.mul(a1, F.pow(y, 3)), 0, y) for y in basis]
            U2 = [(y, F.mul(a2, F.pow(y, 3)), 0) for y in basis]
            return [U0, U1, U2]
        S = sys32(a, a, a)
        print("Thm 6.18 system MSRD (definition, all 91 hyperplanes):", is_msrd(F, q, S, 3))
        lemmaT_report(F, q, m, S, "Thm6.18", True)
        # all admissible triples and a random linear image
        cnt = 0
        for a0, a1, a2 in itertools.product(range(1, 9), repeat=3):
            ok, _ = is_msrd(F, q, sys32(a0, a1, a2), 3)
            pred = F.norm(F.mul(a0, F.mul(a1, a2)), q) == F.neg(1)
            assert ok == pred
            cnt += ok
        print("triangle family at q=3: MSRD <=> N(a0 a1 a2) = -1 verified on all 512 triples; MSRD count", cnt)
        for trial in range(3):
            while True:
                M = [[random.randrange(9) for _ in range(3)] for _ in range(3)]
                if la.rank(M) == 3:
                    break
            a0, a1 = random.randrange(1, 9), random.randrange(1, 9)
            a2 = next(x for x in range(1, 9) if F.norm(F.mul(a0, F.mul(a1, x)), q) == F.neg(1))
            S2 = [[tuple(la.dot(row, u) for row in M) for u in blk] for blk in sys32(a0, a1, a2)]
            assert is_msrd(F, q, S2, 3)[0]
            lemmaT_report(F, q, m, S2, f"random image {trial}", True)
    if "lrs" in which:
        for (q, m) in [(3, 2), (4, 2), (5, 2), (3, 3), (4, 3)]:
            Q = q ** m
            F = GF(Q)
            # a_j with pairwise distinct norms: one per element of F_q^*
            Fq = F.subfield(q)
            avals = []
            for c in Fq:
                if c:
                    avals.append(next(x for x in range(1, Q) if F.norm(x, q) == c))
            blocks = lrs_blocks(F, q, m, m + 1, avals)
            if Q ** (m + 1) <= 9 ** 4 * 10:
                print(f"LRS (q,m)=({q},{m}) k={m+1}, {q-1} blocks: MSRD by definition:", is_msrd(F, q, blocks, m + 1), flush=True)
            lemmaT_report(F, q, m, blocks, "LRS q-1 blocks", False)
    if "tri" in which:
        for q in (3, 4, 5):
            Q = q * q
            F = GF(Q)
            Fq = F.subfield(q)
            basis = [1, next(x for x in range(Q) if x not in Fq)]
            rep = {c: next(x for x in range(1, Q) if F.norm(x, q) == c) for c in Fq if c}
            res = True
            n_ok = 0
            for c0, c1, c2 in itertools.product([c for c in Fq if c], repeat=3):
                a0, a1, a2 = rep[c0], rep[c1], rep[c2]
                U0 = [(0, y, F.mul(a0, F.pow(y, q))) for y in basis]     # B_0 = {(0,1,z)}, z = a0 y^{q-1}, N(z)=c0
                U1 = [(F.mul(a1, F.pow(y, q)), 0, y) for y in basis]
                U2 = [(y, F.mul(a2, F.pow(y, q)), 0) for y in basis]
                ok, _ = is_msrd(F, q, [U0, U1, U2], 3)
                pred = F.mul(c0, F.mul(c1, c2)) != 1
                res &= (ok == pred)
                n_ok += ok
            print(f"by-product q={q}: triangle construction MSRD <=> c0c1c2 != 1 : {res} ({n_ok} of {(q-1)**3} triples MSRD)", flush=True)
