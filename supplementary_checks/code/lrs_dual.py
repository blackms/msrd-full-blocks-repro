"""Cor. F.1, duality step -- numerical verification with own code (standard bilinear form on F_Q^N).

LRS_k(sigma, a, beta): generator matrix with rows l = 0..k-1 and entries N_l(a_i) sigma^l(beta_{i,j}),
N_l(a) = a sigma(a) ... sigma^{l-1}(a); q-1 full blocks (the norms N(a_i) are all of F_q^*).

TEST 1 (statement of arXiv:2110.12675, Thm 5.6 + Thm 5.4, in coordinates): for every generator sigma and every
        1 <= k <= N-1, the dual of LRS_k(sigma, a, beta) EQUALS LRS_{N-k}(sigma, 1/a, gamma) for some block bases gamma
        (c^vee = 1/c for delta = 0).  Decided by the chain test below with the parameters (sigma, 1/a) -- no search.
TEST 2 (what Cor. F.1 uses, system level): the dual of LRS_{N-2}(sigma, a, beta) is a 2-dimensional code; its system
        is mapped by an explicit A in GL(2,Q) onto the system ({(x, b_i x^{q^s})})_i of a 2-dimensional LRS code
        (same order of blocks, no block scalar needed); s is constant in i.
TEST 3 (the F_27 example, without any duality theorem): the dual E of the code of U_s, s non-constant, is not an
        LRS code up to block-preserving equivalence: exhaustive over sigma' and all a'' with distinct norms
        (block scalars = change of a'' inside its norm class, block bases = change of gamma, block permutation =
        assignment of the norms).  Positive control: for constant s the same search succeeds.

Chain test: E (dimension K < N) is LRS_K(sigma', a'', gamma) for some gamma with full-rank blocks  <=>
   E_0 = E, E_{l+1} = E_l cap D^{-1}(E_l) has dimension K-l-1 for l < K-1, E_{K-1} = <gamma>, gamma has full-rank
   blocks, and span{gamma, D gamma, ..., D^{K-1} gamma} = E;  here D(c)_{i,j} = a''_i sigma'(c_{i,j}).
"""
import sys as _pk  # packaging change (4 lines): usage message; no line of the computation is touched
if __name__ == "__main__" and len(_pk.argv) > 1 and _pk.argv[1] in ("-h", "--help"):
    print("usage: python lrs_dual.py [q,m ...]      (default: 3,3 4,3 3,4 5,2 2,5 5,3)")
    _pk.exit(0)
import itertools
import sys
from math import gcd
from ff import GF, fq_basis, fq_rank


def trunc_norm(F, a, l, qs):
    r, t = 1, a
    for _ in range(l):
        r = F.mul(r, t)
        t = F.pw(t, qs)
    return r


def lrs_gen(F, q, m, k, s0, avec, bases):
    qs = q ** s0
    G = []
    for l in range(k):
        row = []
        for a, beta in zip(avec, bases):
            nl = trunc_norm(F, a, l, qs)
            row += [F.mul(nl, F.pw(b, qs ** l)) for b in beta]
        G.append(row)
    return G


def intersect(F, A, B, n):
    PA = F.nullspace(A, n)
    PB = F.nullspace(B, n)
    return F.nullspace(PA + PB, n)


def D_apply(F, q, m, s, avec, row):
    qs = q ** s
    return [F.mul(avec[j // m], F.pw(x, qs)) for j, x in enumerate(row)]


def D_inverse_space(F, q, m, s, avec, E):
    # {c : D(c) in E}: divide block i by a_i and apply sigma^{-1} entrywise to a generator matrix of E
    inv_exp = q ** ((-s) % m)
    return [[F.pw(F.div(x, avec[j // m]), inv_exp) for j, x in enumerate(row)] for row in E]


def chain_test(F, q, m, E, s, avec):
    n = len(E[0])
    K = F.rank(E)
    cur = F.rref(E)[0]
    for l in range(K - 1):
        nxt = intersect(F, cur, D_inverse_space(F, q, m, s, avec, cur), n)
        if len(nxt) != K - l - 1:
            return None
        cur = nxt
    gamma = cur[0]
    t = n // m
    for i in range(t):
        if fq_rank(F, q, gamma[i * m:(i + 1) * m]) != m:
            return None
    rows = [gamma]
    for _ in range(K - 1):
        rows.append(D_apply(F, q, m, s, avec, rows[-1]))
    if F.rank(rows) != K or not F.same_rowspace(rows, E):
        return None
    return gamma


def norm_reps(F, q):
    """one element of each non-zero norm"""
    reps = {}
    for a in range(1, F.Q):
        reps.setdefault(F.norm(a, q), a)
    return [reps[n] for n in sorted(reps)]


def proj_point(F, u):
    if u[1] != 0:
        return (F.div(u[0], u[1]), 1)
    return (1, 0)


def fq_span(F, q, vecs):
    sub = F.subfield(q)
    span = {tuple([0] * len(vecs[0]))}
    for v in vecs:
        span = {tuple(F.add(x, F.mul(c, y)) for x, y in zip(s, v)) for s in span for c in sub}
    return span


def test2(F, q, m, s0, avec, beta):
    t = q - 1
    N = t * m
    G = lrs_gen(F, q, m, N - 2, s0, avec, [beta] * t)
    H = F.nullspace(G, N)                    # generator matrix of the dual, 2 x N
    assert len(H) == 2
    cols = [[H[0][j], H[1][j]] for j in range(N)]
    blocks = [fq_span(F, q, cols[i * m:(i + 1) * m]) for i in range(t)]
    covered = set()
    for B in blocks:
        assert len(B) == q ** m
        pts = {proj_point(F, u) for u in B if u != (0, 0)}
        assert len(pts) == (F.Q - 1) // (q - 1)          # scattered
        assert not (covered & pts)                       # pairwise disjoint
        covered |= pts
    allpts = {(z, 1) for z in range(F.Q)} | {(1, 0)}
    unc = sorted(allpts - covered)
    assert len(unc) == 2
    P, R = unc                                # send P -> (0,1), R -> (1,0): rows of A^{-1} ...
    # A maps column vectors: A*P = (0,1)^T, A*R = (1,0)^T  <=>  A^{-1} = [R P]
    Ainv = [[R[0], P[0]], [R[1], P[1]]]
    det = F.sub(F.mul(Ainv[0][0], Ainv[1][1]), F.mul(Ainv[0][1], Ainv[1][0]))
    A = [[F.div(Ainv[1][1], det), F.neg(F.div(Ainv[0][1], det))], [F.neg(F.div(Ainv[1][0], det)), F.div(Ainv[0][0], det)]]
    H2 = [[F.add(F.mul(A[r][0], H[0][j]), F.mul(A[r][1], H[1][j])) for j in range(N)] for r in range(2)]
    res = []
    for i in range(t):
        xs = H2[0][i * m:(i + 1) * m]
        ys = H2[1][i * m:(i + 1) * m]
        assert fq_rank(F, q, xs) == m          # first row restricted to the block is an F_q-basis gamma_i
        hit = []
        for s in range(m):
            bs = {F.div(y, F.pw(x, q ** s)) for x, y in zip(xs, ys)}
            if len(bs) == 1:
                hit.append((s, bs.pop()))
        assert len(hit) == 1, hit
        res.append(hit[0])
    ss = {s for s, b in res}
    norms = sorted(F.norm(b, q) for s, b in res)
    ok = len(ss) == 1 and len(set(norms)) == t and gcd(next(iter(ss)), m) == 1
    return ok, res


def main():
    pairs = [(3, 3), (4, 3), (3, 4), (5, 2), (2, 5), (5, 3)]
    if len(sys.argv) > 1:
        pairs = [tuple(int(x) for x in a.split(",")) for a in sys.argv[1:]]
    for q, m in pairs:
        p = [x for x in (2, 3, 5, 7) if q % x == 0][0]
        e = 0
        while p ** e < q:
            e += 1
        F = GF(p, e * m)
        t = q - 1
        N = t * m
        beta = fq_basis(F, q)
        avec = norm_reps(F, q)
        assert len(avec) == t
        units = [s for s in range(1, m) if gcd(s, m) == 1]
        print("=== (q,m) = (%d,%d), Q = %d, t = q-1 = %d full blocks, N = %d" % (q, m, F.Q, t, N))
        # TEST 1
        ks = list(range(1, N))
        if N > 10:
            ks = [1, 2, 3, N - 3, N - 2, N - 1]
        for s0 in units:
            good = []
            for k in ks:
                G = lrs_gen(F, q, m, k, s0, avec, [beta] * t)
                assert F.rank(G) == k
                Ed = F.nullspace(G, N)
                gam = chain_test(F, q, m, Ed, s0, [F.inv(a) for a in avec])
                good.append(gam is not None)
            print("TEST 1  sigma = q^%d: dual of LRS_k(sigma,a) equals LRS_{N-k}(sigma, 1/a, gamma) for k in %s: %s"
                  % (s0, ks, "ALL" if all(good) else good))
        # TEST 2
        for s0 in units:
            ok, res = test2(F, q, m, s0, avec, beta)
            print("TEST 2  sigma = q^%d: dual of LRS_{N-2} -> explicit A in GL(2,Q): blocks {(x, b_i x^(q^s_i))}, s_i = %s, norms N(b_i) = %s : %s"
                  % (s0, [s for s, b in res], [F.norm(b, q) for s, b in res], "2-dim LRS system (s constant)" if ok else "NOT of LRS form"))
        # TEST 3 only at small sizes
        if (q, m) in ((3, 3), (3, 4)):
            nr = norm_reps(F, q)
            sub = [x for x in F.subfield(q) if x]
            allnz = list(range(1, F.Q))
            for sfun in ([units[0]] * t, [units[0], units[-1]]):
                # U_s: blocks {(delta_n x^{q^{s(n)}}, x)}
                cols = []
                for n_i, (dl, s) in enumerate(zip(nr, sfun)):
                    for b in beta:
                        cols.append((F.mul(dl, F.pw(b, q ** s)), b))
                Gs = [[c[0] for c in cols], [c[1] for c in cols]]
                Ed = F.nullspace(Gs, N)
                assert len(Ed) == N - 2
                found = []
                tested = 0
                for sp in units:
                    for a2 in itertools.product(allnz, repeat=t):
                        if len({F.norm(a, q) for a in a2}) != t:
                            continue
                        tested += 1
                        if chain_test(F, q, m, Ed, sp, list(a2)) is not None:
                            found.append((sp, a2))
                print("TEST 3  s = %s: dual of the code of U_s, dimension %d: (sigma', a'') tested: %d, LRS presentations found: %d  => %s"
                      % (sfun, N - 2, tested, len(found), "LRS code" if found else "NOT an LRS code up to block-preserving equivalence"))
        sys.stdout.flush()


main()
