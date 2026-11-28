"""Twisted linearized Reed--Solomon codes versus the "non-LRS" systems of Theorem F / Cor. F.1 / Table 2 (q = 4).

Definition used (arXiv:2105.10451, Def. 6.2, with h = 0 so that the code is F_{q^m}-linear):
   L_k(eta) = { f_0 + f_1 X + ... + f_{k-1} X^{k-1} + eta f_0 X^k },  evaluated blockwise at alpha_1..alpha_t,
   row of X^i in block j:  N_i(alpha_j) theta^i(beta).
The published definition requires (-1)^{km} N(eta) not in <Lambda>, Lambda = {N(alpha_j)}; with t = q-1 blocks
<Lambda> = F_q^* and only eta = 0 is allowed.  Here the condition is dropped ("twisted shape") and every eta != 0
is tested from the definition for the MSRD property, for all generators theta, with Lambda = F_q^*.
(The code depends on alpha_j only through N(alpha_j) up to a block scalar, so one alpha per norm suffices.)

Cases: F_27: k = 2 and k = 4 (N = 6);  F_16 (q = 4, m = 2): k = 3 (N = 6);  also F_64 (q = 4, m = 3), k = 2 and k = 7.
For k = 2 MSRD codes: the invariant s of Theorem F (exponents after sending the two uncovered points to 0, infinity).
"""
import sys as _pk  # packaging change (4 lines): usage message; no line of the computation is touched
if __name__ == "__main__" and len(_pk.argv) > 1 and _pk.argv[1] in ("-h", "--help"):
    print("usage: python twisted.py      (no arguments; reads lrs_dual.py next to it)")
    _pk.exit(0)
import itertools
import sys
from math import gcd
from ff import GF, fq_basis, fq_rank, sumrank_weight

src = open(__file__.replace("twisted.py", "lrs_dual.py")).read().replace("\nmain()\n", "\n")
ns = {}
exec(compile(src, "lrs_dual", "exec"), ns)
lrs_gen, norm_reps, proj_point, fq_span = ns["lrs_gen"], ns["norm_reps"], ns["proj_point"], ns["fq_span"]


def twisted_gen(F, q, m, k, s0, avec, beta, eta):
    t = len(avec)
    G = lrs_gen(F, q, m, k + 1, s0, avec, [beta] * t)
    row0 = [F.add(a, F.mul(eta, b)) for a, b in zip(G[0], G[k])]
    return [row0] + G[1:k]


def min_dist(F, q, m, G, t):
    k, N = len(G), len(G[0])
    best = N + 1
    prof = (m,) * t
    for lead in range(k):
        for rest in itertools.product(range(F.Q), repeat=k - lead - 1):
            msg = (0,) * lead + (1,) + rest
            word = [F.sum(F.mul(msg[r], G[r][j]) for r in range(k) if msg[r]) for j in range(N)]
            w = sumrank_weight(F, q, word, prof)
            if w < best:
                best = w
                if best < N - k + 1:
                    return best
    return best


def s_invariant(F, q, m, H, t):
    """for a 2 x N generator matrix of an MSRD code with t = q-1 full blocks: exponents s_i of the blocks"""
    N = t * m
    cols = [[H[0][j], H[1][j]] for j in range(N)]
    blocks = [fq_span(F, q, cols[i * m:(i + 1) * m]) for i in range(t)]
    covered = set()
    for B in blocks:
        covered |= {proj_point(F, u) for u in B if u != (0, 0)}
    allpts = {(z, 1) for z in range(F.Q)} | {(1, 0)}
    unc = sorted(allpts - covered)
    if len(unc) != 2:
        return None
    P, R = unc
    Ainv = [[R[0], P[0]], [R[1], P[1]]]
    det = F.sub(F.mul(Ainv[0][0], Ainv[1][1]), F.mul(Ainv[0][1], Ainv[1][0]))
    A = [[F.div(Ainv[1][1], det), F.neg(F.div(Ainv[0][1], det))], [F.neg(F.div(Ainv[1][0], det)), F.div(Ainv[0][0], det)]]
    H2 = [[F.add(F.mul(A[r][0], H[0][j]), F.mul(A[r][1], H[1][j])) for j in range(N)] for r in range(2)]
    res = []
    for i in range(t):
        xs, ys = H2[0][i * m:(i + 1) * m], H2[1][i * m:(i + 1) * m]
        hit = [s for s in range(m) if len({F.div(y, F.pw(x, q ** s)) for x, y in zip(xs, ys)}) == 1]
        res.append(hit[0] if len(hit) == 1 else None)
    return res


def run(q, m, k):
    p = [x for x in (2, 3, 5, 7) if q % x == 0][0]
    e = 0
    while p ** e < q:
        e += 1
    F = GF(p, e * m)
    t = q - 1
    N = t * m
    beta = fq_basis(F, q)
    avec = norm_reps(F, q)
    units = [s for s in range(1, m) if gcd(s, m) == 1]
    print("=== F_%d, q = %d, m = %d, t = q-1 = %d blocks, N = %d, k = %d: codes <1 + eta X^k, X, ..., X^(k-1)>, Lambda = F_q^*"
          % (F.Q, q, m, t, N, k))
    for s0 in units:
        n_msrd = 0
        sinv = {}
        for eta in range(0, F.Q):
            G = twisted_gen(F, q, m, k, s0, avec, beta, eta)
            if F.rank(G) != k:
                continue
            # MSRD <=> dual MSRD: test the smaller of the two from the definition (all codewords up to scalars)
            if k <= N - k:
                d = min_dist(F, q, m, G, t)
                ok = d == N - k + 1
            else:
                Hd = F.nullspace(G, N)
                d = min_dist(F, q, m, Hd, t)
                ok = d == k + 1
            if eta == 0:
                assert ok, "LRS control failed"
                continue
            if ok:
                n_msrd += 1
                if k == 2:
                    key = tuple(s_invariant(F, q, m, G, t))
                    sinv[key] = sinv.get(key, 0) + 1
                elif k == N - 2:
                    key = tuple(s_invariant(F, q, m, F.nullspace(G, N), t))
                    sinv[key] = sinv.get(key, 0) + 1
        print("  theta = q^%d: eta = 0 (LRS) is MSRD [control]; eta != 0: %d values, MSRD for %d of them%s"
              % (s0, F.Q - 1, n_msrd, (", s-invariants (of the 2-dimensional code or dual): %s" % sinv) if sinv else ""))
        sys.stdout.flush()


run(3, 3, 2)
run(3, 3, 4)
run(4, 2, 3)
run(4, 3, 2)
run(4, 3, 7)
run(3, 4, 2)
run(5, 2, 3)
