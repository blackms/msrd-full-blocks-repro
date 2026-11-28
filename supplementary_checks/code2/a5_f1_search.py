"""Cor. F.1; TEST C of a5_dual.py with all elements of each norm class: D_s (standard dual of the code of U_s, dimension n-2) is equivalent to an LRS code
iff D_s = LRS_{n-2}(sigma', a'', gamma) for SOME sigma' (generator), SOME a'' with pairwise distinct norms (all elements,
not one per norm class: a block scalar mu_i replaces a''_i by a''_i mu_i/sigma'(mu_i), i.e. moves it in its norm class,
and the code D_s is fixed), and gamma with full-rank blocks.  Block permutations = assignment of norms to blocks.
For each (sigma', a'') the condition on gamma is a K-linear system (see a5_dual.py)."""
import sys as _pk  # packaging change (4 lines): usage message; no line of the computation is touched
if __name__ == "__main__" and len(_pk.argv) > 1 and _pk.argv[1] in ("-h", "--help"):
    print("usage: python a5_f1_search.py      (no arguments)")
    _pk.exit(0)
import sys, itertools, math, random
sys.path.insert(0, '.')
from gfq import field_qm, span_size_Fq, ilog
from a5_dual_lib import Nj, blocks_rank
random.seed(7)

def run(q, m, svals):
    F = field_qm(q, m); Q = F.Q
    norm = lambda x: F.pw(x, (Q - 1) // (q - 1))
    reps = {}
    for x in range(1, Q): reps.setdefault(norm(x), []).append(x)
    nus = sorted(reps); t = len(nus)
    bq = []
    for b in range(1, Q):
        if span_size_Fq(F, q, bq + [b]) == q ** (len(bq) + 1): bq.append(b)
        if len(bq) == m: break
    G = [[], []]
    for nu, s in zip(nus, svals):
        d = reps[nu][0]
        for b in bq:
            G[0].append(F.mul(d, F.pw(b, q ** s))); G[1].append(b)
    n = t * m
    tried = 0; pres = 0; ex = None; nsdims = {}
    for sp in [s for s in range(1, m) if math.gcd(s, m) == 1]:
        sigp = lambda x, e: F.pw(x, pow(q, (sp * e) % m))
        for perm in itertools.permutations(nus):
            for a2 in itertools.product(*[reps[nu] for nu in perm]):
                tried += 1
                rows = []
                nbs = [[Nj(F, lambda x: sigp(x, 1), a2[i], b) for b in range(n - 2)] for i in range(t)]
                for b in range(n - 2):
                    for r in range(2):
                        rows.append([sigp(F.mul(G[r][i * m + l], nbs[i][b]), -b) for i in range(t) for l in range(m)])
                ns = F.nullspace(rows, n)
                nsdims[len(ns)] = nsdims.get(len(ns), 0) + 1
                if ns:
                    cands = list(ns)
                    if len(ns) > 1:
                        for _ in range(60):
                            v = [0] * n
                            for bb in ns:
                                c = random.randrange(Q)
                                v = [F.add(x, F.mul(c, y)) for x, y in zip(v, bb)]
                            cands.append(v)
                    if any(blocks_rank(F, q, g, [m] * t) == [m] * t for g in cands):
                        pres += 1
                        if ex is None: ex = (sp, a2)
    return tried, pres, nsdims, ex

for (q, m, svals) in [(3, 3, (1, 1)), (3, 3, (2, 2)), (3, 3, (1, 2)), (3, 3, (2, 1)), (2, 3, (1,)), (2, 3, (2,)),
                      (4, 3, (1, 1, 1)), (4, 3, (1, 1, 2)), (4, 3, (1, 2, 2)), (3, 4, (1, 1)), (3, 4, (1, 3))]:
    tried, pres, nsdims, ex = run(q, m, svals)
    print(f"(q,m)=({q},{m}) s={svals}: (sigma',a'') tried {tried}; LRS presentations of the dual (dim n-2): {pres}; "
          f"dims of gamma-space {sorted(nsdims.items())}; example {ex}", flush=True)
