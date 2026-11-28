"""q = 2. Ghost form  G(h) = ({(x^{2^{h_1}},...,x^{2^{h_{k-1}}},x)}, <e_1>,...,<e_{k-1}>) over F_{2^m}.
(i) MSRD from the definition: wt(H) = dim_{F_2}(U cap H) + #{j<k : e_j in H} <= k-1 for ALL hyperplanes H = ker(lambda),
    computed on the vectors of U (no kernel formula);
(ii) the kernel criterion: for every non-empty S in {1..k} and all c_i != 0 (i in S), h_k := 0:
     dim ker(sum_{i in S} c_i x^{2^{h_i}}) <= |S|-1 if k in S, <= |S| if k not in S;
(iii) codeword-level check (minimum sum-rank distance over all codewords) for the F_4 example and a sample;
(iv) for m >= 3: every MSRD ghost form with unit exponents has pairwise distinct exponents (Theorem C(b)), and
     the k-point criterion of part (1) (hereditary Moore on {h_1..h_{k-1},0}) is NOT equivalent to (ii)."""
import sys as _pk  # packaging change (4 lines): usage message; no line of the computation is touched
if __name__ == "__main__" and len(_pk.argv) > 1 and _pk.argv[1] in ("-h", "--help"):
    print("usage: python a4_ghost.py      (no arguments)")
    _pk.exit(0)
import sys, itertools, math
sys.path.insert(0, '.')
from gfq import GF, ilog

def run(m, k, F):
    Q = F.Q
    units = [h for h in range(1, m + 1) if math.gcd(h, m) == 1]
    units = [h % m for h in units]
    frob = [[F.pw(x, 2 ** h) for x in range(Q)] for h in range(m)]
    res = []
    for hs in itertools.product(units, repeat=k - 1):
        ex = list(hs) + [0]
        U = [tuple(frob[ex[i]][x] for i in range(k)) for x in range(Q)]
        # (i) definition
        maxw = 0
        maxw_by_S = {}
        for lam in itertools.product(range(Q), repeat=k):
            if not any(lam): continue
            # normalise: first non-zero coordinate = 1 (hyperplanes up to scalar)
            fz = next(c for c in lam if c)
            if fz != 1: continue
            cnt = 0
            for u in U:
                s = 0
                for a, b in zip(lam, u):
                    if a and b: s = F.addt[s][F.exp[F.log[a] + F.log[b]]]
                if s == 0: cnt += 1
            w = ilog(cnt, 2) + sum(1 for j in range(k - 1) if lam[j] == 0)
            S = tuple(i for i in range(k) if lam[i])
            maxw = max(maxw, w)
            # for (ii): kernel dimension of the polynomial with exact support S = ilog(cnt)
            kd = ilog(cnt, 2)
            maxw_by_S[S] = max(maxw_by_S.get(S, 0), kd)
        msrd_def = (maxw <= k - 1)
        # (ii) criterion (kernel dims recomputed from the polynomial, independently of U)
        crit = True
        for r in range(1, k + 1):
            for S in itertools.combinations(range(k), r):
                bound = r - 1 if (k - 1) in S else r
                worst = 0
                for cs in itertools.product(range(1, Q), repeat=r):
                    if cs[0] != 1: continue
                    cnt = 0
                    for x in range(Q):
                        s = 0
                        for c, i in zip(cs, S):
                            y = frob[ex[i]][x]
                            if y: s = F.addt[s][F.exp[F.log[c] + F.log[y]]]
                        if s == 0: cnt += 1
                    worst = max(worst, ilog(cnt, 2))
                assert worst == maxw_by_S[S]
                if worst > bound: crit = False
        # part (1)-type criterion applied (wrongly) to the ghost form: all S with |S|>=2: kernel <= |S|-1
        crit1 = all(maxw_by_S[S] <= len(S) - 1 for S in maxw_by_S if len(S) >= 2)
        res.append((hs, msrd_def, crit, crit1, len(set(hs)) == len(hs)))
    return res

def codeword_min(F, m, k, hs):
    """min sum-rank weight over all non-zero codewords of the code of the ghost form."""
    Q = F.Q
    ex = list(hs) + [0]
    # F_2-basis of F: powers of the generator t: 1, t, ..., t^{m-1}
    basis = [F.exp[i] for i in range(m)]
    cols = [tuple(F.pw(b, 2 ** ex[i]) for i in range(k)) for b in basis]   # m columns of the full block
    best = None
    for x in itertools.product(range(Q), repeat=k):
        if not any(x): continue
        ent = [F.dot(x, c) for c in cols]
        # F_2-rank of the entries
        S = {0}
        for a in ent: S |= {F.add(s, a) for s in S}
        w = ilog(len(S), 2) + sum(1 for j in range(k - 1) if x[j])
        best = w if best is None else min(best, w)
    return best

for (m, k) in [(2, 2), (2, 3), (2, 4), (3, 2), (3, 3), (3, 4), (4, 3), (4, 4), (5, 3), (5, 4)]:
    F = GF(2, m)
    res = run(m, k, F)
    n = len(res)
    agree = sum(1 for r in res if r[1] == r[2])
    msrd = [r for r in res if r[1]]
    nd = [r[0] for r in msrd if not r[4]]
    c1diff = [r[0] for r in res if r[1] != r[3]]
    print(f"(q,m,k)=(2,{m},{k}): exponent tuples {n}; definition==criterion(3) on {agree}/{n}; MSRD: {len(msrd)}"
          f" {[r[0] for r in msrd][:8]}; MSRD with repeated exponents: {nd[:4]}; part-(1) criterion differs on {len(c1diff)} {c1diff[:3]}")
F = GF(2, 2)
d = codeword_min(F, 2, 3, (1, 1))
print("F_4 example ({(x^2,x^2,x)},<e1>,<e2>): N = 4, k = 3, min sum-rank weight over 63 codewords =", d, "(N-k+1 = 2)")
F = GF(2, 5)
for hs in [(1, 2, 3), (1, 2, 4), (1, 3, 4), (2, 3, 4), (1, 2, 2)]:
    print("F_32 ghost form k=4 exponents", hs, ": codeword-level d =", codeword_min(F, 5, 4, hs), "(MSRD iff 5)")
