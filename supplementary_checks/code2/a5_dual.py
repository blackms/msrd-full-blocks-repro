"""Duality of LRS codes, numerically, with the STANDARD bilinear form  <x,y> = sum x_i y_i  on K^n.
C = LRS_k(sigma, c, beta): generator rows  (N_j(c_i) sigma^j(beta_{i,l}))_{i,l},  j = 0..k-1
(N_j(c) = c sigma(c) ... sigma^{j-1}(c)), blocks i = 1..t with pairwise distinct norms N(c_i),
beta_i an F_q-basis of an F_q-subspace V_i of K = F_{q^m}.
Prediction (Thm 5.6 + Thm 5.4 of arXiv:2110.12675 + the bridge): the standard dual C^perp EQUALS
LRS_{n-k}(sigma, 1/c, gamma) for some gamma whose blocks gamma_i are F_q-independent (rank_i = dim V_i).
Own method (no chain test): gamma must satisfy, for all a < k, b < n-k,
   sum_{i,l} N_a(c_i) sigma^a(beta_il) * N_b(1/c_i) sigma^b(gamma_il) = 0;
applying sigma^{-b} this is K-LINEAR in gamma:  sum sigma^{-b}(N_a(c_i) N_b(1/c_i)) sigma^{a-b}(beta_il) gamma_il = 0.
So gamma ranges over the K-nullspace of a k(n-k) x n matrix; we report its dimension, check that a solution has
F_q-independent blocks, that the rows D^b(gamma) span a space of dimension n-k inside C^perp (=> equality),
and controls (wrong evaluation points: 1/c replaced by c, or sigma replaced by sigma^{-1})."""
import sys as _pk  # packaging change (4 lines): usage message; no line of the computation is touched
if __name__ == "__main__" and len(_pk.argv) > 1 and _pk.argv[1] in ("-h", "--help"):
    print("usage: python a5_dual.py      (no arguments; fixed seed)")
    _pk.exit(0)
import sys, itertools, random, math
sys.path.insert(0, '.')
from gfq import field_qm, span_size_Fq, ilog
random.seed(20261128)

def setup(q, m):
    F = field_qm(q, m)
    Q = F.Q
    norm = lambda x: F.pw(x, (Q - 1) // (q - 1))
    return F, norm

def Nj(F, sig, c, j):
    r = 1; x = c
    for _ in range(j):
        r = F.mul(r, x); x = sig(x)
    return r

def lrs_gen(F, sig, cs, beta, k):
    """cs: list of c_i ; beta: list of lists (blocks)."""
    G = []
    for j in range(k):
        row = []
        for c, bl in zip(cs, beta):
            nj = Nj(F, sig, c, j)
            for b in bl:
                y = b
                for _ in range(j): y = sig(y)
                row.append(F.mul(nj, y))
        G.append(row)
    return G

def find_gamma(F, q, m, s0, cs, cs_dual, beta, k, s_dual=None):
    """returns (nullspace basis of the K-linear system for gamma)"""
    Q = F.Q
    if s_dual is None: s_dual = s0
    sigp = lambda x, e: F.pw(x, pow(q, e % m))
    n = sum(len(b) for b in beta)
    rows = []
    for a in range(k):
        for b in range(n - k):
            row = []
            for c, cd, bl in zip(cs, cs_dual, beta):
                na = Nj(F, lambda x: sigp(x, s0), c, a)
                nb = Nj(F, lambda x: sigp(x, s_dual), cd, b)
                for be in bl:
                    # term: na * sigma^a(be) * nb * sigma_d^b(gamma); apply sigma_d^{-b}
                    coef = F.mul(F.mul(na, sigp(be, s0 * a)), nb)
                    row.append(sigp(coef, -s_dual * b))
            rows.append(row)
    return F.nullspace(rows, n)

def blocks_rank(F, q, gam, lens):
    out = []; o = 0
    for L in lens:
        out.append(ilog(span_size_Fq(F, q, gam[o:o + L]), q)); o += L
    return out

def test(q, m, s0, cs, beta, k, verbose=False):
    F, norm = setup(q, m)
    sig = lambda x: F.pw(x, q ** s0)
    lens = [len(b) for b in beta]; n = sum(lens)
    G = lrs_gen(F, sig, cs, beta, k)
    assert F.rank(G) == k
    Dual = F.nullspace(G, n)                  # standard dual, dimension n-k
    assert len(Dual) == n - k
    csd = [F.inv(c) for c in cs]
    ns = find_gamma(F, q, m, s0, cs, csd, beta, k)
    ok = False; info = ""
    if len(ns) >= 1:
        # try the basis vectors and random combinations for full block ranks
        cands = list(ns)
        for _ in range(30):
            v = [0] * n
            for b in ns:
                c = random.randrange(F.Q)
                v = [F.add(x, F.mul(c, y)) for x, y in zip(v, b)]
            cands.append(v)
        for gam in cands:
            if blocks_rank(F, q, gam, lens) == lens:
                o = 0; gb = []
                for L in lens: gb.append(gam[o:o + L]); o += L
                G2 = lrs_gen(F, sig, csd, gb, n - k)
                orth = all(F.dot(r1, r2) == 0 for r1 in G for r2 in G2)
                if orth and F.rank(G2) == n - k:
                    ok = True; break
    # controls
    ns_c1 = find_gamma(F, q, m, s0, cs, cs, beta, k)                    # evaluation points c instead of 1/c
    ns_c2 = find_gamma(F, q, m, s0, cs, csd, beta, k, s_dual=-s0)        # sigma^{-1} with 1/c
    ns_c3 = find_gamma(F, q, m, s0, cs, cs, beta, k, s_dual=-s0)         # sigma^{-1} with c
    return ok, len(ns), len(ns_c1), len(ns_c2), len(ns_c3)

def norm_reps(F, q, norm):
    reps = {}
    for x in range(1, F.Q):
        reps.setdefault(norm(x), []).append(x)
    return reps

def random_basis(F, q, m, d):
    while True:
        v = [random.randrange(1, F.Q) for _ in range(d)]
        if span_size_Fq(F, q, v) == q ** d: return v

print("TEST A: full blocks (V_i = K), t = q-1 blocks, random c_i with distinct norms, random bases; all generators sigma; all 1<=k<=n-1")
for (q, m) in [(2, 3), (3, 2), (3, 3), (4, 2), (4, 3), (5, 2), (2, 5), (3, 4)]:
    F, norm = setup(q, m)
    reps = norm_reps(F, q, norm)
    t = q - 1; n = t * m
    tot = 0; good = 0; dims = set(); ctl = set()
    for s0 in [s for s in range(1, m + 1) if math.gcd(s, m) == 1]:
        for k in range(1, n):
            cs = [random.choice(reps[nu]) for nu in sorted(reps)][:t]
            beta = [random_basis(F, q, m, m) for _ in range(t)]
            ok, d, c1, c2, c3 = test(q, m, s0 % m if s0 % m else s0, cs, beta, k)
            tot += 1; good += ok; dims.add(d); ctl.add((k, n, c1, c2, c3))
    # controls summary: for which (k) do the wrong parameters still give a solution space
    c1bad = sorted({(k) for (k, n_, c1, c2, c3) in ctl if c1 > 0})
    c2bad = sorted({(k) for (k, n_, c1, c2, c3) in ctl if c2 > 0})
    c3bad = sorted({(k) for (k, n_, c1, c2, c3) in ctl if c3 > 0})
    print(f"  (q,m)=({q},{m}) n={n}: dual == LRS_(n-k)(sigma,1/c,gamma) with full-rank gamma in {good}/{tot} cases; "
          f"dim of gamma-space {sorted(dims)}; controls with non-zero solution space: [same sigma, c]: k in {c1bad}; "
          f"[sigma^-1, 1/c]: k in {c2bad}; [sigma^-1, c]: k in {c3bad}")

print("TEST B: mixed ranks (V_i proper F_q-subspaces allowed), fewer blocks")
for (q, m, lens) in [(3, 3, [3, 2]), (3, 3, [2, 1]), (4, 3, [3, 2, 1]), (5, 2, [2, 1, 2, 1]), (3, 4, [4, 2]), (4, 2, [2, 1, 1])]:
    F, norm = setup(q, m)
    reps = norm_reps(F, q, norm)
    n = sum(lens); tot = 0; good = 0; dims = set()
    for s0 in [s for s in range(1, m) if math.gcd(s, m) == 1]:
        for k in range(1, n):
            nus = random.sample(sorted(reps), len(lens))
            cs = [random.choice(reps[nu]) for nu in nus]
            beta = [random_basis(F, q, m, L) for L in lens]
            ok, d, *_ = test(q, m, s0, cs, beta, k)
            tot += 1; good += ok; dims.add(d)
    print(f"  (q,m)=({q},{m}) ranks {lens}: {good}/{tot}; dim of gamma-space {sorted(dims)}")

print("TEST C: Cor. F.1.  U_s = ({(delta_n x^{q^{s(n)}}, x)})_n, N(delta_n) = n; C_s its code (dimension 2, n = (q-1)m);")
print("        D_s = standard dual (dimension n-2).  D_s is an LRS code up to equivalence  <=>  exists sigma' (generator),")
print("        a'' (one representative per norm class suffices: block scalars move a'' inside its class), an assignment of")
print("        norms to blocks, and gamma with full-rank blocks such that D'^b(gamma) in D_s for b < n-2 (K-linear system).")
def cor_f1(q, m, sfun):
    F, norm = setup(q, m)
    reps = norm_reps(F, q, norm)
    nus = sorted(reps)
    # system U_s: block for norm nu: {(delta x^{q^s}, x)} ; generator matrix columns = (delta b^{q^s}, b), b in basis
    basis = [F.exp[i] for i in range(ilog(F.Q, F.p))]
    # F_q-basis of K: take m elements spanning
    bq = []
    for b in basis + list(range(1, F.Q)):
        if span_size_Fq(F, q, bq + [b]) == q ** (len(bq) + 1): bq.append(b)
        if len(bq) == m: break
    G = [[], []]
    for nu in nus:
        d = reps[nu][0]; s = sfun[nu]
        for b in bq:
            G[0].append(F.mul(d, F.pw(b, q ** s))); G[1].append(b)
    n = len(G[0])
    # gamma with sigma'^b-twisted rows in D_s  <=>  G . D'^b(gamma) = 0 for b < n-2
    found = []
    tried = 0
    for sp in [s for s in range(1, m + 1) if math.gcd(s, m) == 1]:
        sp = sp % m
        sigp = lambda x, e: F.pw(x, pow(q, (sp * e) % m))
        for perm in itertools.permutations(nus):
            a2 = [reps[nu][0] for nu in perm]
            tried += 1
            rows = []
            for b in range(n - 2):
                for r in range(2):
                    row = []
                    for i in range(len(nus)):
                        nb = Nj(F, lambda x: sigp(x, 1), a2[i], b)
                        for l in range(m):
                            row.append(sigp(F.mul(G[r][i * m + l], nb), -b))
                    rows.append(row)
            ns = F.nullspace(rows, n)
            if ns:
                # any solution with full-rank blocks?  (solution space is a K-space; test basis + random combos)
                cands = list(ns)
                for _ in range(40):
                    v = [0] * n
                    for bb in ns:
                        c = random.randrange(F.Q)
                        v = [F.add(x, F.mul(c, y)) for x, y in zip(v, bb)]
                    cands.append(v)
                if any(blocks_rank(F, q, g, [m] * len(nus)) == [m] * len(nus) for g in cands):
                    found.append((sp, tuple(perm), len(ns)))
    return tried, found
for (q, m, sfun, name) in [(3, 3, {1: 1, 2: 1}, "s=(1,1)"), (3, 3, {1: 2, 2: 2}, "s=(2,2)"), (3, 3, {1: 1, 2: 2}, "s=(1,2)"),
                           (3, 3, {1: 2, 2: 1}, "s=(2,1)"), (3, 4, {1: 1, 2: 1}, "s=(1,1)"), (3, 4, {1: 1, 2: 3}, "s=(1,3)"),
                           (2, 3, {1: 1}, "s=(1)"), (2, 3, {1: 2}, "s=(2)")]:
    F, norm = setup(q, m)
    reps = norm_reps(F, q, norm)
    # relabel keys by actual norm values
    nus = sorted(reps)
    sf = {nu: list(sfun.values())[i] for i, nu in enumerate(nus)}
    tried, found = cor_f1(q, m, sf)
    print(f"  (q,m)=({q},{m}) {name}: (sigma', norm assignment) pairs tried {tried}; LRS presentations of the dual of dimension n-2: {len(found)} {found[:4]}")
