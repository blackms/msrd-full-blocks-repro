"""Internals of the proof of Lemma GF (own code).
[1] Lemma D and root set of P(Z)=det(D_g - diag(Z^{q^j})) on random q-polynomials; expansion in principal minors.
[2] no-carry lift: coefficient of Z^E in prod P_i(Z) == coefficient of y^n in prod of multilinear lifts (random g_i).
[3] exhaustive: {g : all proper principal minors of D_g vanish, det != 0} == {delta x^{q^s}, gcd(s,m)=1}.
[4] girth claim, purely combinatorial, m <= 12: Cay(Z/m,S) has girth m  <=>  S = {s}, gcd(s,m)=1;  and the vertex set T
    of a shortest cycle induces exactly that cycle (=> exactly one non-zero Leibniz term)."""
import sys, os, itertools, random, time
sys.path.insert(0, os.path.dirname(__file__))
from ff import GF
from math import gcd

random.seed(11)

def det(F, M):
    M = [list(r) for r in M]
    n = len(M)
    d = 1
    for c in range(n):
        p = next((r for r in range(c, n) if M[r][c]), None)
        if p is None:
            return 0
        if p != c:
            M[c], M[p] = M[p], M[c]
            d = F.neg(d)
        d = F.mul(d, M[c][c])
        inv = F.inv(M[c][c])
        for r in range(c + 1, n):
            if M[r][c]:
                f = F.mul(M[r][c], inv)
                M[r] = [F.sub(a, F.mul(f, b)) for a, b in zip(M[r], M[c])]
    return d

def dickson(F, q, m, c):
    return [[F.pow(c[(k - j) % m], q ** j) for k in range(m)] for j in range(m)]

def ev(F, q, m, c, x):
    v = 0
    for r in range(m):
        if c[r]:
            v = F.addt[v][F.mul(c[r], F.pow(x, q ** r))]
    return v

def minors(F, G, m):
    out = {}
    for r in range(m + 1):
        for T in itertools.combinations(range(m), r):
            out[frozenset(T)] = det(F, [[G[a][b] for b in T] for a in T]) if T else 1
    return out

def part1(q, m, trials):
    Q = q ** m
    F = GF(Q)
    ok = True
    for _ in range(trials):
        c = [random.randrange(Q) for _ in range(m)]
        G = dickson(F, q, m, c)
        bij = len({ev(F, q, m, c, x) for x in range(Q)}) == Q
        ok &= (det(F, G) != 0) == bij
        V = {F.mul(ev(F, q, m, c, x), F.inv(x)) for x in range(1, Q)}
        Mn = minors(F, G, m)
        for z in range(Q):
            Gz = [[F.sub(G[j][k], F.pow(z, q ** j)) if j == k else G[j][k] for k in range(m)] for j in range(m)]
            dz = det(F, Gz)
            ok &= (dz == 0) == (z in V)
            # expansion
            s = 0
            for S in Mn:
                comp = frozenset(range(m)) - S
                term = F.mul(Mn[comp], F.pow(z, sum(q ** j for j in S))) if S else Mn[comp]
                if len(S) % 2:
                    term = F.neg(term)
                s = F.addt[s][term]
            ok &= (s == dz)
    print(f"[1] (q,m)=({q},{m}): Lemma D, roots of P = value set, principal-minor expansion on {trials} random g: {ok}", flush=True)
    return ok

def polymul(F, A, B):
    C = {}
    for ea, ca in A.items():
        for eb, cb in B.items():
            e = ea + eb if isinstance(ea, int) else tuple(x + y for x, y in zip(ea, eb))
            C[e] = F.addt[C.get(e, 0)][F.mul(ca, cb)]
    return {e: c for e, c in C.items() if c}

def part2(q, m, trials):
    Q = q ** m
    F = GF(Q)
    ok = True
    for _ in range(trials):
        PZ = {0: 1}
        PY = {tuple([0] * m): 1}
        for i in range(q - 1):
            c = [random.randrange(Q) for _ in range(m)]
            Mn = minors(F, dickson(F, q, m, c), m)
            pz, py = {}, {}
            for S in Mn:
                comp = frozenset(range(m)) - S
                coef = Mn[comp] if len(S) % 2 == 0 else F.neg(Mn[comp])
                if coef:
                    pz[sum(q ** j for j in S)] = coef
                    py[tuple(1 if j in S else 0 for j in range(m))] = coef
            PZ = polymul(F, PZ, pz)
            PY = polymul(F, PY, py)
        lifted = {}
        for n, cf in PY.items():
            E = sum(nj * q ** j for j, nj in enumerate(n))
            assert E not in lifted
            lifted[E] = cf
        ok &= (lifted == PZ)
    print(f"[2] (q,m)=({q},{m}): no-carry lift (2)=>(3) on {trials} random (q-1)-tuples: {ok}", flush=True)
    return ok

def part3(q, m):
    Q = q ** m
    F = GF(Q)
    good = []
    n = 0
    for c in itertools.product(range(Q), repeat=m):
        n += 1
        # quick filter: 1x1 minors => c_0 = 0
        if c[0]:
            continue
        G = dickson(F, q, m, c)
        Mn = minors(F, G, m)
        if Mn[frozenset(range(m))] != 0 and all(v == 0 for T, v in Mn.items() if 0 < len(T) < m):
            good.append(c)
    mono = all(sum(1 for x in c if x) == 1 and gcd(next(i for i, x in enumerate(c) if x), m) == 1 for c in good)
    expect = (Q - 1) * sum(1 for s in range(1, m) if gcd(s, m) == 1)
    print(f"[3] (q,m)=({q},{m}): {n} q-polynomials; with vanishing proper principal minors and det!=0: {len(good)} "
          f"(monomials with gcd(s,m)=1: {expect}); all monomial: {mono}", flush=True)
    return mono and len(good) == expect

def part4(mmax):
    ok = True
    for m in range(2, mmax + 1):
        for bits in range(1, 1 << m):
            S = [r for r in range(m) if bits >> r & 1]
            # shortest cycle through BFS from vertex 0 (vertex-transitive): shortest closed walk from 0 to 0
            dist = {0: 0}
            par = {}
            frontier = [0]
            best = None
            # BFS over paths 0 -> v ; cycle length = dist[v] + 1 if v + r == 0
            if 0 in S:
                girth, T = 1, [0]
            else:
                found = None
                while frontier and found is None:
                    nf = []
                    for v in frontier:
                        for r in S:
                            w = (v + r) % m
                            if w == 0:
                                found = v
                                break
                            if w not in dist:
                                dist[w] = dist[v] + 1
                                par[w] = v
                                nf.append(w)
                        if found is not None:
                            break
                    frontier = nf
                v = found
                T = [v]
                while v != 0:
                    v = par[v]
                    T.append(v)
                girth = len(T)
            # induced pattern on T: must be a single cycle (each row/col exactly one arc inside T)
            Ts = set(T)
            rows = all(sum(1 for b in Ts if (b - a) % m in S) == 1 for a in Ts)
            cols = all(sum(1 for a in Ts if (b - a) % m in S) == 1 for b in Ts)
            ok &= rows and cols
            is_mono = len(S) == 1 and gcd(S[0], m) == 1
            ok &= (girth == m) == is_mono
    print(f"[4] girth claim and unique Leibniz term for all non-empty S ⊆ Z/m, 2 <= m <= {mmax}: {ok}", flush=True)
    return ok

if __name__ == "__main__":
    ok = True
    for (q, m, n) in [(3, 2, 20), (4, 2, 20), (2, 3, 30), (3, 3, 10), (2, 4, 15), (5, 2, 8), (4, 3, 4), (2, 6, 3)]:
        ok &= part1(q, m, n)
    for (q, m, n) in [(3, 2, 30), (4, 2, 30), (5, 2, 15), (3, 3, 15), (4, 3, 6), (3, 4, 4), (2, 6, 30), (7, 2, 6)]:
        ok &= part2(q, m, n)
    for (q, m) in [(3, 2), (4, 2), (5, 2), (2, 3), (3, 3), (2, 4), (4, 3)]:
        ok &= part3(q, m)
    ok &= part4(12)
    print("ALL OK" if ok else "FAILURE")
