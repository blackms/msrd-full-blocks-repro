"""Checks of the 'generalised flock lemma' (GF), pure Python, exact arithmetic.

(GF)  If PG(1,q^m) minus {0, oo} is partitioned into q-1 scattered F_q-linear sets of rank m, L_i = {<(g_i(x), x)>},
      then every g_i is a monomial delta x^{q^s}, gcd(s,m) = 1, and the sets are the norm classes {z : N(z) = c}.

Part A (m = 2, classical flocks of the Miquelian inversive plane): Baer sublines generated independently as
        F_q-sublines through 3 points; exact cover of F_{q^2}^* by q-1 of them; all solutions listed.
Part B (general m): all scattered g with g(1) = 1 by DFS; all partitions by exact cover; every representation checked.
Part C: Dickson-determinant identity  det(D_g - diag(z^{q^j})) = (-1)^m prod_{w in L_g} (z - w)  on random scattered g.
"""
import sys, itertools, random, time
from math import gcd
from gf import GF, det

def prime_power(q):
    for p in range(2, q + 1):
        if q % p == 0:
            e = 0
            x = q
            while x % p == 0:
                x //= p
                e += 1
            assert x == 1
            return p, e

# ---------------------------------------------------------------- Part A
def part_A(q):
    p, e = prime_power(q)
    F = GF(p, 2 * e)
    Fq = F.subfield(q)
    n = F.size - 1
    N = lambda z: F.pow(z, q + 1)
    # points of PG(1,q^2): ('inf') or z in F.  Sublines through three finite points z1,z2,z3 or with inf.
    # generate via U = <u,v>_{F_q}, u,v in F^2: all pairs up to obvious redundancy -> use 3-point construction on finite points
    finite = list(range(F.size))
    circles = set()
    # A Baer subline not through 0 and oo is determined by any 3 of its points; take triples (1-ish) to limit work:
    # every subline avoiding 0,oo: enumerate triples containing its smallest element only afterwards (dedupe by set).
    nz = [z for z in finite if z]
    t0 = time.time()
    seen_tr = set()
    for z1, z2 in itertools.combinations(nz, 2):
        for z3 in nz:
            if z3 <= z2:
                continue
            key = (z1, z2, z3)
            if key in seen_tr:
                continue
            # u ~ (z1,1), v ~ c (z2,1) with u + v ~ (z3,1):  (z1 + c z2) = z3 (1 + c)  => c = (z3 - z1)/(z2 - z3)
            c = F.div(F.sub(z3, z1), F.sub(z2, z3))
            u = (z1, 1)
            v = (F.mul(c, z2), c)
            S = set()
            ok = True
            for a in Fq:
                for b in Fq:
                    if a == 0 and b == 0:
                        continue
                    x = F.add(F.mul(a, u[0]), F.mul(b, v[0]))
                    y = F.add(F.mul(a, u[1]), F.mul(b, v[1]))
                    if y == 0 or x == 0:
                        ok = False  # passes through oo or 0
                        break
                    S.add(F.div(x, y))
                if not ok:
                    break
            if ok:
                assert len(S) == q + 1
                fs = frozenset(S)
                circles.add(fs)
                ls = sorted(S)
                for tr in itertools.combinations(ls, 3):
                    seen_tr.add(tr)
            else:
                # mark the triples of this subline anyway? (cheap to skip)
                pass
    # compare with the family N(z - a) = r, r in F_q^*, N(a) != r
    fam = {}
    for a in finite:
        for r in Fq[1:]:
            if N(a) != r:
                S = frozenset(z for z in finite if N(F.sub(z, a)) == r)
                assert len(S) == q + 1
                fam[S] = (a, r)
    assert set(fam) == circles, (len(fam), len(circles))
    # exact cover of F^* by q-1 pairwise disjoint circles
    idx = {z: i for i, z in enumerate(nz)}
    masks = []
    for S, ar in fam.items():
        mk = 0
        for z in S:
            mk |= 1 << idx[z]
        masks.append((mk, ar))
    by_low = {}
    for mk, ar in masks:
        low = (mk & -mk).bit_length() - 1
        by_low.setdefault(low, []).append((mk, ar))
    full = (1 << len(nz)) - 1
    sols = []
    def rec(cov, chosen):
        if cov == full:
            sols.append(list(chosen))
            return
        low = ((~cov) & full)
        low = (low & -low).bit_length() - 1
        for mk, ar in by_low.get(low, []):
            if mk & cov == 0:
                chosen.append(ar)
                rec(cov | mk, chosen)
                chosen.pop()
    rec(0, [])
    alllin = all(all(a == 0 for a, r in s) for s in sols)
    print(f"[A] q={q}: {len(circles)} Baer sublines avoiding 0,oo (= family N(z-a)=r: True); flocks with carriers 0,oo: {len(sols)}; "
          f"all centres a=0 (norm circles): {alllin}; time {time.time()-t0:.1f}s", flush=True)
    assert len(sols) == 1 and alllin

# ---------------------------------------------------------------- Part B
def part_B(q, m, verbose=True):
    p, e = prime_power(q)
    F = GF(p, e * m)
    Fq = F.subfield(q)
    Fqs = Fq[1:]
    n = F.size - 1
    basis = [F.exp[i] for i in range(m)]  # 1, w, ..., w^{m-1}
    theta = (q ** m - 1) // (q - 1)
    t0 = time.time()
    found = {}  # mask -> list of g (tuple of images of the basis)
    mul, add, div, log = F.mul, F.add, F.div, F.log
    def rec(k, pairs, Z, imgs):
        # pairs: list of (x, g(x)) for x in span(b_1..b_k) ; Z: set of logs of ratios g(x)/x
        if k == m:
            mk = 0
            for l in Z:
                mk |= 1 << l
            found.setdefault(mk, []).append(tuple(imgs))
            return
        b = basis[k]
        for w in range(F.size):
            newZ = set()
            ok = True
            for (x, gx) in pairs:
                num = add(gx, w)
                if num == 0:
                    ok = False
                    break
                l = (log[num] - log[add(x, b)]) % n
                if l in Z or l in newZ:
                    ok = False
                    break
                newZ.add(l)
            if not ok:
                continue
            npairs = list(pairs)
            for c in Fqs:
                cb, cw = mul(c, b), mul(c, w)
                for (x, gx) in pairs:
                    npairs.append((add(x, cb), add(gx, cw)))
            imgs.append(w)
            rec(k + 1, npairs, Z | newZ, imgs)
            imgs.pop()
    pairs0 = [(mul(c, 1), mul(c, 1)) for c in Fq]  # g(1) = 1, span of b_1 = F_q
    rec(1, pairs0, {0}, [1])
    nsets = len(found)
    ng = sum(len(v) for v in found.values())
    for mk in found:
        assert bin(mk).count("1") == theta
    # monomial test
    def monomial_s(imgs):
        for s in range(m):
            if all(F.pow(bb, q ** s) == im for bb, im in zip(basis, imgs)):
                return s
        return None
    # exact cover of F^* (bits 0..n-1) with q-1 rotations of sets in found
    full = (1 << n) - 1
    S1 = list(found.keys())
    def rot(mk, k):
        return ((mk << k) | (mk >> (n - k))) & full if k else mk
    sols = []
    def cover(cov, chosen):
        if cov == full:
            sols.append(list(chosen))
            return
        if len(chosen) == q - 1:
            return
        free = (~cov) & full
        low = (free & -free).bit_length() - 1
        for mk in S1:
            T = rot(mk, low)
            if T & cov == 0:
                chosen.append((mk, low))
                cover(cov | T, chosen)
                chosen.pop()
    cover(0, [])
    # norm classes: bits e with e mod (q-1) fixed  <=>  N(w^e) = N(w)^e
    normmask = 0
    for e_ in range(0, n, q - 1):
        normmask |= 1 << e_
    allok = True
    for sol in sols:
        for (mk, low) in sol:
            if mk != normmask:
                allok = False
            for imgs in found[mk]:
                s = monomial_s(imgs)
                if s is None or gcd(s, m) != 1:
                    allok = False
    reps = sorted(set(monomial_s(i) for i in found.get(normmask, [])), key=lambda x: (x is None, x))
    if verbose:
        print(f"[B] q={q}, m={m}: scattered g with g(1)=1: {ng} (distinct point sets through 1: {nsets}); "
              f"partitions of F^* into {q-1} scattered rank-{m} sets: {len(sols)}; all = norm classes with every representation "
              f"monomial x^(q^s), gcd(s,m)=1: {allok}; exponents s representing N=1: {reps}; time {time.time()-t0:.1f}s", flush=True)
    assert len(sols) == 1 and allok
    return found, F

# ---------------------------------------------------------------- Part C
def part_C(q, m, trials=40):
    p, e = prime_power(q)
    F = GF(p, e * m)
    n = F.size - 1
    rnd = random.Random(7)
    theta = (q ** m - 1) // (q - 1)
    done = 0
    cnt_sc = 0
    while done < trials:
        coeffs = [rnd.randrange(F.size) for _ in range(m)]  # g = sum c_i x^{q^i}
        g = lambda x: F.sum(F.mul(c, F.pow(x, q ** i)) for i, c in enumerate(coeffs))
        G = [[F.pow(coeffs[(k - j) % m], q ** j) for k in range(m)] for j in range(m)]
        L = set(F.div(g(x), x) for x in range(1, F.size))
        roots = set()
        for z in range(F.size):
            M = [row[:] for row in G]
            for j in range(m):
                M[j][j] = F.sub(M[j][j], F.pow(z, q ** j))
            if det(F, M) == 0:
                roots.add(z)
        assert roots == L, (coeffs,)
        # rank statement: dim ker g = m - rank(G): check det(G)=0 iff g not injective
        inj = all(g(x) != 0 for x in range(1, F.size))
        assert (det(F, G) != 0) == inj
        if len(L) == theta:
            cnt_sc += 1
        done += 1
    print(f"[C] q={q}, m={m}: roots of det(D_g - diag(z^(q^j))) in F = {{g(x)/x}} for {trials} random g "
          f"({cnt_sc} scattered); det(D_g) != 0 <=> g injective: True", flush=True)

if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    if which in ("A", "all"):
        for q in [2, 3, 4, 5, 7, 8, 9]:
            part_A(q)
    if which in ("C", "all"):
        for (q, m) in [(2, 3), (3, 2), (3, 3), (4, 3), (2, 5), (3, 4), (5, 2)]:
            part_C(q, m)
    if which in ("B", "all"):
        for (q, m) in [(2, 2), (3, 2), (4, 2), (5, 2), (2, 3), (3, 3), (4, 3), (5, 3), (2, 4), (3, 4), (2, 5)]:
            part_B(q, m)
    if which == "B2":
        for (q, m) in [(7, 3), (2, 6), (8, 3), (4, 4)]:
            part_B(q, m)
