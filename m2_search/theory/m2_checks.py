"""m = 2 checks (pure Python, exact arithmetic).
 (1) equivalence 'MSRD by definition'  <=>  geometric reformulation (R1)-(R2), tested on random systems, q = 2,3,4, t = 2..4
 (2) the q = 3 example of arXiv:2610.23633 Thm 6.18: MSRD, tangents, nuclei, Baer-involution relation
 (3) q = 3: exhaustive list of all solutions containing a fixed Baer subline; all have the 'triangle + norm circles' form
 (4) triangle construction with three blocks, q = 3,4,5: MSRD <=> c0 c1 c2 != 1
"""
import sys, random, itertools, math
from gf import GF

def setup(p, e):
    """field F = GF(q^2), q = p^e"""
    q = p ** e
    F = GF(p, 2 * e)
    Fq = F.subfield(q)
    return q, F, Fq

def normalize(F, v):
    for i, c in enumerate(v):
        if c:
            iv = F.inv(c)
            return tuple(F.mul(iv, x) for x in v)
    raise ValueError

def all_points(F):
    pts = []
    for v in itertools.product(range(F.size), repeat=3):
        if any(v) and normalize(F, v) == v:
            pts.append(v)
    return pts

def dot(F, x, u):
    return F.sum(F.mul(a, b) for a, b in zip(x, u))

def span_q(F, Fq, u, v):
    """F_q-span of u, v as list of vectors"""
    return [tuple(F.add(F.mul(a, x), F.mul(b, y)) for x, y in zip(u, v)) for a in Fq for b in Fq]

def is_msrd_def(F, q, Us, lines):
    """definition: U_i are 2-dim F_q-spaces (lists of q^2 vectors); for every hyperplane x^perp: sum_i dim_Fq(U_i cap x^perp) <= 2;
    and the U_i span F^3 over F."""
    for x in lines:
        w = 0
        for U in Us:
            cnt = sum(1 for u in U if dot(F, x, u) == 0)
            w += round(math.log(cnt, q))
        if w > 2:
            return False
    # spanning: no hyperplane contains all
    for x in lines:
        if all(dot(F, x, u) == 0 for U in Us for u in U):
            return False
    return True

def cross(F, u, v):
    return (F.sub(F.mul(u[1], v[2]), F.mul(u[2], v[1])),
            F.sub(F.mul(u[2], v[0]), F.mul(u[0], v[2])),
            F.sub(F.mul(u[0], v[1]), F.mul(u[1], v[0])))

def geom_conditions(F, q, gens, lines):
    """gens: list of (u,v) F_q-bases. Reformulation:
    (R0) each <U_i>_F is 2-dimensional (so L_{U_i} is a Baer subline B_i of a line l_i)
    (R1) l_i cap B_j = empty for i != j   (in particular l_i != l_j, B_i cap B_j = empty)
    (R2) every line other than l_1..l_t meets B_1 u ... u B_t in at most 2 points."""
    Fq = F.subfield(q)
    B, L = [], []
    for (u, v) in gens:
        l = cross(F, u, v)
        if not any(l):
            return False  # R0 fails
        L.append(normalize(F, l))
        pts = set(normalize(F, w) for w in span_q(F, Fq, u, v) if any(w))
        if len(pts) != q + 1:
            return False
        B.append(pts)
    t = len(gens)
    for i in range(t):
        for j in range(t):
            if i != j and any(dot(F, L[i], P) == 0 for P in B[j]):
                return False
    allp = set().union(*B)
    if len(allp) != t * (q + 1):
        return False
    Lset = set(L)
    for x in lines:
        if x in Lset:
            continue
        if sum(1 for P in allp if dot(F, x, P) == 0) > 2:
            return False
    return True

def random_gens(F, t, rnd):
    gens = []
    for _ in range(t):
        while True:
            u = tuple(rnd.randrange(F.size) for _ in range(3))
            v = tuple(rnd.randrange(F.size) for _ in range(3))
            if any(u) and any(v):
                gens.append((u, v))
                break
    return gens

def test_equivalence():
    rnd = random.Random(12345)
    for (p, e, trials) in [(2, 1, 4000), (3, 1, 1500), (2, 2, 300)]:
        q, F, Fq = setup(p, e)
        lines = all_points(F)
        agree = pos = 0
        for it in range(trials):
            t = rnd.choice([2, 3] if q == 2 else [2, 3, 4][: (2 if q == 3 else 3)])
            gens = random_gens(F, t, rnd)
            # degenerate generators: make sure U_i has F_q-dim 2
            Us = []
            ok = True
            for (u, v) in gens:
                U = span_q(F, Fq, u, v)
                if len(set(U)) != q * q:
                    ok = False
                Us.append(U)
            if not ok:
                continue
            a = is_msrd_def(F, q, Us, lines)
            b = geom_conditions(F, q, gens, lines)
            assert a == b, (q, gens)
            agree += 1
            pos += a
        print(f"[1] q={q}: definition == reformulation on {agree} random systems ({pos} MSRD among them)")

def tangent_data(F, q, B, L, lines):
    """for every point P of the union: list of tangent lines (lines meeting the union only in P)"""
    allp = set().union(*B)
    tang = {}
    for P in allp:
        tl = []
        for x in lines:
            if dot(F, x, P) == 0 and sum(1 for R in allp if dot(F, x, R) == 0) == 1:
                tl.append(x)
        tang[P] = tl
    return tang

def baer_involution(F, q, u, v, w):
    """w = alpha u + beta v (up to scalar) -> alpha^q u + beta^q v, normalized"""
    for al in range(F.size):
        for be in range(F.size):
            if (al or be):
                cand = tuple(F.add(F.mul(al, x), F.mul(be, y)) for x, y in zip(u, v))
                if any(cand) and normalize(F, cand) == normalize(F, w):
                    r = tuple(F.add(F.mul(F.pow(al, q), x), F.mul(F.pow(be, q), y)) for x, y in zip(u, v))
                    return normalize(F, r)
    raise ValueError("w not on the line")

def test_example():
    q, F, Fq = setup(3, 1)
    lines = all_points(F)
    minus1 = F.neg(1)
    a = next(x for x in range(1, F.size) if F.pow(x, 4) == minus1)
    y1, y2 = 1, F.exp[1]
    f = lambda y: F.mul(a, F.pow(y, 3))
    gens = [((0, y1, f(y1)), (0, y2, f(y2))), ((f(y1), 0, y1), (f(y2), 0, y2)), ((y1, f(y1), 0), (y2, f(y2), 0))]
    Us = [span_q(F, Fq, u, v) for u, v in gens]
    # U_0 = {(0,y,a y^3)} exactly
    assert set(Us[0]) == set((0, y, f(y)) for y in range(F.size))
    print("[2] q=3 example: MSRD by definition:", is_msrd_def(F, q, Us, lines), "| reformulation:", geom_conditions(F, q, gens, lines))
    B = [set(normalize(F, w) for w in U if any(w)) for U in Us]
    L = [normalize(F, cross(F, u, v)) for u, v in gens]
    tang = tangent_data(F, q, B, L, lines)
    assert all(len(v) == 1 for v in tang.values())
    print("    every point of the union lies on exactly one tangent: True")
    for i in range(3):
        tl = [tang[P][0] for P in B[i]]
        N = normalize(F, cross(F, tl[0], tl[1]))
        assert all(dot(F, x, N) == 0 for x in tl)
        on = [dot(F, L[j], N) == 0 for j in range(3)]
        rel = []
        for j in range(3):
            if j != i:
                X = normalize(F, cross(F, L[i], L[j]))
                rel.append(baer_involution(F, q, gens[j][0], gens[j][1], X) == N)
        print(f"    block {i}: tangents concurrent at N_{i}={N}; N on l_j (j=0,1,2): {on}; N = tau_j(l_i ^ l_j) for j != i: {rel}")

def all_baer_sublines(F, q, Fq, lines, pts):
    """all Baer sublines of all lines of PG(2,q^2): as (frozenset of points, line)"""
    res = {}
    for l in lines:
        on = [P for P in pts if dot(F, l, P) == 0]
        for P1, P2, P3 in itertools.combinations(on, 3):
            # subline through 3 points: scale so that P3 = P1 + P2
            # find c1,c2 with c1 P1 + c2 P2 ~ P3
            found = None
            for c in range(1, F.size):
                cand = tuple(F.add(x, F.mul(c, y)) for x, y in zip(P1, P2))
                if normalize(F, cand) == P3:
                    found = c
                    break
            u, v = P1, tuple(F.mul(found, y) for y in P2)
            S = frozenset(normalize(F, w) for w in span_q(F, Fq, u, v) if any(w))
            assert len(S) == q + 1
            if S not in res:
                res[S] = (l, u, v)
    return res

def test_q3_exhaustive():
    q, F, Fq = setup(3, 1)
    pts = all_points(F)
    lines = pts
    subl = all_baer_sublines(F, q, Fq, lines, pts)
    print(f"[3] q=3: {len(subl)} Baer sublines in PG(2,9) (expected 91*30 = 2730)")
    items = list(subl.items())
    # fixed B1: on line x0 = 0, standard subline {(0,1,z): N(z) = -1} (as in the example)
    minus1 = F.neg(1)
    B1 = frozenset(normalize(F, (0, 1, z)) for z in range(1, F.size) if F.pow(z, q + 1) == minus1)
    assert B1 in subl
    l1 = subl[B1][0]
    # sublines compatible with B1 (R1 both ways)
    comp = [(S, d) for S, d in items if S != B1 and all(dot(F, l1, P) != 0 for P in S) and all(dot(F, d[0], P) != 0 for P in B1)]
    print(f"    sublines compatible with the fixed B1: {len(comp)}")
    nsol = 0
    nform = 0
    linesset = lines
    for a in range(len(comp)):
        S2, d2 = comp[a]
        for b in range(a + 1, len(comp)):
            S3, d3 = comp[b]
            if any(dot(F, d2[0], P) == 0 for P in S3) or any(dot(F, d3[0], P) == 0 for P in S2):
                continue
            # R2: no collinear triple, one point from each subline
            bad = False
            for P in B1:
                for R in S2:
                    l = cross(F, P, R)
                    if any(dot(F, l, T) == 0 for T in S3):
                        bad = True
                        break
                if bad:
                    break
            if bad:
                continue
            nsol += 1
            # predicted form: lines form a triangle; on each line the Baer involution swaps the two vertices
            Ls = [l1, d2[0], d3[0]]
            gens = [subl[B1][1:], d2[1:], d3[1:]]
            V = [normalize(F, cross(F, Ls[(i + 1) % 3], Ls[(i + 2) % 3])) for i in range(3)]  # V_i = l_j ^ l_k
            tri = all(dot(F, Ls[i], V[i]) != 0 for i in range(3))
            ok = tri
            if tri:
                for j in range(3):
                    i, k = (j + 1) % 3, (j + 2) % 3
                    # vertices on l_j are V_i and V_k
                    if baer_involution(F, q, gens[j][0], gens[j][1], V[i]) != V[k]:
                        ok = False
            nform += ok
    print(f"    solutions {{B1,B2,B3}} containing the fixed B1: {nsol}; of the 'triangle + conjugate vertices' form: {nform}")
    return nsol


def test_triangle(p, e):
    """triangle construction: B_0={(0,1,z):N(z)=c0}, B_1={(z,0,1):N(z)=c1}, B_2={(1,z,0):N(z)=c2}; MSRD <=> c0 c1 c2 != 1"""
    q, F, Fq = setup(p, e)
    lines = all_points(F)
    N = lambda z: F.pow(z, q + 1)
    w = F.exp[1]
    ok = True
    cnt = 0
    for c0 in Fq[1:]:
        for c1 in Fq[1:]:
            for c2 in Fq[1:]:
                d = []
                for c in (c0, c1, c2):
                    d.append(next(z for z in range(1, F.size) if N(z) == c))
                # U_0 = {(0, x, d0 x^q)} etc.: points (0,1,d0 x^(q-1)), norm N(d0) = c0
                def U(i, dl):
                    vecs = []
                    for x in range(F.size):
                        a, b = x, F.mul(dl, F.pow(x, q))
                        v = [0, 0, 0]
                        v[(i + 1) % 3] = a
                        v[(i + 2) % 3] = b
                        vecs.append(tuple(v))
                    return vecs
                Us = [U(i, d[i]) for i in range(3)]
                res = is_msrd_def(F, q, Us, lines)
                pred = F.mul(F.mul(c0, c1), c2) != 1
                ok &= (res == pred)
                cnt += res
    print(f"[4] q={q}: triangle construction MSRD <=> c0*c1*c2 != 1 : {ok}  ({cnt} of {(q-1)**3} triples MSRD)")

if __name__ == "__main__":
    test_equivalence()
    test_example()
    test_q3_exhaustive()
    for (p_, e_) in [(3, 1), (2, 2), (5, 1)]:
        test_triangle(p_, e_)
