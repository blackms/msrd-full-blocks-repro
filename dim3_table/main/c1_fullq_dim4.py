"""C1: exhaustive search for MSRD systems of dimension 4 over F_{q^2} with q blocks of rank 2, q = 4
(first full-block instance of Conjecture 6.21 of arXiv:2610.23633: kappa = 4, M = q(q+1) = 20 > Q+1 = 17).

Symmetry reduction (rigorous, uses only the definition):
 * MSRD => the F-spans l_i = <U_i> are lines of PG(3,Q), pairwise skew (a plane or line containing two of them has weight >= 4).
 * three pairwise skew lines are GL(4,Q)-equivalent to l_1 = {(x,0)}, l_2 = {(0,x)}, l_3 = {(x,x)}, x in F^2;
   l_4 = {(x, Mx)} with M, M - I invertible.  Stabiliser: (x,y) -> (Ax, Ay), A in GL(2,Q).
 * U_i = {(x, M_i x): x in S_i~}, S_i~ a 2-dim F_q-subspace of F^2 spanning F^2, i.e. S_i = L_{S_i~} a Baer subline of PG(1,Q);
   only the subline matters (multiplying a block by a scalar changes no weight).  With A: S_1 = PG(1,q) standard;
   the remaining group is PGL(2,q) (and Frobenius), used on S_3.
 * necessary conditions used for pruning (planes through l_i have weight <= 3  <=>  the images of the other three sublines in
   PG(V/l_i) are pairwise disjoint):
     l_2: S_1, S_3, S_4;   l_1: S_2, S_3, M S_4;   l_3: S_1, S_2, (M-I) S_4;   l_4: M S_1, S_2, (M-I) S_3   pairwise disjoint.
 * every surviving candidate is tested from the definition on all (Q^4-1)/(Q-1) hyperplanes.
"""
import sys, itertools, time
from srk import Ctx

def main(p, e):
    C = Ctx(p, e, 2)
    F, Q, q, Fq = C.F, C.Q, C.q, C.Fq
    pts = [(1, t) for t in range(Q)] + [(0, 1)]
    idx = {P: i for i, P in enumerate(pts)}
    def norm_pt(v):
        if v[0]:
            return (1, F.div(v[1], v[0]))
        return (0, 1)
    # Baer sublines as (mask, basis)
    sub = {}
    for i, j in itertools.combinations(range(Q + 1), 2):
        u, v = pts[i], pts[j]
        for c in range(1, Q):
            v2 = (F.mul(c, v[0]), F.mul(c, v[1]))
            mask = 0
            for a in Fq:
                for b in Fq:
                    if a or b:
                        w = (F.add(F.mul(a, u[0]), F.mul(b, v2[0])), F.add(F.mul(a, u[1]), F.mul(b, v2[1])))
                        mask |= 1 << idx[norm_pt(w)]
            if mask not in sub:
                sub[mask] = (u, v2)
    masks = sorted(sub)
    print("q =", q, " Baer sublines of PG(1,Q):", len(masks), "(expected", q * (Q + 1), ")")
    std = 0
    for a in Fq:
        std |= 1 << idx[(1, a)]
    std |= 1 << idx[(0, 1)]
    assert std in sub
    def mat_perm(M):
        (a, b), (c, d) = M
        perm = []
        for (x, y) in pts:
            perm.append(idx[norm_pt((F.add(F.mul(a, x), F.mul(b, y)), F.add(F.mul(c, x), F.mul(d, y))))])
        return perm
    def img(perm, mask):
        r = 0
        i = 0
        while mask:
            if mask & 1:
                r |= 1 << perm[i]
            mask >>= 1
            i += 1
        return r
    # stabiliser of std in PGL(2,Q) x Frobenius: matrices over F_q, and the field automorphisms (which fix std)
    stab = []
    for a, b, c, d in itertools.product(Fq, repeat=4):
        if F.sub(F.mul(a, d), F.mul(b, c)):
            stab.append(mat_perm(((a, b), (c, d))))
    frob = [idx[norm_pt((x, F.pow(y, C.p)))] if x else idx[(0, 1)] for (x, y) in pts]
    disj1 = [mk for mk in masks if mk & std == 0]
    print("sublines disjoint from the standard one:", len(disj1))
    # orbits of disj1 under <stab, frob>
    reps = []
    seen = set()
    for mk in disj1:
        if mk in seen:
            continue
        reps.append(mk)
        orb = {mk}
        stack = [mk]
        while stack:
            x = stack.pop()
            for pm in stab + [frob]:
                y = img(pm, x)
                if y not in orb:
                    orb.add(y)
                    stack.append(y)
        seen |= orb
    print("orbit representatives for S_3:", len(reps))
    # all M with M, M-I invertible
    Ms = []
    one = 1
    for a, b, c, d in itertools.product(range(Q), repeat=4):
        if F.sub(F.mul(a, d), F.mul(b, c)) == 0:
            continue
        a1, d1 = F.sub(a, one), F.sub(d, one)
        if F.sub(F.mul(a1, d1), F.mul(b, c)) == 0:
            continue
        Ms.append(((a, b), (c, d), mat_perm(((a, b), (c, d))), mat_perm(((a1, b), (c, d1)))))
    print("matrices M with M, M-I invertible:", len(Ms))
    t0 = time.time()
    ncand = 0
    sols = []
    for S3 in reps:
        S2s = [mk for mk in masks if mk & std == 0 and mk & S3 == 0]
        S4s = [mk for mk in disj1 if mk & S3 == 0]
        for (r0, r1, pM, pM1) in Ms:
            MS1 = img(pM, std)
            M1S3 = img(pM1, S3)
            if MS1 & M1S3:
                continue
            for S4 in S4s:
                MS4 = img(pM, S4)
                if MS4 & S3:
                    continue
                M1S4 = img(pM1, S4)
                if M1S4 & std:
                    continue
                for S2 in S2s:
                    if S2 & MS4 or S2 & M1S4 or S2 & MS1 or S2 & M1S3:
                        continue
                    ncand += 1
                    # build blocks and test from the definition
                    def lift(mask, Mfun):
                        u, v = sub[mask]
                        return [Mfun(u), Mfun(v)]
                    def app(M, x):
                        (a, b), (c, d) = M
                        return (F.add(F.mul(a, x[0]), F.mul(b, x[1])), F.add(F.mul(c, x[0]), F.mul(d, x[1])))
                    M = (r0, r1)
                    blocks = [lift(std, lambda x: (x[0], x[1], 0, 0)),
                              lift(S2, lambda x: (0, 0, x[0], x[1])),
                              lift(S3, lambda x: (x[0], x[1], x[0], x[1])),
                              lift(S4, lambda x: (x[0], x[1]) + app(M, x))]
                    if C.is_msrd(blocks, 4):
                        sols.append((S2, S3, S4, M))
        print("  S3 rep done; candidates so far", ncand, "solutions", len(sols), "time %.0fs" % (time.time() - t0), flush=True)
    print("RESULT q=%d: candidates passing the necessary conditions: %d; MSRD systems (definition): %d" % (q, ncand, len(sols)))
    for s in sols[:5]:
        print("  example:", s)

if __name__ == "__main__":
    main(int(sys.argv[1]), int(sys.argv[2]))
