"""The alternative W of the m = 4 remark of arXiv:2112.04989 (Remark 7.9 in the TeX counter):
   V = {(y, y^q)},   W = {(y^q, y^{q^2} + delta y)},  N(delta) not in {0,1},   over F_{q^4}.

Theorem F(a): in an MSRD system of dimension 2 with profile (4^{q-1},1,1) every full block has, as linear set,
a norm class {z : N(z) = c} in the coordinate in which the two points of the system are 0 and infinity.
Check from the definition: L_W is scattered, and for NO ordered pair (P, R) of points outside L_W is the image of
L_W under the projectivity P -> infinity, R -> 0 contained in one norm class.  Positive control: L_V is.
"""
import sys as _pk  # packaging change (4 lines): usage message; no line of the computation is touched
if __name__ == "__main__" and len(_pk.argv) > 1 and _pk.argv[1] in ("-h", "--help"):
    print("usage: python u1_w.py      (no arguments)")
    _pk.exit(0)
import sys
from ff import GF


def run(q, deltas_per_norm):
    p = [x for x in (2, 3, 5, 7) if q % x == 0][0]
    e = 0
    while p ** e < q:
        e += 1
    m = 4
    F = GF(p, e * m)
    Q = F.Q
    theta = (Q - 1) // (q - 1)
    normt = [F.norm(a, q) for a in range(Q)]
    allpts = [(z, 1) for z in range(Q)] + [(1, 0)]

    def pt(u):
        return (F.div(u[0], u[1]), 1) if u[1] else (1, 0)

    def det(X, Y):
        return F.sub(F.mul(X[0], Y[1]), F.mul(X[1], Y[0]))

    def is_norm_class_somewhere(L):
        Lset = set(L)
        out = [X for X in allpts if X not in Lset]
        hits = 0
        for P in out:
            dP = [det(X, P) for X in L]
            for R in out:
                if R == P:
                    continue
                n0 = None
                ok = True
                for X, d in zip(L, dP):
                    n = normt[F.div(det(X, R), d)]
                    if n0 is None:
                        n0 = n
                    elif n != n0:
                        ok = False
                        break
                if ok:
                    hits += 1
        return hits, len(out)

    LV = sorted({pt((y, F.pw(y, q))) for y in range(1, Q)})
    hits, nout = is_norm_class_somewhere(LV)
    print("q = %d: Q = %d, theta = %d. Control V: |L_V| = %d, points outside: %d, ordered pairs (P,R) making L_V a norm class: %d"
          % (q, Q, theta, len(LV), nout, hits))
    seen = {}
    tested = scattered = bad = 0
    for dl in range(1, Q):
        n = normt[dl]
        if n == 1:
            continue
        if seen.get(n, 0) >= deltas_per_norm:
            continue
        seen[n] = seen.get(n, 0) + 1
        vecs = [(F.pw(y, q), F.add(F.pw(y, q * q), F.mul(dl, y))) for y in range(1, Q)]
        if any(v == (0, 0) for v in vecs):
            print("  delta = %d: W has F_q-dimension < 4" % dl)
            continue
        L = sorted({pt(v) for v in vecs})
        tested += 1
        if len(L) != theta:
            print("  delta = %d (norm %d): |L_W| = %d, not scattered" % (dl, n, len(L)))
            continue
        scattered += 1
        hits, nout = is_norm_class_somewhere(L)
        if hits:
            bad += 1
            print("  delta = %d (norm %d): L_W IS a norm class for %d pairs" % (dl, n, hits))
    print("  W: deltas tested (N(delta) not in {0,1}): %d; scattered: %d; L_W a norm class w.r.t. some pair of outside points: %d"
          % (tested, scattered, bad))
    sys.stdout.flush()


run(3, 10 ** 9)   # all delta
run(4, 10 ** 9)   # all delta
run(5, 2)         # two delta per norm value
