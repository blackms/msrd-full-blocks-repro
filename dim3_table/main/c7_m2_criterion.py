"""C7: m = 2, dimension 3, profile (2^{q-1},1,1), independent re-derivation of the normal-form count.
Blocks B_n = {(a_n z, b_n z, 1) : N(z) = 1}, N(a_n) = n, d_n = b_n / a_n.  Conditions derived by hand (results.md, Prop. 9):
 (i) d_n pairwise distinct; (ii) n N(d_n) pairwise distinct; (iii) for all triples: no x_1 + x_2 + x_3 = 0 with N(x_i) = r_i,
 r_i = N(d_j - d_k) / n_i  -- tested here by brute force over the circles (no Heron formula used).
Counts solutions with d_1 = 1 and compares with c2_dim3_ext.py."""
import sys, itertools
from srk import Ctx

def main(p, e):
    C = Ctx(p, e, 2)
    F, Q, q = C.F, C.Q, C.q
    FqS = [c for c in C.Fq if c]
    circ = {c: [x for x in range(1, Q) if C.norm(x) == c] for c in FqS}
    def triangle(r1, r2, r3):
        x1 = circ[r1][0]
        s3 = set(circ[r3])
        return any(F.add(x1, x2) in s3 for x2 in circ[r2])     # x3 = -(x1+x2), N(-1) = 1
    tri = {(r1, r2, r3): triangle(r1, r2, r3) for r1 in FqS for r2 in FqS for r3 in FqS}
    order = [1] + [n for n in FqS if n != 1]
    sols = []
    def rec(level, ds):
        if level == len(order):
            sols.append(tuple(ds)); return
        n = order[level]
        for d in ([1] if level == 0 else range(1, Q)):
            if any(d == d2 for (_, d2) in ds):
                continue
            nb = F.mul(n, C.norm(d))
            if any(nb == F.mul(n2, C.norm(d2)) for (n2, d2) in ds):
                continue
            ok = True
            for (n1, d1), (n2, d2) in itertools.combinations(ds, 2):
                r1 = F.div(C.norm(F.sub(d2, d)), n1)
                r2 = F.div(C.norm(F.sub(d1, d)), n2)
                r3 = F.div(C.norm(F.sub(d1, d2)), n)
                if tri[(r1, r2, r3)]:
                    ok = False; break
            if ok:
                rec(level + 1, ds + [(n, d)])
    rec(0, [])
    lrs = [s for s in sols if len({F.mul(n, d) for (n, d) in s}) == 1]
    print("q=%d: solutions (d_1 = 1): %d, of which d_n * n constant (LRS): %d" % (q, len(sols), len(lrs)))
    for s in sols[:4]:
        print("   ", s, " n*d_n:", [F.mul(n, d) for (n, d) in s])

if __name__ == "__main__":
    main(int(sys.argv[1]), int(sys.argv[2]))
