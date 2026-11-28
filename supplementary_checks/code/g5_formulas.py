"""Uniqueness of the normal form of Theorem C: how the normal form changes
 (i)  under a change of basis p_i -> c_i p_i (i = 1..k) of the SAME system:  a_{n,i} -> a_{n,i} c_k^{q^{h_{n,i}}} / c_i,
      h unchanged, N(a_{n,i}) multiplied by N(c_k/c_i) (the same factor for every block n);
 (ii) under a block scalar U_n -> mu U_n (an EQUIVALENT system, not the same one unless mu in F_q^*):
      a_{n,i} -> a_{n,i} mu^{1 - q^{h_{n,i}}}, h and N(a_{n,i}) unchanged.
Checked as equalities of sets of vectors over F_27 (q = 3) and F_16 (q = 4), k = 3, random data.
"""
import sys as _pk  # packaging change (4 lines): usage message; no line of the computation is touched
if __name__ == "__main__" and len(_pk.argv) > 1 and _pk.argv[1] in ("-h", "--help"):
    print("usage: python g5_formulas.py      (no arguments; fixed seed)")
    _pk.exit(0)
import random
from ff import GF

random.seed(7)
for (p, e, q, m) in [(3, 3, 3, 3), (2, 4, 4, 2), (2, 6, 4, 3)]:
    F = GF(p, e)
    Q = F.Q
    for trial in range(200):
        k = 3
        h = [random.randrange(1, m) for _ in range(k - 1)]
        a = [random.randrange(1, Q) for _ in range(k - 1)]
        U = {tuple([F.mul(a[i], F.pw(x, q ** h[i])) for i in range(k - 1)] + [x]) for x in range(Q)}
        # (i) coordinates of the same vectors in the basis c_i e_i: divide coordinate i by c_i
        c = [random.randrange(1, Q) for _ in range(k)]
        Unew = {tuple(F.div(v[i], c[i]) for i in range(k)) for v in U}
        a2 = [F.div(F.mul(a[i], F.pw(c[k - 1], q ** h[i])), c[i]) for i in range(k - 1)]
        pred = {tuple([F.mul(a2[i], F.pw(y, q ** h[i])) for i in range(k - 1)] + [y]) for y in range(Q)}
        assert Unew == pred
        assert all(F.norm(a2[i], q) == F.mul(F.norm(a[i], q), F.norm(F.div(c[k - 1], c[i]), q)) for i in range(k - 1))
        # (ii) block scalar
        mu = random.randrange(1, Q)
        muU = {tuple(F.mul(mu, x) for x in v) for v in U}
        a3 = [F.mul(a[i], F.pw(mu, (1 - q ** h[i]) % (Q - 1))) for i in range(k - 1)]
        pred = {tuple([F.mul(a3[i], F.pw(y, q ** h[i])) for i in range(k - 1)] + [y]) for y in range(Q)}
        assert muU == pred
        assert all(F.norm(a3[i], q) == F.norm(a[i], q) for i in range(k - 1))
        if F.pw(mu, q) != mu and trial < 5:
            assert muU != U or all(F.pw(mu, (1 - q ** h[i]) % (Q - 1)) == 1 for i in range(k - 1))
    print("F_%d (q = %d, m = %d): formulas (i) and (ii) hold on 200 random blocks" % (Q, q, m))
