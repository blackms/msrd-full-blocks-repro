"""Exhaustive search for [(3,3),4]_{8/2} MSRD systems (q=2,m=3,k=4, two full blocks). Own code.
Normal form (GL(4,8) + F_2-basis changes): U_1 = F_2<e_1,e_2,e_3>; U_2 = F_2<b_1,b_2,b_3>, b_i=(beta_i, v_i),
(beta_1,beta_2,beta_3) = (1,w,w^2) fixed F_2-basis of F_8 (U_2 cap Pi_1 = 0 is necessary), v_1 = 0 (shear e_0 -> e_0+v).
Remaining: v_2, v_3 in F_8^3 : 8^6 cases. MSRD <=> for all hyperplanes h: dim(U_1 cap h) + dim(U_2 cap h) <= 3."""
import sys, os, itertools, time
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
from ff import GF

F = GF(8)
assert F.p == 2
mul = np.array([[F.mul(a, b) for b in range(8)] for a in range(8)], dtype=np.int64)
w = F.exp[1]
beta = [1, w, F.mul(w, w)]
# rank over F_2 of three elements of F_8 (ints, addition = xor)
def rk(vs):
    S = {0}
    for v in vs:
        S |= {s ^ v for s in S}
    return {1: 0, 2: 1, 4: 2, 8: 3}[len(S)]
RK = np.zeros((8, 8, 8), dtype=np.int8)
for a in range(8):
    for b in range(8):
        for c in range(8):
            RK[a, b, c] = rk([a, b, c])
V3 = np.array(list(itertools.product(range(8), repeat=3)), dtype=np.int64)  # 512 x 3
hyps = [h for h in itertools.product(range(8), repeat=4) if any(h) and h[next(i for i, a in enumerate(h) if a)] == 1]
assert len(hyps) == 585
ok = np.ones((512, 512), dtype=bool)
t0 = time.time()
for h in hyps:
    r1 = RK[h[1], h[2], h[3]]            # rank of h restricted to U_1  => dim(U_1 cap h) = 3 - r1
    need = 3 - r1                        # need rank of h on U_2 >= need   (3-r1 + 3-r2 <= 3)
    if need <= 0:
        continue
    d1 = mul[h[0], beta[0]]
    hv = mul[h[1], V3[:, 0]] ^ mul[h[2], V3[:, 1]] ^ mul[h[3], V3[:, 2]]   # h'.v for each v (512)
    D2 = mul[h[0], beta[1]] ^ hv
    D3 = mul[h[0], beta[2]] ^ hv
    R = RK[d1][np.ix_(D2, D3)]
    ok &= (R >= need)
print("configurations (v_2,v_3):", 512 * 512, " MSRD systems found:", int(ok.sum()), " time %.1fs" % (time.time() - t0))
