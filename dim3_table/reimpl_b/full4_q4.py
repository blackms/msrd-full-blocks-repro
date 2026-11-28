"""Independent check of main/c1_fullq_dim4.py at q = 4: no MSRD system with q = 4 blocks of rank 2 in dimension 4 over F_16
(profile (2,2,2,2), k = 4, N = 8, kappa = 4 = m + 2).

Method (different from that program): projection.  Let u in U_1, u != 0.  The quotient by <u>_F is an MSRD system of
dimension 3 with profile (1,2,2,2) (Lemma 6.2 of the source).  By the exhaustive enumerations of this directory
(pure_dim3.py: every MSRD triple of Baer sublines over F_16 that admits a point is concurrent and admits exactly two
points, and then extends to a (2,2,2,1,1) system; classify31.py cell (4,2): such a system is unique up to equivalence,
the doubly extended LRS system) the quotient is equivalent to
   U'_a = {(x, a x^4, N(a) x)}  (a over representatives of the 3 norm classes),  point <e_1> or <e_3>.
Lift: coordinates with u = e_4; block scalars on U_2..U_4 and on U_1, the scaling of y_4 and the maps
y_4 -> y_4 + l(y) (l F-linear) give WLOG
   U_1 = <e_4, e_p>_{F_4} (p = 1 or 3),  U_2 = U'_{a_2} x 0,  U_j = {(v, phi_j(v))}, phi_j(x) = c_j x + d_j x^4 arbitrary.
All 2 x 256^2 lifts are tested on all 4369 hyperplanes (kernel dimensions of binomials A x + B x^4 in closed form:
2 if A = B = 0, 1 if A, B != 0 and N(A) = N(B), else 0; cross-checked against the generic counter)."""
import itertools, sys, time
import numpy as np
from core import Ctx, block_vectors_span, hyperplane_weights

ctx = Ctx(4, 2)
F, Q, q = ctx.F, ctx.Q, 4
Nm = ctx.norm
reps = ctx.proj_reps(4)        # hyperplanes a = (a1,a2,a3,a4)
areps = []
seen = set()
for a in range(1, Q):
    if int(Nm[a]) not in seen:
        seen.add(int(Nm[a]))
        areps.append(a)


def binom_dim(A, B):
    d = np.zeros(A.shape, dtype=np.int64)
    d[(A == 0) & (B == 0)] = 2
    both = (A != 0) & (B != 0)
    d[both & (Nm[A] == Nm[B])] = 1
    return d


def block_AB(a, c, d):
    """for block {(x, a x^4, N(a) x, c x + d x^4)} and all hyperplanes: A = a1 + a3 N(a) + a4 c, B = a2 a + a4 d;
    c, d may be arrays (broadcast on axis 1)"""
    a1, a2, a3, a4 = (reps[:, i][:, None] for i in range(4))
    A = F.addt[F.addt[a1, F.mult[a3, int(Nm[a])]], F.mult[a4, c]]
    B = F.addt[F.mult[a2, a], F.mult[a4, d]]
    return A, B


def generic_dims(a, c, d):
    x = np.arange(Q)
    vecs = np.stack([x, F.mult[a][ctx.frob[1]], F.mult[int(Nm[a])][x], F.addt[F.mult[c][x], F.mult[d][ctx.frob[1]]]], axis=1)
    _, W = hyperplane_weights(ctx, [vecs], 4, reps=reps)
    return W[:, 0]


# cross-check closed form
rng = np.random.default_rng(3)
for _ in range(20):
    a = areps[int(rng.integers(3))]
    c, d = int(rng.integers(Q)), int(rng.integers(Q))
    A, B = block_AB(a, np.array([c])[None, :], np.array([d])[None, :])
    assert (binom_dim(A, B)[:, 0] == generic_dims(a, c, d)).all()
print("closed-form kernel dimensions agree with the generic counter (20 random blocks)")

cc, dd = np.meshgrid(np.arange(Q), np.arange(Q), indexing='ij')
cc = cc.ravel()[None, :]
dd = dd.ravel()[None, :]
for p in (0, 2):
    t0 = time.time()
    ep = [0, 0, 0, 0]
    ep[p] = 1
    U1 = block_vectors_span(ctx, [[0, 0, 0, 1], ep])
    _, W1 = hyperplane_weights(ctx, [U1], 4, reps=reps)
    A, B = block_AB(areps[0], np.array([0])[None, :], np.array([0])[None, :])
    W12 = W1[:, 0] + binom_dim(A, B)[:, 0]
    assert W12.max() <= 3
    # all phi_3
    A3, B3 = block_AB(areps[1], cc, dd)
    D3 = binom_dim(A3, B3)                      # 4369 x 256
    ok3 = ((W12[:, None] + D3) <= 3).all(axis=0)
    A4, B4 = block_AB(areps[2], cc, dd)
    D4 = binom_dim(A4, B4)
    ok4 = ((W12[:, None] + D4) <= 3).all(axis=0)
    n3 = int(ok3.sum())
    found = 0
    for i3 in np.nonzero(ok3)[0]:
        W123 = W12 + D3[:, i3]
        ok = ((W123[:, None] + D4[:, ok4]) <= 3).all(axis=0)
        found += int(ok.sum())
    print(f"point e_{p+1}: lifts with three blocks (U_1,U_2,U_3) MSRD: {n3} of 256; with (U_1,U_2,U_4): {int(ok4.sum())}; "
          f"MSRD systems with four blocks (2,2,2,2) in dimension 4: {found}   [{time.time()-t0:.1f}s]", flush=True)
