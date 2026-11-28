"""Direct brute-force MSRD checker, independent of every search formulation.

Input: blocks G_i in F_Q^{3 x 2} (generator matrix G = (G_1|...|G_t), Q = q^2), given as
       a list of pairs of column vectors [(u_i1, u_i2)], u_ij in F_Q^3.
It enumerates ALL codewords xG, x in F_Q^3 (q^6 of them), and for each block computes
rk_q(c_i) from the definition (the F_q-dimension of the F_q-span of the entries of c_i),
by enumerating the span {l*c_i1 + m*c_i2 : l, m in F_q} and taking log_q of its size.
Returns (dimension k of the code, minimum sum-rank distance, weight distribution).
MSRD  <=>  k = 3 and d = N - k + 1 = 2t - 2.
"""
from itertools import product


def rank_q(F, Fq, c):
    """F_q-dimension of the F_q-span of the entries of c (c a tuple of 2 elements of F_Q)."""
    span = set()
    for l in Fq:
        a = F.mul[l][c[0]]
        for m in Fq:
            span.add(F.add[a][F.mul[m][c[1]]])
    size, r, q = len(span), 0, len(Fq)
    while size > 1:
        assert size % q == 0
        size //= q
        r += 1
    return r


def code_stats(F, q, blocks):
    Fq = F.subfield(q)
    Q, add, mul = F.Q, F.add, F.mul
    cols = [u for blk in blocks for u in blk]
    wd = {}
    words = set()
    for x in product(range(Q), repeat=3):
        cw = tuple(add[add[mul[x[0]][u[0]]][mul[x[1]][u[1]]]][mul[x[2]][u[2]]] for u in cols)
        words.add(cw)
        w = sum(rank_q(F, Fq, cw[2 * i:2 * i + 2]) for i in range(len(blocks)))
        wd[w] = wd.get(w, 0) + 1
    # dimension over F_Q
    size, k = len(words), 0
    while size > 1:
        assert size % Q == 0
        size //= Q
        k += 1
    if k < 3:
        d = 0  # the map x -> xG is not injective: some nonzero x gives the zero word
    else:
        assert wd.get(0, 0) == 1
        d = min(w for w in wd if w > 0)
    return k, d, dict(sorted(wd.items()))


def is_msrd(F, q, blocks):
    k, d, wd = code_stats(F, q, blocks)
    N = 2 * len(blocks)
    nondeg = all(rank_q_cols(F, q, blk) == 2 for blk in blocks)
    return (k == 3 and nondeg and d == N - 3 + 1), k, d, wd


def rank_q_cols(F, q, blk):
    """F_q-rank of the two columns of a block (non-degeneracy: must be 2)."""
    Fq = F.subfield(q)
    span = set()
    for l in Fq:
        for m in Fq:
            span.add(tuple(F.add[F.mul[l][blk[0][i]]][F.mul[m][blk[1][i]]] for i in range(3)))
    return {1: 0, q: 1, q * q: 2}[len(span)]
