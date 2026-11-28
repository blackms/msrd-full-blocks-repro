"""Sanity check of one consequence at (q,m) = (3,2): the system of Thm 6.18 of the source (three blocks of
rank 2 in dimension 3 over F_9) admits no further point, i.e. no MSRD system with profile (2,2,2,1), K = 3,
contains it.  (By Theorem B(iii) every [(2,2,2),3] MSRD system is equivalent to it.)  From the definition:
hyperplane weights.  Also (2,2,2,2): no fourth block of rank 2 (all 2-dim F_3-subspaces through... skipped: follows).
"""
import sys as _pk  # packaging change (4 lines): usage message; no line of the computation is touched
if __name__ == "__main__" and len(_pk.argv) > 1 and _pk.argv[1] in ("-h", "--help"):
    print("usage: python a2_sanity_f9.py      (no arguments)")
    _pk.exit(0)
import itertools
from ff import GF

F = GF(3, 2)
Q = 9
a = next(x for x in range(1, Q) if F.pw(x, 4) == F.neg(1))
U0 = {(0, y, F.mul(a, F.pw(y, 3))) for y in range(Q)}
U1 = {(F.mul(a, F.pw(y, 3)), 0, y) for y in range(Q)}
U2 = {(y, F.mul(a, F.pw(y, 3)), 0) for y in range(Q)}
hyps = []
for l in itertools.product(range(Q), repeat=3):
    nz = [x for x in l if x]
    if nz and nz[0] == 1:
        hyps.append(l)
assert len(hyps) == 91


def wt(block, l):
    z = sum(1 for v in block if F.dot(l, v) == 0)
    d = 0
    while z > 1:
        z //= 3
        d += 1
    return d


base = [sum(wt(B, l) for B in (U0, U1, U2)) for l in hyps]
print("Thm 6.18 system over F_9 (a^4 = -1, a = %d): max hyperplane weight = %d (MSRD iff <= 2)" % (a, max(base)))
ok = 0
for P in hyps:  # same normalisation gives the 91 points
    blk = {tuple(F.mul(c, x) for x in P) for c in (0, 1, 2)}
    if max(b + wt(blk, l) for b, l in zip(base, hyps)) <= 2:
        ok += 1
print("points P of PG(2,9) such that the system plus <P>_{F_3} is MSRD (profile (2,2,2,1), K = 3): %d of 91" % ok)
