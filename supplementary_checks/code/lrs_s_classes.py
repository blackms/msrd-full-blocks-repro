"""Side check for the comparison with arXiv:2603.17636 (number of inequivalent LRS codes): at (q,m) = (3,5), two full
blocks, is LRS_k(sigma = q) block-equivalent to an LRS code with respect to sigma' = q^2 ?
That paper counts Psi(k,m) = phi(m)/2 classes of generators for k <= m-2 and Psi = 1 for k in {m-1, m}.
Exhaustive over all a'' with distinct norms (chain test of lrs_dual.py); control: sigma' = q^4 = sigma^{-1} must succeed.
"""
import sys as _pk  # packaging change (4 lines): usage message; no line of the computation is touched
if __name__ == "__main__" and len(_pk.argv) > 1 and _pk.argv[1] in ("-h", "--help"):
    print("usage: python lrs_s_classes.py [k ...]      (default: 2 3 4 5; reads lrs_dual.py next to it)")
    _pk.exit(0)
import itertools
import sys
from ff import GF, fq_basis

src = open(__file__.replace("lrs_s_classes.py", "lrs_dual.py")).read().replace("\nmain()\n", "\n")
ns = {}
exec(compile(src, "lrs_dual", "exec"), ns)
q, m = 3, 5
F = GF(3, 5)
t = q - 1
N = t * m
beta = fq_basis(F, q)
avec = ns["norm_reps"](F, q)
ks = [int(x) for x in sys.argv[1:]] or [2, 3, 4, 5]
for k in ks:
    E = ns["lrs_gen"](F, q, m, k, 1, avec, [beta] * t)
    for sp in (4, 2, 3):
        found = 0
        tested = 0
        for a2 in itertools.product(range(1, F.Q), repeat=t):
            if F.norm(a2[0], q) == F.norm(a2[1], q):
                continue
            tested += 1
            if ns["chain_test"](F, q, m, E, sp, list(a2)) is not None:
                found += 1
        print("(q,m,k) = (3,5,%d): LRS_k(sigma = q) as an LRS code w.r.t. sigma' = q^%d: a'' tested %d, presentations %d" % (k, sp, tested, found))
        sys.stdout.flush()
