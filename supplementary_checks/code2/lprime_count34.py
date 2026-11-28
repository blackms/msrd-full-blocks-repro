"""count of scattered q-polynomials with zero x-coefficient at (3,4) (cross-check of the count of ../code/thmA_k3.c)
and at (3,3), (4,3), (5,3): monomial / non-monomial, to locate where the one-polynomial analogue first fails."""
import sys as _pk  # packaging change (4 lines): usage message; no line of the computation is touched
if __name__ == "__main__" and len(_pk.argv) > 1 and _pk.argv[1] in ("-h", "--help"):
    print("usage: python lprime_count34.py      (no arguments)")
    _pk.exit(0)
import sys
sys.path.insert(0, '.')
from gfq import field_qm
from lprime import polys_zero_x, support_mask
for (q, m) in [(3, 3), (4, 3), (5, 3), (3, 4)]:
    F = field_qm(q, m)
    tot = 0; mono = 0; ex = None
    for coef, tab in polys_zero_x(F, q, m):
        if support_mask(F, q, tab) is not None:
            tot += 1
            if sum(1 for a in coef if a) == 1: mono += 1
            elif ex is None: ex = coef
    print(f"(q,m)=({q},{m}): scattered with zero x-coefficient {tot}; monomials {mono}; non-monomial {tot-mono}; first non-monomial coefficients (a_1..a_{m-1}) = {ex}", flush=True)
