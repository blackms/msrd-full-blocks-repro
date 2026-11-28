"""C3: direct verification (definition, all hyperplanes) of the multiply extended Gabidulin systems over F_{2^m}:
   U_1 = {(x, x^2, x^4, ..., x^{2^{k-1}}) : x in F_{2^m}}  (rank m),  U_{1+i} = <e_i>_{F_2}  (rank 1), i = 1..k.
Profile (m, 1^k), dimension k, N = m + k.  M(n) = 2^m - 1 + k,  Q + 1 = 2^m + 1,  kappa = min(k, m)."""
import sys, itertools
from srk import Ctx

def system(C, k, exps=None, npts=None):
    exps = list(range(k)) if exps is None else exps
    F = C.F
    blocks = [[tuple(C.frob(b, h) for h in exps) for b in C.basis]]
    pts = range(k) if npts is None else npts
    for i in pts:
        blocks.append([tuple(1 if j == i else 0 for j in range(k))])
    return blocks

if __name__ == "__main__":
    for (m, k) in [(3, 3), (5, 3), (5, 4), (5, 5), (4, 3), (4, 4), (6, 4), (7, 3), (7, 4), (3, 2), (9, 3)]:
        C = Ctx(2, 1, m)
        if C.Q ** (k - 1) > 3_000_000:
            print((m, k), "skipped (too many hyperplanes for this script)")
            continue
        blocks = system(C, k)
        ok, hist = C.is_msrd(blocks, k, True)
        N = m + k
        M = 2 ** m - 1 + k
        print("q=2 m=%d k=%d profile (%d,1^%d): N=%d kappa=%d  MSRD(definition)=%s  max hyperplane weight=%d  M(n)=%d  Q+1=%d  %s"
              % (m, k, m, k, N, min(k, N - k), ok, max(hist), M, 2 ** m + 1,
                 "<-- VIOLATES M <= Q+1 with kappa >= 4" if ok and M > 2 ** m + 1 and min(k, N - k) >= 4 else ""))
        if ok:
            print("     weight distribution of hyperplanes:", sorted(hist.items()))
