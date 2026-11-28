"""q = 2: one full block and k-1 points in dimension k, own code.

System ({(x^{2^{h_1}},...,x^{2^{h_{k-1}}}, x)}, <e_1>,...,<e_{k-1}>).  For a with support S (as a set of exponents,
the last coordinate has exponent 0): wt = dim ker + (k-1) - |S \ {0}|.  MSRD <=> for every non-empty S:
   K(S) <= |S| - 1 if 0 in S,     K(S) <= |S| if 0 not in S,
K(S) = max kernel dimension over all polynomials with support exactly S.  K is invariant under translation of S.
K(S) computed exactly: monic in the lowest term, the coefficient of the second term normalised to 1 when the difference
of the two exponents is a unit (x -> lambda x), otherwise looped; the last coefficient by histogram."""
import itertools, math, sys
import numpy as np
from gf import GF

_cache = {}


def K(F, m, S):
    S = sorted(S)
    key = min(tuple(sorted((x - t) % m for x in S)) for t in S)
    if (m, key) in _cache:
        return _cache[(m, key)]
    S = list(key)
    s = len(S)
    Q = F.Q
    if s == 1:
        r = 0
    elif s == 2:
        r = math.gcd(S[1], m)
    else:
        nz = np.arange(1, Q)
        frob = {h: F.pw_table(2 ** h) for h in S}
        if math.gcd(S[1], m) == 1:
            reps = [1]
        else:
            reps = list(range(1, Q))
        inv_last = F.invt[frob[S[-1]][nz]]
        best = 0
        for a in reps:
            base = F.addt[nz, F.mult[a][frob[S[1]][nz]]]
            for mid in itertools.product(range(1, Q), repeat=s - 3):
                g = base
                for c, h in zip(mid, S[2:-1]):
                    g = F.addt[g, F.mult[c][frob[h][nz]]]
                rr = F.mult[g, inv_last]
                cnt = np.bincount(rr, minlength=Q)
                cnt[0] = 0
                best = max(best, int(cnt.max()))
        r = (best + 1).bit_length() - 1
        assert 2 ** r == best + 1, (S, best)
    _cache[(m, key)] = r
    return r


def ok_system(F, m, hs):
    """hs: exponents of the first k-1 coordinates (distinct, non-zero); ghost exponent 0"""
    allexp = list(hs) + [0]
    for r in range(1, len(allexp) + 1):
        for S in itertools.combinations(allexp, r):
            bound = len(S) - 1 if 0 in S else len(S)
            if len(set(x % m for x in S)) < len(S):
                return False
            if K(F, m, S) > bound:
                return False
    return True


if __name__ == "__main__":
    for m in range(3, 12):
        F = GF(2 ** m)
        units = [h for h in range(1, m) if math.gcd(h, m) == 1]
        out = {}
        for e in (2, 3, 4):
            sols = [hs for hs in itertools.combinations(range(1, m), e) if ok_system(F, m, hs)]
            out[e] = sols
            if not sols:
                break
        print(f"m={m}: (m,1^2),k=3: {len(out.get(2, []))} exponent pairs; (m,1^3),k=4: {out.get(3, [])}; "
              f"(m,1^4),k=5: {out.get(4, [])}", flush=True)
