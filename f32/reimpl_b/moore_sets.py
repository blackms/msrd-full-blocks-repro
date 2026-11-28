"""Hereditary Moore exponent sets (own code).

S = {h_0 = 0 < h_1 < ... } subset of Z/m is a Moore exponent set for (q, m) iff no non-zero q-polynomial
sum_{h in S} c_h x^{q^h} over F_{q^m} has kernel of F_q-dimension >= |S|.
'exact(S)': no polynomial with support EXACTLY S has >= q^{|S|} roots.
Hereditary Moore (HM): exact(T) for every subset T of S with |T| >= 2  (then every T is a Moore exponent set).
The system ({(x^{q^{h_1}},...,x^{q^{h_k}})}, <e_1>,...,<e_k>) is MSRD iff {h_1..h_k} is HM.

Method for exact(S): translate so that 0 in S (Frobenius twist of the coefficients), make the polynomial monic in x,
normalise the coefficient a of x^{q^{h_1}} to a set of representatives of F^*/(F^*)^{q^{h_1}-1} (substitution x -> lambda x),
loop over the middle coefficients, and get the root counts for ALL values of the last coefficient c at once as the
histogram of  g(x)/x^{q^{h_last}}  over x != 0   (g = the polynomial without its last term; root <=> c = -g(x)/x^{q^h}).
"""
import sys
import itertools
import math
import numpy as np
from gf import GF


def exact_ok(F, q, m, S):
    """True iff no polynomial with support exactly S (0 in S) has >= q^{|S|} roots."""
    S = sorted(S)
    assert S[0] == 0
    s = len(S)
    Q = F.Q
    nz = np.arange(1, Q)
    frob = {h: F.pw_table(q ** h) for h in S}
    if s == 2:
        return math.gcd(S[1], m) == 1  # kernel of x + c x^{q^h} has dimension 0 or gcd(h, m)
    # representatives for coefficient of x^{q^{h_1}}
    e = q ** S[1] - 1
    img = set(int(F.pw(x, e)) for x in range(1, Q))
    reps, covered = [], set()
    for a in range(1, Q):
        if a not in covered:
            reps.append(a)
            covered |= {F.mul(a, t) for t in img}
    inv_last = F.invt[frob[S[-1]][nz]]
    thresh = q ** s - 1  # non-zero roots needed
    for a in reps:
        base = F.addt[nz, F.mult[a][frob[S[1]][nz]]]  # x + a x^{q^{h1}} on x != 0
        for mid in itertools.product(range(1, Q), repeat=s - 3):
            g = base
            for c, h in zip(mid, S[2:-1]):
                g = F.addt[g, F.mult[c][frob[h][nz]]]
            r = F.mult[g, inv_last]  # g(x)/x^{q^h_last}; root of g + c x^{..} <=> c = -r
            cnt = np.bincount(r, minlength=Q)
            cnt[0] = 0  # c = 0 is not exact support
            if cnt.max() >= thresh:
                return False
    return True


def main(q, m, kmax):
    F = GF(q ** m)
    print(f"== q={q} m={m}", flush=True)
    good = {}  # size -> set of frozensets containing 0 that are HM
    units = [h for h in range(1, m) if math.gcd(h, m) == 1]
    good[2] = {frozenset((0, h)) for h in units}
    print(f" size 2: {len(good[2])} HM sets containing 0 (differences coprime to m)")
    cache = {}

    def canon(T):
        T = sorted(T)
        t0 = T[0]
        return tuple(sorted((x - t0) % m for x in T))

    def is_exact(T):
        # exactness is invariant under translation of the exponent set (Frobenius twist): normalise to all translates
        # and take the lexicographically smallest translate as cache key
        T = list(T)
        key = min(tuple(sorted((x - t) % m for x in T)) for t in T)
        if key not in cache:
            cache[key] = exact_ok(F, q, m, list(key))
        return cache[key]

    for s in range(3, kmax + 1):
        cur = set()
        for rest in itertools.combinations(range(1, m), s - 1):
            S = (0,) + rest
            # hereditary: all (s-1)-subsets (translated to contain 0) must be HM
            ok = True
            for drop in range(s):
                T = [x for i, x in enumerate(S) if i != drop]
                Tn = frozenset((x - T[0]) % m for x in T)
                if Tn not in good[s - 1]:
                    ok = False
                    break
            if ok and is_exact(S):
                cur.add(frozenset(S))
        good[s] = cur
        ap = 0
        for S in cur:
            S = sorted(S)
            # arithmetic progression with unit difference?
            isap = any(set((S[0] + d * i) % m for i in range(s)) == set(S) or
                       any(set((b + d * i) % m for i in range(s)) == set(S) for b in S)
                       for d in units)
            ap += isap
        print(f" size {s}: {len(cur)} HM sets containing 0; of which AP with unit difference: {ap}; "
              f"examples: {[sorted(S) for S in sorted(cur, key=sorted)[:6]]}", flush=True)
        if not cur:
            break


if __name__ == "__main__":
    q, m, kmax = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    main(q, m, kmax)
