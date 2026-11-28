"""C4 (q = 2): one block of rank m plus rank-1 blocks.
K(S) := max over all 2-polynomials  sum_{h in S} c_h x^{2^h}  with ALL c_h != 0 (support exactly S) of dim_{F_2} ker,  S subset Z/m.
By Theorem 5 / Theorem 6 of results.md (normal forms forced by Lemma GF), for q = 2:
  (A) profile (m, 1^k), dimension k:  MSRD systems <-> k-subsets H of Z/m with K(S) <= |S|-1 for every S subset H, |S| >= 2;
  (B) profile (m, 1^{k-1}), dimension k: MSRD systems <-> (k-1)-subsets H' of Z/m \ {0} with
        K(S u {0}) <= |S|  for every non-empty S subset H',   and   K(S) <= |S| for every S subset H', |S| >= 2.
K is invariant under S -> S + c and S -> -S (adjoint).  Exact computation: the two torus actions (scaling the polynomial,
substituting x -> mu x) normalise two coefficients to 1 when two exponents differ by a unit mod m (always if m is prime);
the remaining coefficient tuples are enumerated; rank over F_2 by vectorised Gaussian elimination (numpy).
Every MSRD system reported here is re-verified from the definition in c3_counterexample.py / below when small enough."""
import sys, itertools, math, time
import numpy as np
from srk import Ctx

class Q2:
    def __init__(self, m):
        self.m = m
        self.C = Ctx(2, 1, m)
        F = self.C.F
        Q = self.Q = F.size
        self.EXP = np.array(F.exp[:Q - 1] * 2, dtype=np.int64)
        self.LOG = np.array([0] + [F.log[a] for a in range(1, Q)], dtype=np.int64)
        self.basis = [1 << i for i in range(m)]          # elements are ints = bit vectors over F_2 (gf.py, p = 2)
        self.bpow = {h: np.array([F.pow(b, 2 ** h) for b in self.basis], dtype=np.int64) for h in range(m)}
        self.cache = {}
    def vmul(self, a, b):
        r = self.EXP[(self.LOG[a] + self.LOG[b]) % (self.Q - 1)]
        return np.where((a == 0) | (b == 0), 0, r)
    def canon(self, S):
        m = self.m
        # only symmetries under which K is PROVABLY invariant: translations (composition with a Frobenius power) and
        # negation (adjoint map w.r.t. the trace form).  Multiplication of the exponents by a unit is NOT used
        # (first version of this script used it; results for m <= 11 are identical, see c4_rerun.log).
        best = None
        for u in (1, m - 1):
            for c in S:
                T = tuple(sorted(((h - c) * u) % m for h in S))
                if best is None or T < best:
                    best = T
        return best
    def K(self, S):
        S = self.canon(tuple(S))
        if S in self.cache:
            return self.cache[S]
        m, Q = self.m, self.Q
        s = len(S)
        if s == 1:
            self.cache[S] = 0
            return 0
        # choose two exponents with unit difference, if any
        pair = None
        for a, b in itertools.combinations(range(s), 2):
            if math.gcd(S[a] - S[b], m) == 1:
                pair = (a, b)
                break
        fixed = list(pair) if pair else [0]
        free = [i for i in range(s) if i not in fixed]
        nfree = len(free)
        total = (Q - 1) ** nfree
        best = 0
        CH = 1 << 20
        for start in range(0, total, CH):
            idx = np.arange(start, min(total, start + CH), dtype=np.int64)
            coefs = []
            t = idx.copy()
            for _ in range(nfree):
                coefs.append(1 + (t % (Q - 1)))
                t //= (Q - 1)
            rows = []
            for i in range(m):
                v = np.zeros(len(idx), dtype=np.int64)
                for j in fixed:
                    v ^= self.bpow[S[j]][i]
                for cf, j in zip(coefs, free):
                    v ^= self.vmul(cf, np.full(len(idx), self.bpow[S[j]][i], dtype=np.int64))
                rows.append(v)
            R = np.stack(rows)                      # m x batch, each entry a bit vector
            rank = np.zeros(len(idx), dtype=np.int64)
            for bit in range(m):
                msk = 1 << bit
                has = (R & msk) != 0                # m x batch
                piv_exists = has.any(axis=0)
                piv_row = has.argmax(axis=0)
                piv_val = np.where(piv_exists, R[piv_row, np.arange(len(idx))], 0)
                R = np.where(has, R ^ piv_val, R)   # also clears the pivot row itself
                rank += piv_exists
            best = max(best, int((m - rank).max()))
        self.cache[S] = best
        return best

def run(m, kmax=5):
    t0 = time.time()
    E = Q2(m)
    Zm = list(range(m))
    print("=== q = 2, m = %d (Q = %d) ===" % (m, E.Q), flush=True)
    # (A)
    good = {1: [(h,) for h in Zm]}
    resA = {}
    for k in range(2, min(kmax, m) + 1):
        cur = []
        prev = set(good[k - 1])
        for H in itertools.combinations(Zm, k):
            if H[0] != 0:
                continue                       # up to translation
            if any(tuple(sorted(x for x in H if x != h)) not in prev and
                   E.canon(tuple(x for x in H if x != h)) not in {E.canon(p) for p in prev} for h in H):
                continue
            if E.K(H) <= k - 1:
                cur.append(H)
        # store all translates for the subset test of the next level
        allk = set()
        for H in cur:
            for c in Zm:
                allk.add(tuple(sorted((h + c) % m for h in H)))
        good[k] = sorted(allk)
        classes = sorted({E.canon(H) for H in cur})
        resA[k] = classes
        print(" (A) profile (m,1^%d), dim %d: admissible exponent sets up to translation and negation: %d  %s   [M = Q-1+%d, kappa = %d]  time %.0fs"
              % (k, k, len(classes), classes[:6], k, min(k, m), time.time() - t0), flush=True)
        if not cur:
            break
    # (B) profile (m, 1^{k-1}) in dimension k, k = 4, 5
    for k in (4, 5):
        if k - 1 > m - 1:
            continue
        sols = []
        for Hp in itertools.combinations(range(1, m), k - 1):
            ok = True
            for r in range(1, k):
                for S in itertools.combinations(Hp, r):
                    if E.K((0,) + S) > r:
                        ok = False; break
                    if r >= 2 and E.K(S) > r:
                        ok = False; break
                if not ok:
                    break
            if ok:
                sols.append(Hp)
        print(" (B) profile (m,1^%d), dim %d: admissible (h_1..h_%d) [last coordinate exponent 0]: %d  %s   [M = Q-1+%d = Q+%d, kappa = %d]  time %.0fs"
              % (k - 1, k, k - 1, len(sols), sols[:8], k - 1, k - 2, min(k, m - 1), time.time() - t0), flush=True)
    return E, resA

if __name__ == "__main__":
    for m in [int(a) for a in sys.argv[1:]]:
        run(m)
