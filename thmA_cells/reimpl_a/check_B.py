"""Theorem B, dimension-count step, tested non-vacuously on random pairs of blocks (own code).
For two m-dim F_q-subspaces U_i,U_j of F^{m+1} spanning hyperplanes Pi_i != Pi_j with U_i cap Pi_j = 0 = U_j cap Pi_i,
and s in (Z/m)^x:  F_s := D_ij cap E^s_ij (dim m-2).  Claim used in Theorem B: at most ONE F_q-hyperplane A of U_i has
W_A = <A>_F containing F_s (for m >= 3).  Also: MSRD check of LRS systems by definition (numpy-free, slow but exact)."""
import sys, os, itertools, random, time
sys.path.insert(0, os.path.dirname(__file__))
from ff import GF
from check_T import LA, fq_span, fq_hyperplanes, weight, lrs_blocks, is_msrd
from math import gcd

random.seed(7)

def run(q, m, trials):
    Q = q ** m
    F = GF(Q)
    la = LA(F)
    k = m + 1
    units = [s for s in range(1, m) if gcd(s, m) == 1]
    hist = {}
    done = 0
    t0 = time.time()
    while done < trials:
        Bi = [tuple(random.randrange(Q) for _ in range(k)) for _ in range(m)]
        Bj = [tuple(random.randrange(Q) for _ in range(k)) for _ in range(m)]
        if la.rank(Bi) < m or la.rank(Bj) < m:
            continue
        hi = la.nullspace(Bi, k)[0]
        hj = la.nullspace(Bj, k)[0]
        if la.rank([hi, hj]) < 2:
            continue
        Ei, Ej = fq_span(F, q, Bi), fq_span(F, q, Bj)
        if weight(la, q, hi, Ej) or weight(la, q, hj, Ei):
            continue
        done += 1
        lam0 = [la.dot(hi, b) for b in Bj]
        Ahyps = fq_hyperplanes(F, q, Bi)
        for s in units:
            vals = [F.pow(x, q ** s) for x in lam0]
            ns = la.nullspace([tuple(vals)], m)
            Es = []
            for x in ns:
                v = [0] * k
                for c, b in zip(x, Bj):
                    if c:
                        v = [F.addt[p][F.mul(c, r)] for p, r in zip(v, b)]
                Es.append(tuple(v))
            Fs = la.nullspace([hi, hj] + [tuple(x) for x in la.nullspace(Es, k)], k)
            assert len(Fs) == m - 2
            cnt = 0
            for A in Ahyps:
                # F_s subset of W_A  <=> rank(A + Fs) == rank(A) = m-1
                if la.rank(list(A) + list(Fs)) == m - 1:
                    cnt += 1
            hist[cnt] = hist.get(cnt, 0) + 1
    print(f"(q,m)=({q},{m}): {trials} random admissible pairs x {len(units)} exponents: histogram of #A with W_A ⊇ D∩E^s: "
          f"{dict(sorted(hist.items()))}  (claim: never > 1)  [{time.time()-t0:.1f}s]", flush=True)
    return max(hist) <= 1

if __name__ == "__main__":
    ok = True
    for (q, m, n) in [(2, 3, 300), (3, 3, 150), (4, 3, 40), (2, 4, 150), (3, 4, 25), (2, 5, 60)]:
        ok &= run(q, m, n)
    print("Theorem-B step OK" if ok else "VIOLATION FOUND")
    # MSRD by definition for the LRS systems used in check_T (q-1 blocks, k=m+1)
    for (q, m) in [(3, 3)]:
        Q = q ** m
        F = GF(Q)
        Fq = F.subfield(q)
        avals = [next(x for x in range(1, Q) if F.norm(x, q) == c) for c in Fq if c]
        t0 = time.time()
        print(f"LRS (q,m)=({q},{m}) k={m+1}, {q-1} blocks MSRD by definition:", is_msrd(F, q, lrs_blocks(F, q, m, m + 1, avals), m + 1),
              f"[{time.time()-t0:.1f}s]", flush=True)
