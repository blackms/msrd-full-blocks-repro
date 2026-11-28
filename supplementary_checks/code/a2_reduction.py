"""The remark "reduction to the full-block case": for which (K, N) does a system with >= q full blocks reduce to the
full-block case, and by which operation.

Pure arithmetic on the three operations of the source, as they are stated there:
  puncturing  (Lemma 6.3(i)):  keeps K; removing all companions needs final length q*m >= K + 1;
  duality     (Lemma 6.3(ii)): K -> N - K (needs K <= N - 1), same profile;
  projection  (Lemma 6.2) from j vectors of the companions: K -> K - j, 0 <= j <= min(R, K - 2), R = N - q*m,
              the q chosen full blocks keep rank m.
A full-block system (m^q) of dimension K0 is
  * a case of the full-block conjecture iff kappa_0 = min(K0, q*m - K0) >= 4,
  * excluded by Corollary B' iff 2 <= kappa_0 <= m + 1 and not (q,m,kappa_0) = (3,2,3).

The script enumerates (q, m, K, N) and checks the following closed forms ((a)-(c) are those of the remark):
 (a) puncturing alone reaches a case of the full-block conjecture  <=>  4 <= K <= q*m - 4;
 (b) dual + puncturing                                             <=>  4 <= N - K <= q*m - 4;
 (c) for kappa >= 4, neither (a) nor (b)                           <=>  K >= q*m - 3 and N - K >= q*m - 3;
     then projection (+ puncturing) reaches a case of the full-block conjecture <=> q*m >= 8;
 (d) some chain reaches a full-block system excluded by Corollary B'
        <=>  (non-trivial and) max(K, N-K) >= (q-1)*m - 1 or min(K, N-K) <= m + 1,
     with the single exception (q,m) = (3,2), K = N - K = 3 (the system of Thm 6.18 itself);
 (e) hence the survivors satisfy m + 2 <= K, N - K <= (q-1)*m - 2, and for them puncturing alone gives the
     full-block case with the same K and kappa_0 >= m + 2.
"""
import sys as _pk  # packaging change (4 lines): usage message; no line of the computation is touched
if __name__ == "__main__" and len(_pk.argv) > 1 and _pk.argv[1] in ("-h", "--help"):
    print("usage: python a2_reduction.py      (no arguments)")
    _pk.exit(0)
import itertools


def reachable_fullblock_dims(q, m, K, N):
    """set of dimensions K0 of (m^q)-systems reachable from an MSRD system (K, N) with >= q full blocks"""
    R = N - q * m
    out = set()
    starts = [K]
    if K <= N - 1:
        starts.append(N - K)          # dual code, same profile
    for K1 in starts:
        for j in range(0, min(R, K1 - 2) + 1 if K1 >= 2 else 1):
            K2 = K1 - j
            # after projecting from j companion vectors the length is N - j; puncture the other companions
            if K2 <= q * m - 1:
                out.add(K2)
            if K2 == q * m and N - j == q * m:
                out.add(K2)           # nothing left to puncture (trivial, K0 = N0)
    return out


def excluded_by_Bprime(q, m, K0):
    k0 = min(K0, q * m - K0)
    if not (2 <= K0 <= q * m - 2):
        return False
    if k0 > m + 1:
        return False
    if (q, m, k0) == (3, 2, 3):
        return False
    return True


bad = 0
cases = 0
for q in (2, 3, 4, 5, 7, 8):
    for m in (2, 3, 4, 5):
        qm = q * m
        for N in range(qm, 3 * qm + 3):
            for K in range(1, N):
                cases += 1
                kappa = min(K, N - K)
                R = N - qm
                reach = reachable_fullblock_dims(q, m, K, N)
                # (a), (b)
                a_ok = (K <= qm - 1) and min(K, qm - K) >= 4
                b_ok = (N - K <= qm - 1) and min(N - K, qm - (N - K)) >= 4
                assert a_ok == (4 <= K <= qm - 4)
                assert b_ok == (4 <= N - K <= qm - 4)
                if kappa >= 4:
                    neither = not a_ok and not b_ok
                    if neither != (K >= qm - 3 and N - K >= qm - 3):
                        bad += 1
                        print("c-fail", q, m, K, N)
                    if neither:
                        conj_case = any(min(K0, qm - K0) >= 4 for K0 in reach)
                        if conj_case != (qm >= 8):
                            bad += 1
                            print("c2-fail", q, m, K, N, sorted(reach))
                # (d)
                if 2 <= K <= N - 2:
                    excl = any(excluded_by_Bprime(q, m, K0) for K0 in reach)
                    closed = (max(K, N - K) >= (q - 1) * m - 1) or (min(K, N - K) <= m + 1)
                    if (q, m) == (3, 2) and K == 3 and N == 6:
                        closed = False
                    if excl != closed:
                        bad += 1
                        print("d-fail", q, m, K, N, sorted(reach), excl, closed)
                    if not excl:
                        # (e)
                        if not ((q, m, K, N) == (3, 2, 3, 6)):
                            assert m + 2 <= K <= (q - 1) * m - 2 and m + 2 <= N - K <= (q - 1) * m - 2
                            assert K in reach and min(K, qm - K) >= m + 2
print("cases:", cases, "mismatches:", bad)
# the example K = qm, N = 2qm
q, m = 3, 3
print("example K = qm, N = 2qm at (q,m) = (3,3):", sorted(reachable_fullblock_dims(q, m, q * m, 2 * q * m)))
# list, for small (q,m), the non-trivial (K, N) not excluded
for q, m in [(2, 2), (2, 3), (3, 2), (3, 3), (4, 2), (4, 3), (5, 2)]:
    qm = q * m
    surv = []
    for N in range(qm, 3 * qm + 3):
        for K in range(2, N - 1):
            reach = reachable_fullblock_dims(q, m, K, N)
            if not any(excluded_by_Bprime(q, m, K0) for K0 in reach):
                surv.append((K, N))
    print("(q,m) = (%d,%d): non-trivial (K,N) with >= q full blocks not excluded by Cor. B': %s" % (q, m, surv))
