"""Remark "reduction to the full-block case", (a)-(d): parameter-level check by explicit closure under the three operations
(S3)(i) puncturing, (S3)(ii) duality, (S2) projection, as stated in the paper (section "Setting").
State = (K, N): MSRD system of dimension K, length N, containing q chosen full blocks (rank m),
R = N - qm = total rank of the other blocks.
  puncture one unit of an 'other' block: needs N >= K+1 and R >= 1      -> (K, N-1)
  project from one vector of an 'other' block: needs 1 <= K-2, R >= 1  -> (K-1, N-1)
     (projection from j vectors, j <= min(R, K-2), = j single projections)
  dual: needs K <= N-1                                                  -> (N-K, N)
Cor. B' : profile (m^q), dimension K', non-trivial (2 <= K' <= qm-2), kappa0=min(K',qm-K'):
          impossible iff kappa0 <= m+1, except (q,m,kappa0)=(3,2,3)."""
import sys as _pk  # packaging change (4 lines): usage message; no line of the computation is touched
if __name__ == "__main__" and len(_pk.argv) > 1 and _pk.argv[1] in ("-h", "--help"):
    print("usage: python a2_params.py      (no arguments)")
    _pk.exit(0)
import sys

def closure(K, N, q, m, ops):
    seen = {(K, N)}
    st = [(K, N)]
    while st:
        k, n = st.pop()
        R = n - q * m
        nxt = []
        if 'p' in ops and R >= 1 and n >= k + 1:
            nxt.append((k, n - 1))
        if 'j' in ops and R >= 1 and k - 2 >= 1:
            nxt.append((k - 1, n - 1))
        if 'd' in ops and k <= n - 1:
            nxt.append((n - k, n))
        for s in nxt:
            if s not in seen:
                seen.add(s)
                st.append(s)
    return seen

def excludedBp(Kp, q, m):
    if not (2 <= Kp <= q * m - 2):
        return False
    k0 = min(Kp, q * m - Kp)
    if (q, m, k0) == (3, 2, 3):
        return False
    return k0 <= m + 1

cnt = 0
bad = {k: 0 for k in ['a1_amend', 'a1_fixed', 'a2', 'b', 'c', 'd', 'd_dual_more', 'conseq', 'A3']}
first = {}
def flag(key, info):
    bad[key] += 1
    first.setdefault(key, info)

for q in (2, 3, 4, 5, 7, 8, 9):
    for m in range(2, 7):
        qm = q * m
        for N in range(qm, 3 * qm + 4):
            for K in range(1, N + 1):
                cnt += 1
                R = N - qm
                kap = min(K, N - K)
                P = closure(K, N, q, m, 'p')
                reach_full_same_K = (K, qm) in P
                # (a) first clause: key a1_amend = the wording "iff K <= qm-1" (wrong at K = qm); key a1_fixed = "iff K <= qm" (as in the paper)
                if reach_full_same_K != (K <= qm - 1):
                    flag('a1_amend', (q, m, K, N))
                if reach_full_same_K != (K <= qm):
                    flag('a1_fixed', (q, m, K, N))
                if kap >= 4:
                    # (a) second clause
                    lhs = reach_full_same_K and min(K, qm - K) >= 4
                    if lhs != (4 <= K <= qm - 4):
                        flag('a2', (q, m, K, N))
                    # (b)
                    Pd = closure(N - K, N, q, m, 'p')
                    lhs = ((N - K, qm) in Pd) and min(N - K, qm - (N - K)) >= 4
                    if lhs != (4 <= N - K <= qm - 4):
                        flag('b', (q, m, K, N))
                    # (c)
                    if K >= qm - 3 and N - K >= qm - 3:
                        PJ = closure(K, N, q, m, 'pj')
                        got = any(n == qm and min(k, qm - k) >= 4 for (k, n) in PJ)
                        if got != (qm >= 8):
                            flag('c', (q, m, K, N))
                # (d)
                if 2 <= K <= N - 2:
                    PJ = closure(K, N, q, m, 'pj')
                    exc = any(n == qm and excludedBp(k, q, m) for (k, n) in PJ)
                    PJD = closure(K, N, q, m, 'pjd')
                    exc2 = any(n == qm and excludedBp(k, q, m) for (k, n) in PJD)
                    if (q, m) != (3, 2):
                        claim_possible = max(K, N - K) <= (q - 1) * m - 2
                        if (not exc) != claim_possible:
                            flag('d', (q, m, K, N))
                        if claim_possible:
                            assert min(K, N - K) >= m + 2 and N <= 2 * (q - 1) * m - 4
                    else:
                        if (not exc) != (N == 6 and K == 3):
                            flag('d', (q, m, K, N))
                    if exc2 != exc:
                        flag('d_dual_more', (q, m, K, N))
                    # "Consequently": cases kappa>=4 either settled by (d) or m+2<=K<=(q-1)m-2 and
                    # puncturing alone reaches (m^q) with the same K and kappa0 >= m+2
                    if kap >= 4:
                        settled = exc
                        if (q, m) != (3, 2):
                            trig = (kap <= m + 1) or (max(K, N - K) >= (q - 1) * m - 1)
                            if settled != trig:
                                flag('conseq', (q, m, K, N))
                        if not settled:
                            ok = (m + 2 <= K <= (q - 1) * m - 2) and reach_full_same_K and min(K, qm - K) >= m + 2
                            if not ok:
                                flag('conseq', (q, m, K, N))
                # Cor. A.3 with the hypothesis (q,m) != (3,2): K <= qm (puncturable) => kappa0<=1 or >= m+2
                k0 = min(K, qm - K)
                if reach_full_same_K and (q, m) != (3, 2):
                    # existence would need (K,qm) not excluded by B'
                    if excludedBp(K, q, m) != (2 <= k0 <= m + 1):
                        flag('A3', (q, m, K, N))
print("cases", cnt)
for k in bad:
    print(k, "mismatches:", bad[k], "first:", first.get(k))
# N range of non-excluded non-trivial cases
print("non-excluded non-trivial (q,m,K,N) with N>qm (i.e. genuinely mixed), small box:")
for q in (2, 3, 4, 5):
    for m in range(2, 5):
        qm = q * m
        L = []
        for N in range(qm, 3 * qm + 4):
            for K in range(2, N - 1):
                PJ = closure(K, N, q, m, 'pj')
                if not any(n == qm and excludedBp(k, q, m) for (k, n) in PJ):
                    L.append((K, N))
        print((q, m), L[:12], '...' if len(L) > 12 else '')
