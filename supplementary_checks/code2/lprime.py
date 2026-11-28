"""Corollary L' (the q-ary corollary of the lemma on partitions) by brute force.
Hypothesis H(g_1..g_{q-1}):  for every c in F:  sum_i dim_{F_q} ker(g_i(x) + c x) <= 1.
Claim: H  <=>  g_i = delta_i x^{q^{s_i}} + b x, one b in F, s_i units mod m, N(delta_i) pairwise distinct.
Exact reformulation used for the pruned search (no lemma): with z = -c,
   w_i(z) := dim ker(g_i - z x);  H <=> every g_i has all w_i(z) <= 1 ("admissible") and the supports
   M_i = {z : w_i(z) = 1} are pairwise disjoint.
Translation: (g_i) -> (g_i + a x) preserves H (c -> c - a) and acts freely; so every tuple is a unique translate of
one whose g_1 has zero x-coefficient ("normalised").   #all = Q * #normalised.
MODE full: no reduction at all: all Q^m polynomials, all ordered (q-1)-tuples (numpy), where feasible."""
import sys as _pk  # packaging change (4 lines): usage message; no line of the computation is touched
if __name__ == "__main__" and (len(_pk.argv) != 2 or _pk.argv[1] not in ("full", "reduced")):
    print("usage: python lprime.py full|reduced")
    _pk.exit(2)
import sys, itertools, math, time
from collections import Counter, defaultdict
sys.path.insert(0, '.')
from gfq import field_qm, ilog
import numpy as np

def polys_zero_x(F, q, m):
    """all q-polynomials with zero x-coefficient: coefficient tuples (a_1..a_{m-1}); returns value tables."""
    Q = F.Q
    frob = [[F.pw(x, q ** i) for x in range(Q)] for i in range(m)]
    for coef in itertools.product(range(Q), repeat=m - 1):
        tab = [0] * Q
        for i, a in enumerate(coef, start=1):
            if a:
                la = F.log[a]; fr = frob[i]
                for x in range(1, Q):
                    tab[x] = F.addt[tab[x]][F.exp[la + F.log[fr[x]]]]
        yield coef, tab

def support_mask(F, q, tab):
    """returns bitmask of {z : ker(g - zx) != 0} if all kernels have dim <= 1, else None."""
    Q = F.Q
    cnt = Counter()
    for x in range(1, Q):
        z = F.exp[F.log[tab[x]] + (Q - 1) - F.log[x]] if tab[x] else 0
        cnt[z] += 1
    if any(v != q - 1 for v in cnt.values()):
        return None
    mk = 0
    for z in cnt: mk |= 1 << z
    return mk

def reduced(q, m):
    F = field_qm(q, m); Q = F.Q; theta = (Q - 1) // (q - 1)
    norm = lambda x: F.pw(x, theta)
    t0 = time.time()
    A0 = []       # (coef, mask)
    for coef, tab in polys_zero_x(F, q, m):
        mk = support_mask(F, q, tab)
        if mk is not None: A0.append((coef, mk))
    mono = [c for c, _ in A0 if sum(1 for a in c if a) == 1]
    def shift(mk, a):
        out = 0; z = 0
        while mk:
            if mk & 1: out |= 1 << F.addt[z][a]
            mk >>= 1; z += 1
        return out
    allp = []     # (index in A0, a, mask)
    for i, (coef, mk) in enumerate(A0):
        for a in range(Q):
            allp.append((i, a, shift(mk, a)))
    bymask = defaultdict(list)
    for j, (i, a, mk) in enumerate(allp): bymask[mk].append(j)
    masks_np = np.array([mk for (_, _, mk) in allp], dtype=np.uint64)
    full = (1 << Q) - 1
    tuples = []   # normalised tuples as lists of indices into allp
    def rec(level, chosen, union):
        if level == q - 1:            # last polynomial: support = complement of union minus one point
            comp = full & ~union
            z = 0; c = comp
            while c:
                if c & 1:
                    for j in bymask.get(comp & ~(1 << z), ()): tuples.append(chosen + [j])
                c >>= 1; z += 1
            return
        idx = np.nonzero((masks_np & np.uint64(union)) == 0)[0]
        for j in idx:
            rec(level + 1, chosen + [int(j)], union | allp[j][2])
    if q == 2:
        for i, (coef, mk) in enumerate(A0): tuples.append([i * Q])   # a = 0 entry of g_1
    else:
        for i, (coef, mk) in enumerate(A0):
            j1 = i * Q                                                # (i, a=0)
            assert allp[j1][1] == 0
            rec(2, [j1], mk)
    # check the form
    units = [s for s in range(1, m) if math.gcd(s, m) == 1]
    bad = 0
    for tp in tuples:
        ok = True; norms = set()
        for j in tp:
            i, a, mk = allp[j]
            coef = A0[i][0]
            nz = [(s, c) for s, c in enumerate(coef, start=1) if c]
            if a != 0 or len(nz) != 1 or nz[0][0] not in units: ok = False; break
            norms.add(norm(nz[0][1]))
        if ok and len(norms) != q - 1: ok = False
        if not ok: bad += 1
    pred = math.factorial(q - 1) * (theta * len(units)) ** (q - 1)
    print(f"(q,m)=({q},{m}) Q={Q}: admissible with zero x-coeff {len(A0)} (monomials {len(mono)}, non-monomial {len(A0)-len(mono)}); "
          f"normalised ordered tuples satisfying H: {len(tuples)}; not of the claimed form: {bad}; "
          f"claimed family (normalised) (q-1)!(theta*phi(m))^(q-1) = {pred}; all tuples = Q x = {Q*len(tuples)}; "
          f"{'OK' if bad == 0 and pred == len(tuples) else 'MISMATCH'}  [{time.time()-t0:.1f}s]", flush=True)
    return len(tuples)

def full(q, m):
    """no reduction: kd[g][c] = dim ker(g + c x) for ALL q-polynomials g, all ordered (q-1)-tuples."""
    F = field_qm(q, m); Q = F.Q; theta = (Q - 1) // (q - 1)
    t0 = time.time()
    frob = [[F.pw(x, q ** i) for x in range(Q)] for i in range(m)]
    coefs = list(itertools.product(range(Q), repeat=m))
    kd = np.zeros((len(coefs), Q), dtype=np.uint8)
    for gi, coef in enumerate(coefs):
        tab = [0] * Q
        for i, a in enumerate(coef):
            if a:
                la = F.log[a]; fr = frob[i]
                for x in range(1, Q):
                    tab[x] = F.addt[tab[x]][F.exp[la + F.log[fr[x]]]]
        # number of x != 0 with g(x) = -c x, per c
        cnt = [0] * Q
        for x in range(1, Q):
            z = F.exp[F.log[tab[x]] + (Q - 1) - F.log[x]] if tab[x] else 0
            cnt[F.negt[z]] += 1
        kd[gi] = [ilog(v + 1, q) for v in cnt]
    n = len(coefs); total = 0; found = []
    if q == 2:
        ok = np.nonzero(kd.max(axis=1) <= 1)[0]; total = len(ok); found = [(int(g),) for g in ok]
    elif q == 3:
        for g1 in range(n):
            if kd[g1].max() > 1: continue
            ok = np.nonzero((kd + kd[g1]).max(axis=1) <= 1)[0]
            total += len(ok); found += [(g1, int(g2)) for g2 in ok]
    elif q == 4:
        for g1 in range(n):
            if kd[g1].max() > 1: continue
            s1 = kd + kd[g1]
            for g2 in np.nonzero(s1.max(axis=1) <= 1)[0]:
                ok = np.nonzero((kd + s1[g2]).max(axis=1) <= 1)[0]
                total += len(ok); found += [(g1, int(g2), int(g3)) for g3 in ok]
    # check form
    units = [s for s in range(1, m) if math.gcd(s, m) == 1]
    norm = lambda x: F.pw(x, theta)
    bad = 0
    for tp in found:
        bs = set(); norms = set(); ok = True
        for g in tp:
            coef = coefs[g]; bs.add(coef[0])
            nz = [(s, c) for s, c in enumerate(coef) if c and s > 0]
            if len(nz) != 1 or nz[0][0] not in units: ok = False; break
            norms.add(norm(nz[0][1]))
        if not ok or len(bs) != 1 or len(norms) != q - 1: bad += 1
    pred = Q * math.factorial(q - 1) * (theta * len(units)) ** (q - 1)
    print(f"FULL (q,m)=({q},{m}): all {n} q-polynomials, all ordered {q-1}-tuples: satisfying H: {total}; not of the claimed form: {bad}; "
          f"claimed family Q (q-1)! (theta phi(m))^(q-1) = {pred}; {'OK' if bad == 0 and pred == total else 'MISMATCH'}  [{time.time()-t0:.1f}s]", flush=True)

if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "reduced":
        for (q, m) in [(2, 2), (2, 3), (3, 2), (3, 3), (4, 2), (5, 2), (2, 4), (2, 5), (4, 3), (3, 4)]:
            reduced(q, m)
    else:
        for (q, m) in [(2, 2), (2, 3), (3, 2), (4, 2), (2, 4), (3, 3)]:
            full(q, m)
