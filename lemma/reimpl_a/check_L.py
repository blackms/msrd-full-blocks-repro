"""Check Statement L (weakened form): q-1 linear sets of rank m of PG(1,q^m), each avoiding infinity
(=> U = graph {(g(x),x)} of a q-polynomial g), whose union covers F^* (points <(z,1)>, z != 0).
Claim: every such g is a monomial delta x^{q^s}, gcd(s,m)=1, and the cover is the set of norm classes.

Method: value set V(g) = {g(x)/x : x != 0}, as bitmask over log-domain Z/(Q-1) (0 excluded; if 0 in V(g) the
mask simply does not record it).  A cover by q-1 sets each of size <= theta forces |V(g) minus 0| = theta.
We enumerate *all* q-polynomials up to the scaling g -> c g (which rotates the mask), reconstruct all rotated
masks, and run an exhaustive exact-cover DFS over distinct masks.  No scattered/disjoint assumption is made:
the DFS allows overlapping sets too (plain cover), to test the weakening literally.
"""
import sys, itertools, time
sys.path.insert(0, __import__('os').path.dirname(__file__))
from ff import GF
from math import gcd


def run(q, m, allow_overlap=True):
    Q = q ** m
    F = GF(Q)
    n1 = Q - 1
    theta = (Q - 1) // (q - 1)
    full = (1 << n1) - 1
    t0 = time.time()
    # frob[k][x] = x^(q^k)
    frob = [[F.pow(x, q ** k) for x in range(Q)] for k in range(m)]
    # normalised q-polys: first nonzero coefficient equal to 1
    masks = {}  # mask(normalised) -> list of coefficient tuples
    npoly = 0
    logt = F.log
    Fq = set(F.subfield(q))
    reps = []
    seen = set()
    for x in range(1, Q):
        if x not in seen:
            reps.append(x)
            for c in Fq:
                if c:
                    seen.add(F.mul(c, x))
    assert len(reps) == theta
    for lead in range(m):
        for rest in itertools.product(range(Q), repeat=m - lead - 1):
            coeffs = (0,) * lead + (1,) + rest
            npoly += 1
            mask = 0
            zero_in = False
            # g(x)/x for x over representatives of F^*/F_q^* suffices (g(cx)/(cx)=g(x)/x for c in F_q)
            for x in reps:
                v = 0
                for k in range(lead, m):
                    c = coeffs[k]
                    if c:
                        v = F.addt[v][F.mul(c, frob[k][x])]
                if v == 0:
                    zero_in = True
                    continue
                e = (logt[v] - logt[x]) % n1
                mask |= 1 << e
            pc = bin(mask).count('1')
            if pc == theta:
                masks.setdefault(mask, []).append((coeffs, zero_in))
            else:
                assert pc < theta
    def is_monomial(coeffs):
        nz = [k for k, c in enumerate(coeffs) if c]
        return len(nz) == 1 and gcd(nz[0], m) == 1
    # all rotated masks
    allmasks = {}  # mask -> has_nonmonomial_preimage
    def rot(M, r):
        return ((M << r) | (M >> (n1 - r))) & full
    n_norm_full = sum(len(v) for v in masks.values())
    n_norm_nonmono = sum(1 for v in masks.values() for (c, z) in v if not is_monomial(c))
    zero_flag = any(z for v in masks.values() for (c, z) in v)
    for M, lst in masks.items():
        nonmono = any(not is_monomial(c) for (c, z) in lst)
        for r in range(n1):
            R = rot(M, r)
            allmasks[R] = allmasks.get(R, False) or nonmono
    mlist = list(allmasks.keys())
    by_bit = [[] for _ in range(n1)]
    for M in mlist:
        for b in range(n1):
            if M >> b & 1:
                by_bit[b].append(M)
    covers = []
    sys.setrecursionlimit(10000)

    def dfs(covered, chosen):
        if covered == full:
            covers.append(tuple(sorted(chosen)))
            return
        if len(chosen) == q - 1:
            return
        # lowest uncovered bit
        b = (~covered & full)
        b = (b & -b).bit_length() - 1
        for M in by_bit[b]:
            if not allow_overlap and (M & covered):
                continue
            # counting bound: remaining sets must be able to cover the rest
            newc = covered | M
            rem = n1 - bin(newc).count('1')
            if rem > (q - 2 - len(chosen)) * theta:
                continue
            dfs(newc, chosen + [M])

    dfs(0, [])
    covers = sorted(set(covers))
    # expected: norm classes = residues mod (q-1) in log domain
    norm_masks = []
    for c in range(q - 1):
        M = 0
        for e in range(c, n1, q - 1):
            M |= 1 << e
        norm_masks.append(M)
    expected = tuple(sorted(norm_masks))
    bad = [cv for cv in covers if any(allmasks[M] for M in cv)]
    print(f"(q,m)=({q},{m}) Q={Q} theta={theta}: normalised q-polys={npoly}, with |V\\0|=theta: {n_norm_full} "
          f"(non-monomial: {n_norm_nonmono}; any with 0 in V: {zero_flag}); distinct rotated masks={len(mlist)}; "
          f"covers by q-1 sets (overlap allowed={allow_overlap}): {len(covers)}; "
          f"covers == [norm classes]: {covers == [expected]}; covers using a non-monomial g: {len(bad)}; "
          f"time {time.time()-t0:.1f}s", flush=True)
    return covers == [expected] and not bad


if __name__ == "__main__":
    pairs = [tuple(map(int, a.split(','))) for a in sys.argv[1:]]
    ok = True
    for q, m in pairs:
        ok &= run(q, m)
    print("ALL OK" if ok else "FAILURE")
