"""C2: classification of MSRD systems of dimension 3 over F_{q^m} with profile (m^{q-1}, 1^e), e = 2 or 3, in the normal form
of Theorem 4 (results.md):   points e_1, e_2 (and e_3 if e = 3),
      F_n = {(a_n x^{q^{s_n}}, b_n x^{q^{t_n}}, x) : x in F},   n in F_q^*,  N(a_n) = n,  s_n, t_n units mod m,
a_n = a fixed element of norm n (the reparametrisation x -> mu x moves a_n over its norm class), b_n in F^* arbitrary.
The normal form is a consequence of Lemma GF (projections from e_1 and e_2); everything else is brute force:
for every line lambda = (1, l2, l3), l2 != 0 [lines through neither e_1 nor e_2], the weight is sum_n dim ker(a x^{q^s} + l2 b x^{q^t} + l3 x)
(+1 if e = 3 and l3 = 0) and must be <= 2;  lines through e_1 (resp. e_2): N(b_n) pairwise distinct (resp. N(a_n), by construction).
Normalisation: b_1 = 1 for the block n = 1 (diagonal map diag(1, beta, 1)).
Output: all solutions; LRS test:  s_n = -t_n = s for all n  and  a_n^{q^{s}}... (see is_lrs)."""
import sys, itertools, math, time
import numpy as np
from srk import Ctx, lrs_blocks

def main(p, e, m, ext=2, verbose=True, validate=3):
    C = Ctx(p, e, m)
    F, Q, q = C.F, C.Q, C.q
    t0 = time.time()
    EXP = np.array(F.exp[:Q - 1] * 2, dtype=np.int64)
    LOG = np.array([0] + [F.log[a] for a in range(1, Q)], dtype=np.int64)
    ADD = np.array([[F.add(a, b) for b in range(Q)] for a in range(Q)], dtype=np.int64)
    def vmul(a, b):
        r = EXP[(LOG[a] + LOG[b]) % (Q - 1)]
        return np.where((a == 0) | (b == 0), 0, r)
    def vpow(a, k):
        r = EXP[(LOG[a] * k) % (Q - 1)]
        return np.where(a == 0, 0, r)
    units = [s for s in range(1, m) if math.gcd(s, m) == 1] if m > 1 else [0]
    theta = (Q - 1) // (q - 1)
    # projective representatives of F^* / F_q^*: g^i, i < theta
    xs = np.array([F.exp[i] for i in range(theta)], dtype=np.int64)
    xpow = {s: vpow(xs, q ** s) for s in units}
    # lines (1, l2, l3), l2 != 0
    L2 = np.repeat(np.arange(1, Q), Q)
    L3 = np.tile(np.arange(Q), Q - 1)
    nl = len(L2)
    norm_rep = {}
    for a in range(1, Q):
        norm_rep.setdefault(C.norm(a), a)
    FqS = [c for c in C.Fq if c]
    one_idx = FqS.index(1)
    def masks_for(a, s, b, t):
        # zeros of a x^{q^s} + l2 b x^{q^t} + l3 x over projective x: equivalently a x^{q^s - 1} + l2 b x^{q^t - 1} + l3 = 0
        u = vmul(a, vpow(xs, q ** s - 1))            # theta values
        v = vmul(b, vpow(xs, q ** t - 1))
        cnt = np.zeros(nl, dtype=np.int64)
        for i in range(theta):
            val = ADD[ADD[u[i], vmul(L2, v[i])], L3]
            cnt += (val == 0)
        # cnt = (q^d - 1)/(q-1)
        z1 = cnt == 1
        z2 = cnt >= 2
        assert np.all((cnt == 0) | (cnt == 1) | (cnt == q + 1) | (cnt > q + 1))
        z3 = cnt > q + 1
        return z1, z2, z3
    def tobits(arr):
        return int.from_bytes(np.packbits(arr.astype(np.uint8), bitorder='little').tobytes(), 'little')
    types = {n: [] for n in FqS}
    for n in FqS:
        a = norm_rep[n]
        for s in units:
            for t in units:
                for b in range(1, Q):
                    z1, z2, z3 = masks_for(a, s, b, t)
                    if z3.any():
                        continue            # a line of weight >= 3 from this block alone
                    types[n].append((s, t, b, C.norm(b), tobits(z1), tobits(z2)))
    if verbose:
        print("(q,m)=(%d,%d) e=%d: lines %d, block types per norm %s, time %.0fs" % (q, m, ext, nl, [len(types[n]) for n in FqS], time.time() - t0), flush=True)
    # extra point e_3: lines with l3 = 0 get +1
    base1 = tobits(L3 == 0) if ext == 3 else 0
    order = [1] + [n for n in FqS if n != 1]
    sols = []
    nodes = 0
    def rec(level, W1, W2, usedNb, chosen):
        nonlocal nodes
        if level == len(order):
            sols.append(tuple(chosen))
            return
        n = order[level]
        for (s, t, b, nb, z1, z2) in types[n]:
            if level == 0 and b != 1:
                continue
            if nb in usedNb:
                continue
            if z2 & (W1 | W2) or z1 & W2:
                continue
            nodes += 1
            nW2 = W2 | z2 | (W1 & z1)
            nW1 = (W1 | z1) & ~nW2
            rec(level + 1, nW1, nW2, usedNb | {nb}, chosen + [(n, s, t, b)])
    rec(0, base1, 0, frozenset(), [])
    def is_lrs(sol):
        # LRS (doubly extended) in normal form: t_n = -s_n = s constant, and a_n^{q^s} * b_n constant  (sigma = q^s);
        ss = {(sn % m, tn % m) for (_, sn, tn, _) in sol}
        if len(ss) != 1:
            return False
        sn, tn = next(iter(ss))
        if (sn + tn) % m != 0:
            return False
        vals = {F.mul(F.pow(norm_rep[n], q ** tn), b) for (n, _, _, b) in sol}
        return len(vals) == 1
    nl_ = [s for s in sols if not is_lrs(s)]
    print("RESULT (q,m)=(%d,%d), profile (m^{q-1},1^%d), dim 3: solutions in normal form (b_1 = 1): %d; LRS-type: %d; others: %d; nodes %d; time %.0fs"
          % (q, m, ext, len(sols), len(sols) - len(nl_), len(nl_), nodes, time.time() - t0), flush=True)
    # exponent patterns
    pat = {}
    for s in sols:
        key = tuple(sorted((sn, tn) for (_, sn, tn, _) in s))
        pat[key] = pat.get(key, 0) + 1
    for key, v in sorted(pat.items()):
        print("   exponent pattern (s_n,t_n):", key, " count", v)
    # validation from the definition
    def blocks_of(sol):
        blocks = []
        for (n, s, t, b) in sol:
            a = norm_rep[n]
            blocks.append([(F.mul(a, C.frob(x, s)), F.mul(b, C.frob(x, t)), x) for x in C.basis])
        blocks.append([(1, 0, 0)]); blocks.append([(0, 1, 0)])
        if ext == 3:
            blocks.append([(0, 0, 1)])
        return blocks
    tested = 0
    for s in (sols[:validate] + nl_[:validate]):
        ok = C.is_msrd(blocks_of(s), 3)
        tested += 1
        if not ok:
            print("   !!! validation from the definition FAILED for", s)
    print("   validated from the definition (all lines):", tested, "systems")
    if nl_:
        for s in nl_[:6]:
            print("   non-LRS example:", s)
    return sols, nl_, C, norm_rep

if __name__ == "__main__":
    p, e, m = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    ext = int(sys.argv[4]) if len(sys.argv) > 4 else 2
    main(p, e, m, ext)
