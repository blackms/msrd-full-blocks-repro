"""C1b: exhaustive search for MSRD systems of dimension 4 over F_{q^2} with q blocks of rank 2 (general small q).
Same normalisation as c1_fullq_dim4.py (l_1={(x,0)}, l_2={(0,x)}, l_3={(x,x)}, l_j={(x,M_j x)}, S_1 standard, S_3 up to PGL(2,q) x Frob).
Only conditions that follow directly from the definition are used for pruning (planes through a line l_i have weight <= 3
<=> the images of the other sublines in PG(V/l_i) are pairwise disjoint); survivors are tested from the definition.
Also (flag 'three'): counts the systems with the first three blocks only, as a sanity check of the machinery."""
import sys, itertools, time
from srk import Ctx

def main(p, e, mode="full"):
    C = Ctx(p, e, 2)
    F, Q, q, Fq = C.F, C.Q, C.q, C.Fq
    pts = [(1, t) for t in range(Q)] + [(0, 1)]
    idx = {P: i for i, P in enumerate(pts)}
    def norm_pt(v):
        return (1, F.div(v[1], v[0])) if v[0] else (0, 1)
    sub = {}
    for i, j in itertools.combinations(range(Q + 1), 2):
        u, v = pts[i], pts[j]
        for c in range(1, Q):
            v2 = (F.mul(c, v[0]), F.mul(c, v[1]))
            mask = 0
            for a in Fq:
                for b in Fq:
                    if a or b:
                        w = (F.add(F.mul(a, u[0]), F.mul(b, v2[0])), F.add(F.mul(a, u[1]), F.mul(b, v2[1])))
                        mask |= 1 << idx[norm_pt(w)]
            if mask not in sub:
                sub[mask] = (u, v2)
    masks = sorted(sub)
    plist = {mk: [i for i in range(Q + 1) if mk >> i & 1] for mk in masks}
    print("q =", q, "Baer sublines:", len(masks), flush=True)
    std = sum(1 << idx[(1, a)] for a in Fq) | 1 << idx[(0, 1)]
    def mat_perm(a, b, c, d):
        return bytes(idx[norm_pt((F.add(F.mul(a, x), F.mul(b, y)), F.add(F.mul(c, x), F.mul(d, y))))] for (x, y) in pts)
    def img(perm, mask):
        r = 0
        for i in plist[mask]:
            r |= 1 << perm[i]
        return r
    stab = [mat_perm(a, b, c, d) for a, b, c, d in itertools.product(Fq, repeat=4) if F.sub(F.mul(a, d), F.mul(b, c))]
    frob = bytes(idx[norm_pt((x, F.pow(y, C.p)))] for (x, y) in pts)
    disj1 = [mk for mk in masks if mk & std == 0]
    reps, seen = [], set()
    for mk in disj1:
        if mk in seen:
            continue
        reps.append(mk)
        orb, stack = {mk}, [mk]
        while stack:
            x = stack.pop()
            for pm in stab + [frob]:
                y = img(pm, x)
                if y not in orb:
                    orb.add(y); stack.append(y)
        seen |= orb
    print("sublines disjoint from S_1:", len(disj1), " orbit reps for S_3:", len(reps), flush=True)
    def lift(mask, fun):
        u, v = sub[mask]
        return [fun(u), fun(v)]
    def app(M, x):
        a, b, c, d = M
        return (F.add(F.mul(a, x[0]), F.mul(b, x[1])), F.add(F.mul(c, x[0]), F.mul(d, x[1])))
    if mode == "three":
        n3 = ok3 = 0
        for S3 in reps:
            for S2 in masks:
                if S2 & std or S2 & S3:
                    continue
                n3 += 1
                blocks = [lift(std, lambda x: (x[0], x[1], 0, 0)), lift(S2, lambda x: (0, 0, x[0], x[1])),
                          lift(S3, lambda x: (x[0], x[1], x[0], x[1]))]
                ok3 += C.is_msrd(blocks, 4)
        print("three blocks: pairwise-disjoint triples (S_1 std, S_3 rep):", n3, " MSRD by definition:", ok3)
        return
    t0 = time.time()
    Ms = []
    for a, b, c, d in itertools.product(range(Q), repeat=4):
        if F.sub(F.mul(a, d), F.mul(b, c)) == 0:
            continue
        a1, d1 = F.sub(a, 1), F.sub(d, 1)
        if F.sub(F.mul(a1, d1), F.mul(b, c)) == 0:
            continue
        Ms.append(((a, b, c, d), mat_perm(a, b, c, d), mat_perm(a1, b, c, d1)))
    print("matrices:", len(Ms), "time %.0fs" % (time.time() - t0), flush=True)
    total_cand = 0
    nsol = 0
    examples = []
    for S3 in reps:
        S2s = [mk for mk in masks if mk & std == 0 and mk & S3 == 0]
        Sj = [mk for mk in disj1 if mk & S3 == 0]
        # per M: images
        pre = []
        for (M, pM, pM1) in Ms:
            MS1 = img(pM, std)
            M1S3 = img(pM1, S3)
            if MS1 & M1S3:
                continue
            lst = []
            for S in Sj:
                MS = img(pM, S)
                if MS & S3:
                    continue
                M1S = img(pM1, S)
                if M1S & std:
                    continue
                lst.append((S, MS, M1S))
            if lst:
                pre.append((M, MS1, M1S3, lst))
        print(" S3 rep: matrices surviving S_2-free conditions:", len(pre), "time %.0fs" % (time.time() - t0), flush=True)
        for S2 in S2s:
            cand = []
            for (M, MS1, M1S3, lst) in pre:
                if S2 & MS1 or S2 & M1S3:
                    continue
                for (S, MS, M1S) in lst:
                    if S2 & MS or S2 & M1S:
                        continue
                    cand.append((S, M, MS, M1S, MS1, M1S3))
            total_cand += len(cand)
            # choose q-3 pairwise compatible candidates
            def compat(c1, c2):
                (S, M, MS, M1S, MS1, M1S3), (S_, M_, MS_, M1S_, MS1_, M1S3_) = c1, c2
                if S & S_ or MS & MS_ or M1S & M1S_:
                    return False
                D = tuple(F.sub(x, y) for x, y in zip(M_, M))
                if F.sub(F.mul(D[0], D[3]), F.mul(D[1], D[2])) == 0:
                    return False
                pD = mat_perm(*D)
                DS_ = img(pD, S_)          # (M'-M) S'  seen from l_j
                if DS_ & MS1 or DS_ & S2 or DS_ & M1S3:
                    return False
                DS = img(pD, S)            # (M-M') S   seen from l_j'
                if DS & MS1_ or DS & S2 or DS & M1S3_:
                    return False
                return True
            need = q - 3
            def rec(chosen, start):
                nonlocal nsol
                if len(chosen) == need:
                    blocks = [lift(std, lambda x: (x[0], x[1], 0, 0)), lift(S2, lambda x: (0, 0, x[0], x[1])),
                              lift(S3, lambda x: (x[0], x[1], x[0], x[1]))]
                    for c in chosen:
                        blocks.append(lift(c[0], lambda x, M=c[1]: (x[0], x[1]) + app(M, x)))
                    if C.is_msrd(blocks, 4):
                        nsol += 1
                        if len(examples) < 3:
                            examples.append((S2, S3, [(c[0], c[1]) for c in chosen]))
                    return
                for i in range(start, len(cand)):
                    if all(compat(c, cand[i]) for c in chosen):
                        rec(chosen + [cand[i]], i + 1)
            rec([], 0)
            print("   S2 done: candidates (S_j, M_j):", len(cand), " solutions so far:", nsol, "time %.0fs" % (time.time() - t0), flush=True)
    print("RESULT q=%d: single-block candidates in total %d; MSRD systems with q blocks (definition): %d" % (q, total_cand, nsol))
    for ex in examples:
        print("  example:", ex)

if __name__ == "__main__":
    main(int(sys.argv[1]), int(sys.argv[2]), sys.argv[3] if len(sys.argv) > 3 else "full")
