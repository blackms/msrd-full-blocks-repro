"""Independent re-implementation of main/c6_pure_dim3.py: q-1 blocks of rank 2 in dimension 3 over F_{q^2}, no points
(q = 3, 4), from the definition on Baer sublines.

A block of rank 2 in an MSRD system of dimension 3 is U = <u,v>_{F_q}, u, v F-independent; its weight on a line H is
2 if H = <u,v>_F, 1 if H meets the Baer subline L_U in a point, 0 otherwise - so the system is determined, as far as
the MSRD property goes, by the Baer sublines.  B_1 := PG(1,q) on the line y_3 = 0 is fixed (PGL(3,Q) is transitive on
Baer sublines); ALL sublines B compatible with B_1 are listed, and all (q-1)-sets {B_1, B_2, ...} that are MSRD.
No further symmetry reduction.  Reported: number of compatible sublines, number of systems through B_1, distribution
of the number of completions per B_2, concurrency of the q-1 lines, extendability by points (definition level)."""
import itertools, sys, time
import numpy as np
from core import Ctx


def run(q):
    t0 = time.time()
    ctx = Ctx(q, 2)
    F, Q = ctx.F, ctx.Q
    reps = ctx.proj_reps(3)                 # points = lines (dual) representatives
    npt = len(reps)
    code = reps[:, 0] * Q * Q + reps[:, 1] * Q + reps[:, 2]
    lut = np.full(Q ** 3, -1, dtype=np.int64)
    lut[code] = np.arange(npt)

    def pid(v):
        # normalise v (python list) and return point index
        for x in v:
            if x:
                iv = F.inv(x)
                break
        w = [F.mul(iv, x) for x in v]
        return int(lut[w[0] * Q * Q + w[1] * Q + w[2]])

    # incidence point-line: Inc[p, h] = (reps[p] . reps[h] == 0)
    acc = np.zeros((npt, npt), dtype=np.int64)
    for j in range(3):
        acc = F.addt[acc, F.mult[reps[:, j][:, None], reps[:, j][None, :]]]
    Inc = (acc == 0)
    # all Baer sublines: frozenset of q+1 point indices
    Fq = ctx.Fq
    sub = set()
    allvec = [list(v) for v in itertools.product(range(Q), repeat=3) if any(v)]
    for p in range(npt):
        u = reps[p].tolist()
        for v in allvec:
            # v independent of u over F
            if pid(v) == p:
                continue
            pts = []
            for a, b in itertools.product(Fq, repeat=2):
                if a == 0 and b == 0:
                    continue
                if a != 0 and a != 1 and True:
                    pass
                w = [F.add(F.mul(a, x), F.mul(b, y)) for x, y in zip(u, v)]
                pts.append(pid(w))
            sub.add(frozenset(pts))
    sub = sorted(sub, key=sorted)
    assert all(len(s) == q + 1 for s in sub)
    print(f"q={q}: Baer sublines of PG(2,{Q}): {len(sub)} (expected {(Q*Q+Q+1)*q*(q*q+1)})  [{time.time()-t0:.1f}s]", flush=True)
    # weight vectors
    W = np.zeros((len(sub), npt), dtype=np.uint8)
    lineof = np.zeros(len(sub), dtype=np.int64)
    for i, s in enumerate(sub):
        pts = sorted(s)
        cntv = Inc[pts].sum(axis=0)          # number of points of B on each line
        full = np.nonzero(cntv == q + 1)[0]
        assert len(full) == 1 and set(np.unique(cntv).tolist()) <= {0, 1, q + 1}
        W[i] = np.minimum(cntv, 2)
        lineof[i] = full[0]
    B1 = frozenset(pid([a, b, 0]) for a, b in itertools.product(Fq, repeat=2) if (a, b) != (0, 0))
    i1 = sub.index(B1)
    comp = np.nonzero(((W + W[i1][None, :]) <= 2).all(axis=1))[0]
    comp = comp[comp != i1]
    print(f"   sublines compatible with B_1: {len(comp)}", flush=True)
    Wc = W[comp] + W[i1][None, :]
    nb = q - 1
    systems = []
    if nb == 2:
        systems = [(int(c),) for c in comp]
    elif nb == 3:
        for a in range(len(comp)):
            ok = ((Wc[a][None, :] + W[comp[a + 1:]]) <= 2).all(axis=1)
            for b in np.nonzero(ok)[0]:
                systems.append((int(comp[a]), int(comp[a + 1 + b])))
    print(f"   MSRD systems of {nb} sublines containing B_1: {len(systems)}  [{time.time()-t0:.1f}s]", flush=True)
    # completions per B_2
    if nb == 3:
        per = {}
        for a, b in systems:
            per[a] = per.get(a, 0) + 1
            per[b] = per.get(b, 0) + 1
        dist = {}
        for v in per.values():
            dist[v] = dist.get(v, 0) + 1
        print(f"   number of completions B_3 per compatible B_2 (value -> #B_2): {dist}; B_2 with no completion: {len(comp)-len(per)}")
    # concurrency and extendability
    conc = {True: 0, False: 0}
    ext = {}
    percomp = {}
    for sysm in systems:
        idx = (i1,) + sysm
        lines = [reps[lineof[i]].tolist() for i in idx]   # dual coordinates of the q-1 lines
        # concurrent <=> the dual vectors span a space of dimension <= 2 <=> some point lies on all lines
        common = Inc[:, [lineof[i] for i in idx]].all(axis=1).sum()
        c = bool(common >= 1)
        conc[c] += 1
        tot = W[list(idx)].sum(axis=0)
        # a point P can be added iff every line through P has weight <= 1
        okp = ~(Inc[:, tot >= 2].any(axis=1))
        okpts = np.nonzero(okp)[0]
        # two points P, P' can be added iff both ok and the line PP' has weight 0
        pairs = 0
        zero_lines = np.nonzero(tot == 0)[0]
        if len(okpts) >= 2:
            sub_inc = Inc[np.ix_(okpts, zero_lines)]
            # number of pairs of ok points on a common zero line
            k = sub_inc.sum(axis=0)
            pairs = int((k * (k - 1) // 2).sum())
        key = (c, len(okpts), pairs > 0)
        ext[key] = ext.get(key, 0) + 1
        if nb == 3:
            percomp.setdefault(sysm[0], []).append(key)
            percomp.setdefault(sysm[1], []).append(key)
    print(f"   lines concurrent: {conc[True]}, not concurrent: {conc[False]}")
    print(f"   (concurrent, #points that can be added, two points can be added) -> #systems: {ext}")
    if nb == 3:
        prof = {}
        for a, lst in percomp.items():
            k = (sum(1 for x in lst if x[0]), sum(1 for x in lst if not x[0]))
            prof[k] = prof.get(k, 0) + 1
        print(f"   per B_2: (concurrent completions, non-concurrent completions) -> #B_2: {prof}")
    print(f"   [{time.time()-t0:.1f}s]", flush=True)


if __name__ == "__main__":
    for q in [int(a) for a in sys.argv[1:]]:
        run(q)
