"""Independent re-implementation of the classification cells of main/c2_dim3_ext.py (profile (m^{q-1},1,1), dimension 3).

Enumeration: dim3.search (lemma-free two-dimensional partitions; exhaustive second column; exact kernel test), i.e.
all MSRD systems (U_n = {(A_n x^{q^{s_n}}, B_n x^{q^{t_n}}, x)}, <e_1>, <e_2>) with ghost point e_3, first column
A_n = fixed representative of its norm class (block scalars).  Dividing by Q-1 (scaling of y_2) gives the
'normal forms' of the table of profiles in dimension 3.

Types (tests invariant under block scalars and diagonal maps):
  LRS : s_n = s, t_n = t constant, s + t = 0 mod m, A_n^{q^t} B_n constant            (doubly extended LRS, sigma = q^t)
  TM  : s, t constant and [t = 2s, B_n / A_n^{1+q^s} constant] or [s = 2t, A_n / B_n^{1+q^t} constant]
        (triply extended LRS with the point 0 or infinity removed)
The tests are validated against systems built from the definitions (LRS blocks {(y, a y^sigma, a^{1+sigma} y^{sigma^2})}
with points e_1,e_3 / e_1,e_2 / e_2,e_3, moved to the normal form by an explicit change of coordinates).
Also: extendability by a third point (definition level), and for (3,2) by merging the two points into a rank-2 block."""
import itertools, math, sys, time
import numpy as np
from core import Ctx, partitions_dim2, monomial_form, block_vectors_full, block_vectors_span, is_msrd, hyperplane_weights
from dim3 import search, system_blocks, third_points, first_column_reps


def block_data(ctx, Ft, Gt):
    out = []
    for cf, cg in zip(Ft, Gt):
        s, A = monomial_form(ctx, cf)
        t, B = monomial_form(ctx, cg)
        out.append((s, A, t, B))
    return out


def is_lrs(ctx, data):
    F, q, m = ctx.F, ctx.q, ctx.m
    S = {d[0] for d in data}
    T = {d[2] for d in data}
    if len(S) != 1 or len(T) != 1:
        return False
    s, t = S.pop(), T.pop()
    if (s + t) % m:
        return False
    return len({F.mul(F.pw(A, q ** t), B) for (_, A, _, B) in data}) == 1


def is_tm(ctx, data):
    F, q, m = ctx.F, ctx.q, ctx.m
    S = {d[0] for d in data}
    T = {d[2] for d in data}
    if len(S) != 1 or len(T) != 1:
        return False
    s, t = S.pop(), T.pop()
    ok = False
    if (t - 2 * s) % m == 0:
        ok |= len({F.mul(B, F.inv(F.pw(A, 1 + q ** s))) for (_, A, _, B) in data}) == 1
    if (s - 2 * t) % m == 0:
        ok |= len({F.mul(A, F.inv(F.pw(B, 1 + q ** t))) for (_, A, _, B) in data}) == 1
    return ok


def normal_form_of_explicit(ctx, blocks_fn, reps_by_norm):
    """blocks_fn: list of (value-table col1, col2, col3) with col3 a bijection (third coordinate);
    returns the normalised (Ftuple, Gtuple) keyed by norm class, i.e. reparametrise by the third coordinate and
    apply the block scalar that moves the first coefficient to the representative."""
    F, q, m, Q = ctx.F, ctx.q, ctx.m, ctx.Q
    res = {}
    for c1, c2, c3 in blocks_fn:
        inv3 = np.zeros(Q, dtype=np.int64)
        inv3[c3] = np.arange(Q)
        f = c1[inv3]
        g = c2[inv3]          # block = {(f(y), g(y), y)}
        cf = coeffs_of(ctx, f)
        cg = coeffs_of(ctx, g)
        s, A = monomial_form(ctx, cf)
        t, B = monomial_form(ctx, cg)
        n = int(ctx.norm[A])
        rep = reps_by_norm[(n, s)]
        # block scalar mu with A mu^{1-q^s} = rep
        target = F.mul(rep, F.inv(A))
        mu = next(x for x in range(1, Q) if F.mul(x, F.inv(F.pw(x, q ** s))) == target)
        B2 = F.mul(B, F.mul(mu, F.inv(F.pw(mu, q ** t))))
        res[n] = (s, rep, t, B2)
    return res


def coeffs_of(ctx, tab):
    """q-polynomial coefficients of an F_q-linear map given by its value table (brute force over monomials via
    solving with the Moore matrix of a basis is overkill; here: detect a monomial delta x^{q^s})"""
    F, q, m, Q = ctx.F, ctx.q, ctx.m, ctx.Q
    for s in range(m):
        d = F.mul(int(tab[1]), 1)  # f(1) = delta
        if (F.mult[d][ctx.frob[s]] == tab).all():
            c = [0] * m
            c[s] = d
            return tuple(c)
    raise ValueError("not a monomial")


def run(q, m, do_merge=False):
    t0 = time.time()
    ctx = Ctx(q, m)
    F, Q = ctx.F, ctx.Q
    P0, covers, bymask = partitions_dim2(ctx, verbose=False)
    res = search(ctx, P0, 'points', verbose=False)
    reps = first_column_reps(ctx, P0)
    reps_by_norm = {}
    for key, orbit in reps.items():
        for cf in orbit[0]:
            s, A = monomial_form(ctx, cf)
            reps_by_norm[(int(ctx.norm[A]), s)] = A
    cnt = {'LRS': 0, 'TM': 0, 'LRS&TM': 0, 'other': 0}
    ext3 = {'LRS': 0, 'TM': 0, 'LRS&TM': 0, 'other': 0}
    nonconst = 0
    index = {}
    others = []
    for key, Ft, Gt, osz in res:
        data = block_data(ctx, Ft, Gt)
        if len({d[0] for d in data}) > 1 or len({d[2] for d in data}) > 1:
            nonconst += 1
        l, t = is_lrs(ctx, data), is_tm(ctx, data)
        typ = 'LRS&TM' if (l and t) else 'LRS' if l else 'TM' if t else 'other'
        cnt[typ] += 1
        if typ == 'other':
            others.append((Ft, Gt))
        index[tuple(sorted((int(ctx.norm[A]), s, A, tt, B) for (s, A, tt, B) in data))] = typ
        if third_points(ctx, Ft, Gt):
            ext3[typ] += 1
    div = Q - 1
    print(f"(q,m)=({q},{m}): normalised systems {len(res)} = {len(res)//div} x (Q-1)  -> round-2 'normal forms': "
          f"LRS {cnt['LRS']/div:g}, TM-only {cnt['TM']/div:g}, LRS&TM {cnt['LRS&TM']/div:g}, other {cnt['other']/div:g}; "
          f"systems with non-constant s_n or t_n: {nonconst}; extendable by a third point: "
          f"{ {k: v/div for k, v in ext3.items() if v} }", flush=True)
    # validation of the tests against explicit constructions
    norm_reps = {}
    for a in range(1, Q):
        norm_reps.setdefault(int(ctx.norm[a]), a)
    val = {}
    for s0 in [s for s in range(1, m) if math.gcd(s, m) == 1]:
        sig = ctx.frob[s0]
        sig2 = ctx.frob[(2 * s0) % m]
        cols = []
        for c, a in sorted(norm_reps.items()):
            x = np.arange(Q)
            c1 = x
            c2 = F.mult[a][sig]
            c3 = F.mult[F.mul(a, F.pw(a, q ** s0))][sig2]
            cols.append((c1, c2, c3))
        # doubly extended LRS: points e_1, e_3 -> coordinates (y1, y3 | y2)
        for name, order in (('LRS(points 0,inf)', (0, 2, 1)), ('TM(point inf removed)', (0, 1, 2)), ('TM(point 0 removed)', (1, 2, 0))):
            if m == 2 and name.startswith('TM'):
                continue  # third coordinate x^{sigma^2} = x: handled by LRS only
            try:
                nf = normal_form_of_explicit(ctx, [(c[order[0]], c[order[1]], c[order[2]]) for c in cols], reps_by_norm)
            except (ValueError, KeyError, StopIteration):
                val[(name, s0)] = 'not of normal form (not MSRD with these two points)'
                continue
            keyt = tuple(sorted((n, s, A, t, B) for n, (s, A, t, B) in nf.items()))
            val[(name, s0)] = index.get(keyt, 'NOT among the MSRD systems')
    print("   explicit constructions -> type found in the enumeration:", val)
    if do_merge:
        # merge the two points into a rank-2 block <e_1, c e_2>_{F_q}
        mergeable = {'LRS': 0, 'other': 0}
        for key, Ft, Gt, osz in res:
            data = block_data(ctx, Ft, Gt)
            typ = 'LRS' if is_lrs(ctx, data) else 'other'
            okc = []
            for c in range(1, Q):
                blocks = [block_vectors_full(ctx, [ctx.table(cf), ctx.table(cg)]) for cf, cg in zip(Ft, Gt)]
                blocks.append(block_vectors_span(ctx, [[1, 0, 0], [0, c, 0]]))
                if is_msrd(ctx, blocks, 3):
                    okc.append(c)
            if okc:
                mergeable[typ] += 1
        print(f"   merging the two points into <e_1, c e_2>_Fq gives an MSRD (2,2,2)-type system for some c: {mergeable} of {cnt}")
    print(f"   [{time.time()-t0:.1f}s]", flush=True)
    return others


if __name__ == "__main__":
    for q, m in [(2, 2), (3, 2), (4, 2), (5, 2), (2, 3), (3, 3), (2, 4), (2, 5), (4, 3)]:
        run(q, m, do_merge=(q, m) == (3, 2))
