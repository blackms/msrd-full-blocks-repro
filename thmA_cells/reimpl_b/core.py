"""Core tools (own code): generic definition-level MSRD check; lemma-free enumeration of the two-dimensional
partitions used as building blocks of the searches.

Conventions. F = GF(q^m). A full block avoiding the point <e_1> in dimension 2 is U_f = {(f(x), x)}, f an F_q-linear
map F -> F, f(x) = sum_h c_h x^{q^h}, stored as the tuple (c_0, ..., c_{m-1}) and/or its value table.
D_f = { f(x)/x : x != 0 } (the affine coordinates z of the points <(z,1)> of the linear set); U_f scattered iff
|D_f| = (Q-1)/(q-1).
"""
import itertools
import numpy as np
from gf import GF, ilog


class Ctx:
    def __init__(self, q, m):
        self.q, self.m = q, m
        self.Q = q ** m
        self.F = F = GF(self.Q)
        self.nz = np.arange(1, self.Q)
        self.frob = [F.pw_table(q ** h) for h in range(m)]
        self.Fq = F.subfield(q)
        self.norm = F.norm_table(q)
        self.theta = (self.Q - 1) // (q - 1)
        # projective representatives of F^3 \ 0 and F^k generally are generated on demand

    def table(self, coeffs):
        """value table of sum_h c_h x^{q^h}"""
        F = self.F
        t = np.zeros(self.Q, dtype=np.int64)
        for h, c in enumerate(coeffs):
            if c:
                t = F.addt[t, F.mult[c][self.frob[h]]]
        return t

    def dset(self, tab):
        """sorted distinct values of f(x)/x, x != 0, with multiplicities"""
        F = self.F
        r = F.mult[tab[self.nz], F.invt[self.nz]]
        return np.bincount(r, minlength=self.Q)

    def proj_reps(self, k):
        """all a in F^k \\ 0 with first non-zero coordinate 1"""
        Q = self.Q
        out = []
        for lead in range(k):
            for tail in itertools.product(range(Q), repeat=k - lead - 1):
                out.append((0,) * lead + (1,) + tail)
        return np.array(out, dtype=np.int64)


def block_vectors_full(ctx, tabs):
    """all vectors of U = {(f_1(x),...,f_{k-1}(x), x)}: array Q x k"""
    Q = ctx.Q
    cols = [np.asarray(t) for t in tabs] + [np.arange(Q)]
    return np.stack(cols, axis=1)


def block_vectors_span(ctx, basis):
    """all vectors of the F_q-span of the given basis vectors (lists of field elements): array q^n x k"""
    F = ctx.F
    k = len(basis[0])
    vecs = np.zeros((1, k), dtype=np.int64)
    for b in basis:
        b = np.array(b, dtype=np.int64)
        new = []
        for lam in ctx.Fq:
            new.append(F.addt[vecs, F.mult[lam][b][None, :]])
        vecs = np.concatenate(new, axis=0)
    # independence check
    assert len({tuple(v) for v in vecs.tolist()}) == ctx.q ** len(basis), "basis not F_q-independent"
    return vecs


def hyperplane_weights(ctx, blocks, k, reps=None):
    """blocks: list of arrays (|U_i| x k) of ALL vectors of U_i. Returns (reps, W) with W[a, i] = dim_{F_q}(U_i cap a^perp)."""
    F = ctx.F
    if reps is None:
        reps = ctx.proj_reps(k)
    W = np.zeros((len(reps), len(blocks)), dtype=np.int64)
    logq = {ctx.q ** d: d for d in range(0, 40)}
    for i, U in enumerate(blocks):
        # dot products a.u for all a, u
        acc = np.zeros((len(reps), len(U)), dtype=np.int64)
        for j in range(k):
            acc = F.addt[acc, F.mult[reps[:, j][:, None], U[:, j][None, :]]]
        zeros = (acc == 0).sum(axis=1)
        W[:, i] = np.array([logq[int(z)] for z in zeros])
    return reps, W


def is_msrd(ctx, blocks, k, return_weights=False):
    reps, W = hyperplane_weights(ctx, blocks, k)
    tot = W.sum(axis=1)
    ok = bool(tot.max() <= k - 1)
    # spanning: no hyperplane contains everything  (weight = N would be > k-1 anyway when N >= k)
    if return_weights:
        return ok, reps, W
    return ok


# ---------------------------------------------------------------------------------------------------------------
# lemma-free enumeration of two-dimensional systems: q-1 full blocks U_{f_i} (all avoiding <e_1>), pairwise
# disjoint and scattered.  Returned normalised by the translation (y1 -> y1 + z y2): the unique uncovered affine
# point is z = 0.  P0 = list of tuples (unordered, sorted) of coefficient tuples.
# ---------------------------------------------------------------------------------------------------------------

def scattered_family(ctx):
    """all f with c_0 = 0 that are scattered; returns list of (coeffs, mask) where mask = python int bitset of D_f"""
    q, m, Q, F = ctx.q, ctx.m, ctx.Q, ctx.F
    out = []
    for tail in itertools.product(range(Q), repeat=m - 1):
        coeffs = (0,) + tail
        tab = ctx.table(coeffs)
        cnt = ctx.dset(tab)
        vals = np.nonzero(cnt)[0]
        if len(vals) == ctx.theta and (cnt[vals] == q - 1).all():
            mask = 0
            for v in vals.tolist():
                mask |= 1 << v
            out.append((coeffs, mask))
    return out


def partitions_dim2(ctx, verbose=True):
    """All unordered (q-1)-sets {f_i} of scattered maps with D_{f_i} pairwise disjoint and union = F \\ {0}."""
    q, m, Q, F = ctx.q, ctx.m, ctx.Q, ctx.F
    fam0 = scattered_family(ctx)
    if verbose:
        print(f"  scattered f with c_0 = 0: {len(fam0)} of {Q ** (m - 1)}", flush=True)
    # all translates f + z x with 0 not in D_f + z; group by mask
    bymask = {}
    for coeffs, mask in fam0:
        vals = [v for v in range(Q) if (mask >> v) & 1]
        for z in range(Q):
            tv = [int(F.addt[v, z]) for v in vals]
            if 0 in tv:
                continue
            mk = 0
            for v in tv:
                mk |= 1 << v
            bymask.setdefault(mk, []).append((z,) + coeffs[1:])
    masks = list(bymask.keys())
    if verbose:
        print(f"  distinct point sets D (translates, avoiding 0): {len(masks)}; maps: {sum(len(v) for v in bymask.values())}",
              flush=True)
    full = (1 << Q) - 2  # all non-zero points
    # exact cover by q-1 masks: DFS on lowest uncovered element
    containing = {}
    for mk in masks:
        v = mk
        e = 0
        while v:
            if v & 1:
                containing.setdefault(e, []).append(mk)
            v >>= 1
            e += 1
    covers = []
    use_np = Q <= 64
    if use_np:
        arr = {e: np.array(v, dtype=np.uint64) for e, v in containing.items()}
        allm = np.array(sorted(masks), dtype=np.uint64)

    def dfs(cov, chosen):
        remaining = q - 1 - len(chosen)
        rest = full & ~cov
        if remaining == 0:
            if cov == full:
                covers.append(tuple(sorted(chosen)))
            return
        if remaining == 1:
            if rest in bymask:
                covers.append(tuple(sorted(chosen + [rest])))
            return
        e = (rest & -rest).bit_length() - 1
        if remaining == 2 and use_np:
            cand = arr.get(e)
            if cand is None:
                return
            sel = cand[(cand & np.uint64(cov)) == 0]
            thirds = np.uint64(rest) ^ sel
            ok = np.isin(thirds, allm)
            for a, b in zip(sel[ok].tolist(), thirds[ok].tolist()):
                covers.append(tuple(sorted(chosen + [int(a), int(b)])))
            return
        for mk in containing.get(e, []):
            if mk & cov == 0:
                dfs(cov | mk, chosen + [mk])

    dfs(0, [])
    covers = sorted(set(covers))
    if verbose:
        print(f"  exact covers of F^* by q-1 scattered sets: {len(covers)}", flush=True)
    P0 = []
    for cov in covers:
        for combo in itertools.product(*[bymask[mk] for mk in cov]):
            P0.append(tuple(combo))
    return P0, covers, bymask


def monomial_form(ctx, coeffs):
    """if f = delta x^{q^s} return (s, delta) else None"""
    nzc = [(h, c) for h, c in enumerate(coeffs) if c]
    if len(nzc) == 1:
        return nzc[0]
    return None
