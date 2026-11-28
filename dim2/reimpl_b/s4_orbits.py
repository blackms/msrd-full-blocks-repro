"""S4: equivalence classes of the 2-dimensional systems (m^{q-1},1,1) at definition level (own code).

Systems: {U_{delta_c, s_c}}_{c in F_q^*} + <e_1>, <e_2>, U_{delta,s} = {(delta x^{q^s}, x)}, N(delta_c) = c, gcd(s_c, m) = 1.
Equivalence of arXiv:2112.04989 (Def. 'equiv_systems'): phi in GL(2,Q), a scalar per block, a permutation of blocks.
Equivalences between such systems preserve {<e_1>,<e_2>}: phi is monomial.  Generators applied to the actual vector
sets: diag(g,1), diag(1,g), swap, and multiplication of one block by g (g primitive).  Orbits by union-find.
Compared with the Burnside count of phase 1 and with the number of constant-s (LRS) classes."""
import itertools, math, sys, time
import numpy as np
from core import Ctx


def burnside(q, m):
    n = q - 1
    phi = sum(1 for s in range(1, m + 1) if math.gcd(s, m) == 1)
    if m == 2:
        return 1
    tot = sum(sum(1 for x in range(1, d + 1) if math.gcd(x, d) == 1) * phi ** (n // d) for d in range(1, n + 1) if n % d == 0)
    if n % 2 == 0:
        tot += (n // 2) * phi ** (n // 2)
    assert tot % (2 * n) == 0
    return tot // (2 * n)


def run(q, m):
    t0 = time.time()
    ctx = Ctx(q, m)
    F, Q = ctx.F, ctx.Q
    units = [s for s in range(1, m) if math.gcd(s, m) == 1]
    g = int(F.exp[1])
    subs = {}   # frozenset of vectors -> id
    params = []
    vecs = []
    for s in units:
        for d in range(1, Q):
            V = frozenset(zip(F.mult[d][ctx.frob[s]].tolist(), range(Q)))
            subs[V] = len(params)
            params.append((d, s))
            vecs.append(V)

    def image(V, fn):
        W = frozenset(fn(v) for v in V)
        return subs[W]   # KeyError if the image is not of the normal form

    gens = {
        'diag(g,1)': lambda v: (F.mul(g, v[0]), v[1]),
        'diag(1,g)': lambda v: (v[0], F.mul(g, v[1])),
        'swap': lambda v: (v[1], v[0]),
        'scalar g': lambda v: (F.mul(g, v[0]), F.mul(g, v[1])),
    }
    perm = {name: [image(V, fn) for V in vecs] for name, fn in gens.items()}
    norm = [int(ctx.norm[d]) for d, s in params]
    byclass = {}
    for i, c in enumerate(norm):
        byclass.setdefault(c, []).append(i)
    classes = sorted(byclass)
    systems = {}
    lst = []
    for combo in itertools.product(*[byclass[c] for c in classes]):
        key = tuple(sorted(combo))
        systems[key] = len(lst)
        lst.append(key)
    parent = list(range(len(lst)))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        a, b = find(a), find(b)
        if a != b:
            parent[a] = b

    for idx, key in enumerate(lst):
        for name in ('diag(g,1)', 'diag(1,g)', 'swap'):
            img = tuple(sorted(perm[name][i] for i in key))
            union(idx, systems[img])
        for j in range(len(key)):
            img = tuple(sorted(perm['scalar g'][i] if jj == j else i for jj, i in enumerate(key)))
            union(idx, systems[img])
    roots = {}
    for idx, key in enumerate(lst):
        r = find(idx)
        const = len({params[i][1] for i in key}) == 1
        roots.setdefault(r, set()).add(const)
    ncl = len(roots)
    mixed = sum(1 for v in roots.values() if len(v) > 1)
    lrs = sum(1 for v in roots.values() if True in v)
    print(f"(q,m)=({q},{m}): systems {len(lst)}, classes {ncl} (Burnside formula {burnside(q,m)}), LRS classes (s constant) {lrs}, "
          f"non-LRS classes {ncl-lrs}, classes mixing constant and non-constant s: {mixed}   [{time.time()-t0:.1f}s]", flush=True)


if __name__ == "__main__":
    for q, m in [(2, 2), (2, 3), (2, 4), (2, 5), (2, 7), (3, 2), (3, 3), (3, 4), (3, 5), (4, 2), (4, 3), (5, 2), (4, 4), (7, 2)]:
        run(q, m)
    print("Burnside values (q,m): ", {(q, m): burnside(q, m) for q in (2, 3, 4, 5, 7, 8, 9) for m in (2, 3, 4, 5, 6, 7)})
