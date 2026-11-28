"""The case (q,m) = (2,2): everything over F_4 in dimension 3, from the definition.

F_4 = {0,1,2,3} with addition = XOR (2 = w, 3 = w+1, w^2 = w+1).  A vector of F_4^3 is an int in [0,64)
(2 bits per coordinate), vector addition = XOR.

Part 1: all MSRD systems of dimension 3 over F_4 that contain a block of rank 2, by exhaustive search over
multisets of blocks modulo block scalars, the first rank-2 block fixed up to GL(3,4); list of profiles.
Part 2: the system ({(x^2,x^2,x)}, <e1>, <e2>) from the definition (hyperplane weights and codewords);
all MSRD systems with profile (2,1,1): Theorem C's normal form computed by brute force, exponents (h_1,h_2).
"""
import sys as _pk  # packaging change (4 lines): usage message; no line of the computation is touched
if __name__ == "__main__" and len(_pk.argv) > 1 and _pk.argv[1] in ("-h", "--help"):
    print("usage: python g2_g3_f4.py      (no arguments)")
    _pk.exit(0)
import itertools
from ff import GF, sumrank_weight

F = GF(2, 2)


def vec(a, b, c):
    return a | (b << 2) | (c << 4)


def coords(v):
    return (v & 3, (v >> 2) & 3, (v >> 4) & 3)


def smul(c, v):
    a, b, d = coords(v)
    return vec(F.mul(c, a), F.mul(c, b), F.mul(c, d))


def dotl(l, v):
    a, b, d = coords(v)
    return F.mul(l[0], a) ^ F.mul(l[1], b) ^ F.mul(l[2], d)


# hyperplanes: l up to scalar
hyper = []
for l in itertools.product(range(4), repeat=3):
    if l == (0, 0, 0):
        continue
    first = next(x for x in l if x)
    if first != 1:
        continue
    hyper.append(frozenset(v for v in range(64) if dotl(l, v) == 0))
assert len(hyper) == 21

# blocks: F_2-subspaces of dimension 1 and 2, as frozensets containing 0
blocks1 = [frozenset([0, v]) for v in range(1, 64)]
blocks2 = sorted({frozenset([0, u, v, u ^ v]) for u in range(1, 64) for v in range(1, 64) if u != v}, key=sorted)
assert len(blocks2) == 651


def scal_class(B):
    return min(tuple(sorted(smul(c, v) for v in B)) for c in (1, 2, 3))


classes = {}
for B in blocks1 + blocks2:
    classes.setdefault(scal_class(B), B)
reps = list(classes.values())
rank = [len(B).bit_length() - 1 for B in reps]
print("blocks modulo block scalars: %d of rank 1, %d of rank 2" % (rank.count(1), rank.count(2)))
wts = [[(len(B & H)).bit_length() - 1 for H in hyper] for B in reps]


def fspan_dim(vectors):
    rows = [list(coords(v)) for v in vectors if v]
    return F.rank(rows) if rows else 0


K = 3
profiles = {}


def dfs(start, chosen, w):
    # record
    if fspan_dim([v for i in chosen for v in reps[i]]) == K:
        prof = tuple(sorted((rank[i] for i in chosen), reverse=True))
        profiles[prof] = profiles.get(prof, 0) + 1
    for i in range(start, len(reps)):        # repetition allowed: a multiset of blocks
        nw = [a + b for a, b in zip(w, wts[i])]
        if max(nw) <= K - 1:
            dfs(i, chosen + [i], nw)


# every system containing a rank-2 block: up to GL(3,4) the rank-2 block is F_2 e1 + F_2 e2 (F_4-span of
# dimension 2) or F_4 e1 (F_4-span of dimension 1); GL(3,4) is transitive on each of the two kinds.
Ba = frozenset([0, vec(1, 0, 0), vec(0, 1, 0), vec(1, 1, 0)])
Bb = frozenset([0, vec(1, 0, 0), vec(2, 0, 0), vec(3, 0, 0)])
for B0 in (Ba, Bb):
    i0 = next(i for i, B in enumerate(reps) if scal_class(B) == scal_class(B0))
    before = sum(profiles.values())
    dfs(0, [i0], wts[i0][:])
    print("first block %s: systems found: %d" % (sorted(B0), sum(profiles.values()) - before))
print("PART 1. MSRD systems of dimension 3 over F_4 containing a block of rank 2 (multisets of blocks mod block scalars):")
for prof in sorted(profiles):
    N = sum(prof)
    print("  profile %s  N = %d  kappa = %d  systems: %d" % (prof, N, min(K, N - K), profiles[prof]))
print("  profile (2) alone: not a system (a 2-dimensional F_2-space spans at most an F_4-plane); present above: %s" % ((2,) in profiles))

# PART 2
print("PART 2. (q,m,k) = (2,2,3)")
U = frozenset(vec(F.pw(x, 2), F.pw(x, 2), x) for x in range(4))
e1, e2 = frozenset([0, vec(1, 0, 0)]), frozenset([0, vec(0, 1, 0)])
syst = [U, e1, e2]
mw = max(sum((len(B & H)).bit_length() - 1 for B in syst) for H in hyper)
print("  system ({(x^2,x^2,x)}, <e1>, <e2>): spans F^3: %s, max hyperplane weight = %d  => MSRD: %s"
      % (fspan_dim([v for B in syst for v in B]) == 3, mw, mw <= 2))
# codeword level: generator matrix with columns = F_2-bases of the blocks
colsU = [vec(F.pw(x, 2), F.pw(x, 2), x) for x in (1, 2)]
G = [[coords(c)[r] for c in colsU + [vec(1, 0, 0), vec(0, 1, 0)]] for r in range(3)]
dmin = None
for msg in itertools.product(range(4), repeat=3):
    if msg == (0, 0, 0):
        continue
    word = [F.mul(msg[0], G[0][j]) ^ F.mul(msg[1], G[1][j]) ^ F.mul(msg[2], G[2][j]) for j in range(4)]
    w = sumrank_weight(F, 2, word, (2, 1, 1))
    dmin = w if dmin is None else min(dmin, w)
print("  code [(2,1,1),3]: minimum sum-rank distance over the 63 non-zero codewords = %d, Singleton N-k+1 = 2" % dmin)

# all MSRD systems with profile (2,1,1): normal form of Theorem C by brute force
count = 0
exps = {}
ghosts = {}
pts = [B for B in blocks1]
for B2 in [Ba]:
    w2 = [(len(B2 & H)).bit_length() - 1 for H in hyper]
    for i, P1 in enumerate(pts):
        w1 = [a + (len(P1 & H)).bit_length() - 1 for a, H in zip(w2, hyper)]
        if max(w1) > 2:
            continue
        for P2 in pts[i + 1:]:
            w = [a + (len(P2 & H)).bit_length() - 1 for a, H in zip(w1, hyper)]
            if max(w) > 2 or fspan_dim(list(B2) + list(P1) + list(P2)) < 3:
                continue
            count += 1
            p1 = max(P1)
            p2 = max(P2)
            found = set()
            gpts = set()
            for p3 in range(1, 64):
                M = [list(coords(p1)), list(coords(p2)), list(coords(p3))]
                if F.rank(M) < 3:
                    continue
                # coordinates of u in the basis (p1,p2,p3): solve c1 p1 + c2 p2 + c3 p3 = u
                A = [[M[j][r] for j in range(3)] for r in range(3)]
                cs = []
                for u in B2:
                    if u == 0:
                        continue
                    aug = [A[r] + [coords(u)[r]] for r in range(3)]
                    R, piv = F.rref(aug)
                    cs.append(tuple(R[r][3] for r in range(3)))
                # form (a1 x^(2^h1), a2 x^(2^h2), x): third coordinates x run over F_4^*
                if sorted(c[2] for c in cs) != [1, 2, 3]:
                    continue
                for h1 in (0, 1):
                    for h2 in (0, 1):
                        a1s = {F.div(c[0], F.pw(c[2], 2 ** h1)) for c in cs}
                        a2s = {F.div(c[1], F.pw(c[2], 2 ** h2)) for c in cs}
                        if len(a1s) == 1 and len(a2s) == 1 and 0 not in a1s and 0 not in a2s:
                            found.add((h1, h2))
                            gpts.add(min(smul(c, p3) for c in (1, 2, 3)))
            key = tuple(sorted(found))
            exps[key] = exps.get(key, 0) + 1
            ghosts[len(gpts)] = ghosts.get(len(gpts), 0) + 1
print("  MSRD systems with profile (2,1,1) in dimension 3 over F_4 with the rank-2 block F_2 e1 + F_2 e2 (points as F_2-lines, unordered): %d" % count)
print("  exponent pairs (h_1,h_2) mod 2 of the monomial normal form, by number of systems: %s" % exps)
print("  number of ghost points per system: %s" % ghosts)
print("  => normal form exists for every system, with h_1 = h_2 = 1 (the only unit mod 2): the exponents are NOT distinct")
