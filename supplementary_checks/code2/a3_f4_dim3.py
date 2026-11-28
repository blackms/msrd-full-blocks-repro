"""All MSRD systems of dimension 3 over F_4 (q=2, m=2) containing a block of rank 2, from the definition.
Vectors of F_4^3 = 6-bit ints (F_4 = {0,1,w,w^2} = 2 bits, addition = XOR).
Blocks = F_2-subspaces of dimension 1 or 2 (n_i <= m = 2). Multisets of blocks (repeats allowed).
MSRD system <=> F_4-span is F_4^3 and wt(H) <= 2 for each of the 21 hyperplanes (Thm 2.20/Def 2.21).
Also: independent codeword-level check of d = N-k+1 on one representative per profile."""
import sys as _pk  # packaging change (4 lines): usage message; no line of the computation is touched
if __name__ == "__main__" and len(_pk.argv) > 1 and _pk.argv[1] in ("-h", "--help"):
    print("usage: python a3_f4_dim3.py      (no arguments)")
    _pk.exit(0)
import itertools, collections
MUL = [[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]]   # F_4: 2=w, 3=w^2=w+1
def vec(i): return (i & 3, (i >> 2) & 3, (i >> 4) & 3)
def dot(l, v):
    s = 0
    for a, b in zip(l, v): s ^= MUL[a][b]
    return s
def smul(c, i):
    v = vec(i); return MUL[c][v[0]] | (MUL[c][v[1]] << 2) | (MUL[c][v[2]] << 4)
# hyperplanes: lambda up to scalar
lams = []
seen = set()
for i in range(1, 64):
    if i in seen: continue
    lams.append(vec(i))
    for c in (1, 2, 3): seen.add(smul(c, i))
assert len(lams) == 21
Hmask = [sum(1 << v for v in range(64) if dot(l, vec(v)) == 0) for l in lams]
# blocks
blocks = []   # (rank, elements frozenset of nonzero vectors)
two = set()
for a in range(1, 64):
    for b in range(a + 1, 64):
        two.add(frozenset((a, b, a ^ b)))
two = sorted(two, key=sorted)
assert len(two) == 651
for U in two: blocks.append((2, U))
for a in range(1, 64): blocks.append((1, frozenset((a,))))
def wts(U):
    out = []
    for hm in Hmask:
        c = sum(1 for v in U if (hm >> v) & 1)
        out.append({0: 0, 1: 1, 3: 2}[c])
    return out
W = [wts(U) for (_, U) in blocks]
def fspan_dim(Us):
    # F_4-dimension of the span of all vectors: 3 - dim of common annihilator
    ann = [l for l in lams if all(dot(l, vec(v)) == 0 for U in Us for v in U)]
    return {0: 3, 1: 2, 5: 1, 21: 0}[len(ann)]
profiles = collections.Counter()
pointspan = 0   # systems containing a rank-2 block with 1-dim F_4-span
examples = {}
def is_pointblock(U):
    return fspan_dim([U]) == 1
nodes = 0
def dfs(start, cur, load):
    global nodes, pointspan
    nodes += 1
    Us = [blocks[i][1] for i in cur]
    if fspan_dim(Us) == 3:
        prof = tuple(sorted((blocks[i][0] for i in cur), reverse=True))
        profiles[prof] += 1
        examples.setdefault(prof, list(cur))
        if any(blocks[i][0] == 2 and is_pointblock(blocks[i][1]) for i in cur): pointspan += 1
    for j in range(start, len(blocks)):
        w = W[j]
        if all(a + b <= 2 for a, b in zip(load, w)):
            dfs(j, cur + [j], [a + b for a, b in zip(load, w)])
# first block: a rank-2 block (index < 651), as the smallest index in the multiset
for i in range(651):
    dfs(i, [i], W[i][:])
print("search nodes (weight-admissible multisets containing a rank-2 block):", nodes)
print("MSRD systems of dimension 3 over F_4 containing a rank-2 block, by profile (unordered multisets of blocks):")
for prof, c in sorted(profiles.items()): print("  ", prof, c)
print("systems containing a rank-2 block whose F_4-span is a point:", pointspan)
# codeword-level check on representatives
def code_min_dist(cur):
    cols = []; lens = []
    for i in cur:
        rk, U = blocks[i]
        U = sorted(U)
        basis = U[:1] if rk == 1 else [U[0], U[1]]
        cols.append([vec(v) for v in basis]); lens.append(rk)
    best = None
    for x in itertools.product(range(4), repeat=3):
        if x == (0, 0, 0): continue
        wt = 0
        for bl in cols:
            ent = [dot(x, v) for v in bl]
            if len(ent) == 1: wt += 1 if ent[0] else 0
            else:
                a, b = ent
                # F_2-rank of {a,b} in F_4
                wt += 0 if (a == 0 and b == 0) else (1 if (a == 0 or b == 0 or a == b) else 2)
        best = wt if best is None else min(best, wt)
    return best, sum(lens)
for prof, cur in sorted(examples.items()):
    d, N = code_min_dist(cur)
    print("  representative", prof, "N =", N, "d_SR =", d, "N-k+1 =", N - 2, "MSRD" if d == N - 2 else "NOT")
# the (2,1,1) count with a fixed first block
c211 = collections.Counter()
