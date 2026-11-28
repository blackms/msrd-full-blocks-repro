"""Exhaustive search for [(2,...,2),3]_{q^2/q} MSRD systems with t blocks (own code). usage: enum_k3.py q t [full]
For m=2,k=3 the weight of a line H w.r.t. U (2-dim, spanning a line Pi_U, Baer subline B=L_U) is
2 if H=Pi_U, 1 if H != Pi_U passes through a point of B, 0 otherwise.  So MSRD <=> (with M_B = set of lines meeting B)
  (P) Pi_i not in M_j (i != j)   and   (T) M_i & M_j & M_l = 0 for distinct i,j,l.
B_0 is fixed = canonical subline of x_0=0.  B_1 runs over normal-form representatives U_1 = <e_0,(beta,1,w)>,
beta in F_{q^2} minus F_q (complete set of representatives), or over ALL candidates if 'full'.
Then exhaustive DFS over the remaining blocks."""
import sys, os, itertools, time
sys.path.insert(0, os.path.dirname(__file__))
from ff import GF

q = int(sys.argv[1]); t = int(sys.argv[2]); full = len(sys.argv) > 3
Q = q * q
F = GF(Q)
Fq = F.subfield(q)
t0 = time.time()

def normalise(v):
    i = next(i for i, a in enumerate(v) if a)
    c = F.inv(v[i])
    return tuple(F.mul(c, a) for a in v)
pts = [v for v in itertools.product(range(Q), repeat=3) if any(v) and v[next(i for i, a in enumerate(v) if a)] == 1]
pid = {p: i for i, p in enumerate(pts)}
NP = len(pts)
def dot(h, u):
    s = 0
    for a, b in zip(h, u):
        s = F.addt[s][F.mul(a, b)]
    return s
# lines indexed like points (dual coords)
on = [[j for j, p in enumerate(pts) if dot(h, p) == 0] for h in pts]          # points on line i
thru = [[] for _ in range(NP)]
for i, L in enumerate(on):
    for j in L:
        thru[j].append(i)
thru_mask = [sum(1 << i for i in T) for T in thru]
def vadd(u, v): return tuple(F.addt[a][b] for a, b in zip(u, v))
def smul(c, u): return tuple(F.mul(c, a) for a in u)
def subline(u, v):
    """Baer subline {<a u + b v>} as frozenset of point ids"""
    S = {pid[normalise(u)], pid[normalise(v)]}
    for c in Fq:
        if c:
            S.add(pid[normalise(vadd(u, smul(c, v)))])
    return frozenset(S)
# all sublines, per line
sublines = {}   # frozenset -> line index
for li, L in enumerate(on):
    P = [pts[j] for j in L]
    u = P[0]
    # every subline through P[0]... enumerate triples (u, v, third point) with u=P[a]
    for a in range(len(P)):
        for b in range(a + 1, len(P)):
            u, v = P[a], P[b]
            for c in range(1, Q):
                S = subline(u, smul(c, v))
                sublines[S] = li
per_line = len(sublines) // NP
print(f"q={q}: points/lines {NP}, Baer sublines {len(sublines)} ({per_line} per line)  [{time.time()-t0:.1f}s]", flush=True)
SL = list(sublines.keys())
SLline = [sublines[S] for S in SL]
SLmask = []
for S in SL:
    M = 0
    for j in S:
        M |= thru_mask[j]
    SLmask.append(M)
sid = {S: i for i, S in enumerate(SL)}
e = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
B0 = sid[subline(e[1], e[2])]
def pair_ok(a, b):
    return not (SLmask[b] >> SLline[a] & 1) and not (SLmask[a] >> SLline[b] & 1)
C = [i for i in range(len(SL)) if i != B0 and pair_ok(B0, i)]
print(f"candidates compatible with B_0: {len(C)}", flush=True)
if full:
    reps = C
else:
    w = next(x for x in range(Q) if x not in Fq)
    reps = sorted(set(sid[subline(e[0], (beta, 1, w))] for beta in range(Q) if beta not in Fq))
    assert all(r in C for r in reps)
print(f"B_1 representatives: {len(reps)}", flush=True)

total = 0
count_by_depth = {}
def dfs(chosen, cand, unionpairs):
    """chosen: list of block ids; cand: candidates compatible with all chosen (pairwise + triple);
    unionpairs: OR over pairs i<j in chosen of M_i & M_j  (lines already meeting two blocks)"""
    global total
    if len(chosen) == t:
        total += 1
        return
    for idx, b in enumerate(cand):
        Mb = SLmask[b]
        lb = SLline[b]
        # new forbidden mask for later blocks: lines meeting two of chosen+[b]
        newpairs = unionpairs
        for c in chosen:
            newpairs |= SLmask[c] & Mb
        if len(chosen) + 1 == t:
            total += 1
            continue
        nc = [x for x in cand if x != b and not (SLmask[x] & newpairs) and not (SLmask[x] >> lb & 1)
              and not (Mb >> SLline[x] & 1)]
        count_by_depth[len(chosen) + 1] = count_by_depth.get(len(chosen) + 1, 0) + 1
        dfs(chosen + [b], nc, newpairs)

for r in reps:
    M01 = SLmask[B0] & SLmask[r]
    cand = [x for x in C if x != r and pair_ok(r, x) and not (SLmask[x] & M01)]
    before = total
    if t == 2:
        total += 1
    else:
        dfs([B0, r], cand, M01)
    if not full:
        print(f"  B_1 rep {r}: candidates for B_2: {len(cand)}; ordered completions to t={t} blocks: {total-before}  [{time.time()-t0:.1f}s]", flush=True)
print(f"q={q}, t={t}: ordered completions (B_1..B_{t-1}) over {'ALL B_1' if full else 'B_1 representatives'}: {total}  [{time.time()-t0:.1f}s]")
