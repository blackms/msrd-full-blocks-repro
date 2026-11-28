"""Run B: exhaustive search in the LINE-WEIGHT formulation (python/numpy).

State: w[l] = wt_U(l) = sum_i wt_{U_i}(l) for every line l of PG(2,Q)  (2 if l = l_i, 1 if l meets B_i
in a point and l != l_i, else 0).  A set S of sublines is valid iff max_l w[l] <= 2 (definition (MSRD3)).
Every accepted child is re-checked against this definition (assert).

Modes
  full : B_1 fixed, all valid sets S containing B_1 are enumerated once (DESCENDING index order).
  orbit: B_1 fixed, B_2 runs over representatives of the orbits of H <= Stab(B_1) on the admissible
         sublines; below (B_1,B_2) all valid sets are enumerated.  Reports c_j(O) and the identity
         (j-1) N_j = sum_O |O| c_j(O).
"""
import sys, json, time, argparse
import numpy as np
from geom import Geom, config_key, M64


class Searcher:
    def __init__(self, G, tmax=None, collect_size=None):
        self.G = G
        self.tmax = tmax if tmax else G.q
        self.hk = G.subline_hashkeys()
        self.reset()
        self.collect_size = collect_size

    def reset(self):
        self.nodes, self.maximal = {}, {}
        self.hsum, self.hxor, self.msum, self.mxor = {}, {}, {}, {}
        self.collected = []
        self.filter_calls = 0

    def add_block(self, w, b):
        G = self.G
        w2 = w.copy()
        lb = G.sub_line[b]
        np.add.at(w2, G.pt_lines[G.sub_pts[b]].ravel(), 1)
        w2[lb] = w[lb] + 2
        return w2

    def filter(self, w, cand):
        G = self.G
        self.filter_calls += 1
        bad = np.zeros(G.NP, dtype=bool)
        bad[G.line_pts[w == 2].ravel()] = True
        keep = (w[G.sub_line[cand]] == 0) & ~bad[G.sub_pts[cand]].any(axis=1)
        return cand[keep]

    def filter_bruteforce(self, w):
        """Definition-level: all sublines b with max(add_block(w,b)) <= 2 (slow; for self-tests)."""
        return np.array([b for b in range(self.G.NS) if self.add_block(w, b).max() <= 2], dtype=np.int64)

    def record(self, blocks, cand):
        j = len(blocks)
        h = config_key([self.hk[b] for b in blocks])
        self.nodes[j] = self.nodes.get(j, 0) + 1
        self.hsum[j] = (self.hsum.get(j, 0) + h) & M64
        self.hxor[j] = self.hxor.get(j, 0) ^ h
        if len(cand) == 0:
            self.maximal[j] = self.maximal.get(j, 0) + 1
            self.msum[j] = (self.msum.get(j, 0) + h) & M64
            self.mxor[j] = self.mxor.get(j, 0) ^ h
        if self.collect_size is not None and j >= self.collect_size:
            self.collected.append(tuple(blocks))

    def dfs(self, blocks, w, cand, last):
        """cand = ALL sublines admissible w.r.t. blocks; children: those with index < last."""
        self.record(blocks, cand)
        if len(blocks) >= self.tmax:
            return
        for b in cand[cand < last][::-1]:
            b = int(b)
            w2 = self.add_block(w, b)
            assert w2.max() <= 2
            self.dfs(blocks + [b], w2, self.filter(w2, cand), b)

    def root(self):
        G = self.G
        w0 = np.zeros(G.NL, dtype=np.int8)
        w1 = self.add_block(w0, G.B1)
        cand1 = self.filter(w1, np.arange(G.NS))
        return w1, cand1

    def run_full(self, progress=False):
        G = self.G
        w1, cand1 = self.root()
        self.record([G.B1], cand1)
        t0 = time.time()
        order = cand1[::-1]
        for i, b in enumerate(order):
            b = int(b)
            w2 = self.add_block(w1, b)
            assert w2.max() <= 2
            self.dfs([G.B1, b], w2, self.filter(w2, cand1), b)
            if progress and i % 2000 == 0:
                print(f"  level-2 {i}/{len(order)}  {time.time()-t0:.0f}s nodes={self.nodes}", flush=True)
        return len(cand1)

    def run_orbit(self, gens, progress=False):
        """gens: point permutations fixing B_1 (collineations).  Returns per-orbit data."""
        from scipy.sparse import coo_matrix
        from scipy.sparse.csgraph import connected_components
        G = self.G
        w1, cand1 = self.root()
        sperms = [G.subline_perm(g) for g in gens]
        for sp in sperms:
            assert sp[G.B1] == G.B1
            assert np.array_equal(np.sort(sp[cand1]), cand1)  # H preserves admissibility w.r.t. B_1
        rows = np.concatenate([np.arange(G.NS)] * len(sperms))
        cols = np.concatenate(sperms)
        ncomp, lab = connected_components(coo_matrix((np.ones(len(rows), dtype=np.int8), (rows, cols)),
                                                     shape=(G.NS, G.NS)), directed=False)
        labs = lab[cand1]
        orbit_ids, first_idx, sizes = np.unique(labs, return_index=True, return_counts=True)
        out = []
        t0 = time.time()
        for oi, (fi, sz) in enumerate(zip(first_idx, sizes)):
            rep = int(cand1[fi])
            self.reset()
            w2 = self.add_block(w1, rep)
            assert w2.max() <= 2
            # all valid sets containing {B_1, rep}: no index constraint w.r.t. rep
            self.dfs([G.B1, rep], w2, self.filter(w2, cand1), G.NS)
            out.append({"rep_codes": G.subline_codes(rep), "orbit_size": int(sz),
                        "c": {str(j): int(n) for j, n in sorted(self.nodes.items())},
                        "maximal": {str(j): int(n) for j, n in sorted(self.maximal.items())},
                        "collected": [list(c) for c in self.collected]})
            if progress:
                print(f"  orbit {oi+1}/{len(sizes)} size={sz} c={dict(sorted(self.nodes.items()))} {time.time()-t0:.0f}s",
                      flush=True)
        return len(cand1), out


def fmt(d):
    return {str(k): (f"{v:016x}" if isinstance(v, int) and v > 10 ** 12 else int(v)) for k, v in sorted(d.items())}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("q", type=int)
    ap.add_argument("mode", choices=["full", "orbit"])
    ap.add_argument("--tmax", type=int, default=None)
    ap.add_argument("--out", required=True)
    ap.add_argument("--no-frobenius", action="store_true")
    ap.add_argument("--collect", type=int, default=None, help="store all valid sets of size >= this")
    a = ap.parse_args()
    t0 = time.time()
    G = Geom(a.q, verbose=False)
    print(f"q={a.q} Q={G.Q} points={G.NP} sublines={G.NS} geometry {time.time()-t0:.1f}s", flush=True)
    S = Searcher(G, tmax=a.tmax, collect_size=a.collect if a.collect else G.q)
    res = {"q": a.q, "Q": G.Q, "modulus_code": G.F.modulus, "points": G.NP, "sublines": G.NS, "mode": a.mode,
           "tmax": S.tmax, "B1_codes": G.subline_codes(G.B1)}
    if a.mode == "full":
        n1 = S.run_full(progress=True)
        res.update({"admissible_B2": n1,
                    "N": {str(j): int(n) for j, n in sorted(S.nodes.items())},
                    "maximal": {str(j): int(n) for j, n in sorted(S.maximal.items())},
                    "hash_sum": {str(j): f"{v:016x}" for j, v in sorted(S.hsum.items())},
                    "hash_xor": {str(j): f"{v:016x}" for j, v in sorted(S.hxor.items())},
                    "maxhash_sum": {str(j): f"{v:016x}" for j, v in sorted(S.msum.items())},
                    "maxhash_xor": {str(j): f"{v:016x}" for j, v in sorted(S.mxor.items())},
                    "filter_calls": S.filter_calls,
                    "collected_size_ge": S.collect_size,
                    "collected": [[G.subline_codes(b) for b in c] for c in S.collected]})
    else:
        gens = G.stab_generators(with_frobenius=not a.no_frobenius)
        n1, orb = S.run_orbit(gens, progress=True)
        tot = {}
        for o in orb:
            for j, n in o["c"].items():
                tot[j] = tot.get(j, 0) + o["orbit_size"] * n
            o["collected"] = [[G.subline_codes(b) for b in c] for c in o["collected"]]
        res.update({"admissible_B2": n1, "num_orbits": len(orb), "frobenius_used": not a.no_frobenius,
                    "sum_orbitsize_times_c": {j: int(v) for j, v in sorted(tot.items())},
                    "implied_N": {j: (int(v) // (int(j) - 1) if int(v) % (int(j) - 1) == 0 else f"NONINTEGER {v}/{int(j)-1}")
                                  for j, v in sorted(tot.items())},
                    "orbits": orb})
    res["wall_s"] = round(time.time() - t0, 1)
    with open(a.out, "w") as f:
        json.dump(res, f, indent=1)
    brief = {k: v for k, v in res.items() if k not in ("orbits", "collected")}
    print(json.dumps(brief, indent=1))


if __name__ == "__main__":
    main()
