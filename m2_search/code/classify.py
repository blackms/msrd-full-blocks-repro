"""Step 2 (q = 3): all solutions, and their classes under PGL(3,9) and PGammaL(3,9).

Solutions containing B_1 come from Run B (full).  Closing them under the generators of PGL(3,Q) gives ALL
solutions (PGL is transitive on sublines); the count must equal  #(solutions through B_1) * #sublines / q.
Every solution found is passed through the brute-force codeword checker.
"""
import sys, json
import numpy as np
from geom import Geom
from searchB import Searcher
from checker import is_msrd
from validate import family_blocks


def main():
    q = int(sys.argv[1])
    outname = sys.argv[2]
    G = Geom(q)
    F = G.F
    S = Searcher(G, collect_size=q)
    S.run_full()
    sols1 = [tuple(sorted(c)) for c in S.collected]
    n1 = len(sols1)
    res = {"q": q, "solutions_through_B1": n1, "sublines": G.NS}
    # brute-force checker on every solution through B_1
    nchk = 0
    for c in sols1:
        ok, k, d, wd = is_msrd(F, q, [G.block_of_subline(s) for s in c])
        assert ok, (c, k, d, wd)
        nchk += 1
    res["checker_passed"] = nchk
    res["weight_distributions"] = sorted({json.dumps(is_msrd(F, q, [G.block_of_subline(s) for s in c])[3]) for c in sols1[:20]})
    gens = [G.subline_perm(g) for g in G.pgl_generators()]
    frob = G.subline_perm(G.frobenius())
    orbit_of = {}
    orbits = []
    for c in sols1:
        if c in orbit_of:
            continue
        oid = len(orbits)
        orbit_of[c] = oid
        frontier, size = [c], 1
        while frontier:
            new = []
            for s in frontier:
                for g in gens:
                    t = tuple(sorted(int(g[i]) for i in s))
                    if t not in orbit_of:
                        orbit_of[t] = oid
                        new.append(t)
            size += len(new)
            frontier = new
        orbits.append({"rep": c, "size": size})
    total = len(orbit_of)
    res["total_solutions"] = total
    res["expected_total"] = n1 * G.NS // q
    assert total * q == n1 * G.NS, (total, n1, G.NS)
    # PGL order and Frobenius fusion
    Q = G.Q
    pgl = Q ** 3 * (Q ** 2 - 1) * (Q ** 3 - 1)
    e = F.n
    parent = list(range(len(orbits)))

    def find(x):
        while parent[x] != x:
            x = parent[x]
        return x
    for oid, o in enumerate(orbits):
        t = o["rep"]
        for _ in range(e - 1):
            t = tuple(sorted(int(frob[i]) for i in t))
            a, b = find(oid), find(orbit_of[t])
            if a != b:
                parent[max(a, b)] = min(a, b)
    classes = {}
    for oid in range(len(orbits)):
        classes.setdefault(find(oid), []).append(oid)
    # locate the paper's example
    minus1 = F.neg[1]
    paper = {}
    if q == 3:
        for a in range(1, Q):
            if F.pow(a, 4) == minus1:
                ids = tuple(sorted(G.subline_of_block(*b) for b in family_blocks(F, q, a, (1, F.prim))))
                paper[a] = orbit_of.get(ids, None)
    res["paper_example_orbit_by_a"] = {str(a): v for a, v in paper.items()}
    info = []
    for oid, o in enumerate(orbits):
        c = o["rep"]
        lines = [int(G.sub_line[s]) for s in c]
        common = set(map(int, G.line_pts[lines[0]]))
        for L in lines[1:]:
            common &= set(map(int, G.line_pts[L]))
        # tangent lines through each point (Prop. 6.17: exactly one)
        pts = [int(x) for s in c for x in G.sub_pts[s]]
        inL = np.zeros(G.NP, dtype=bool)
        inL[pts] = True
        cnt = inL[G.line_pts].sum(axis=1)  # |l ∩ L| for every line
        chars = {int(k): int(v) for k, v in zip(*np.unique(cnt, return_counts=True))}
        tang_per_pt = sorted({int((cnt[G.pt_lines[P]] == 1).sum()) for P in pts})
        info.append({"pgl_orbit": oid, "size": o["size"], "stabiliser_in_PGL": pgl // o["size"],
                     "pgl_order_divisible": pgl % o["size"] == 0,
                     "lines_concurrent": len(common) == 1, "characters": chars,
                     "tangents_through_each_point": tang_per_pt,
                     "rep_point_codes": [G.subline_codes(s) for s in c],
                     "rep_generator_blocks": [G.block_of_subline(s) for s in c]})
    res["PGL_order"] = pgl
    res["PGammaL_order"] = pgl * e
    res["num_PGL_classes"] = len(orbits)
    res["num_PGammaL_classes"] = len(classes)
    res["PGammaL_classes"] = [{"pgl_orbits": v, "size": sum(orbits[o]["size"] for o in v),
                               "stabiliser_in_PGammaL": pgl * e // sum(orbits[o]["size"] for o in v)} for v in classes.values()]
    res["PGL_orbits"] = info
    json.dump(res, open(outname, "w"), indent=1)
    brief = dict(res)
    print(json.dumps(brief, indent=1))


if __name__ == "__main__":
    main()
