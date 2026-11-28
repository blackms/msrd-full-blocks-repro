"""Brute-force codeword check of the largest partial configurations found (positive control: they must be MSRD
codes with q-1 blocks, d = 2(q-1) - 2), taken from the orbit run of Run B.   usage: check_partials.py q nmax out.json
The input q{q}_B_orbit.json is read from the directory of out.json."""
import sys, json, os
import numpy as np
from geom import Geom
from checker import is_msrd

q, nmax, outname = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
G = Geom(q)
d = json.load(open(os.path.join(os.path.dirname(os.path.abspath(outname)), f"q{q}_B_orbit.json")))   # packaging change: was "../out/..."
sets = [c for o in d["orbits"] for c in o["collected"]]
size = max(len(c) for c in sets)
sets = [c for c in sets if len(c) == size]
out = {"q": q, "size": size, "available": len(sets), "checked": []}
for c in sets[:nmax]:
    blocks = []
    for codes in c:
        row = np.sort(G.code2idx[np.array(codes)])[None, :]
        s = int(np.searchsorted(G.sub_keys3, G.keys3(row)[0]))
        assert np.array_equal(G.sub_pts[s], row[0])
        blocks.append(G.block_of_subline(s))
    ok, k, dist, wd = is_msrd(G.F, q, blocks)
    out["checked"].append({"MSRD": ok, "k": k, "d": dist, "N": 2 * size, "weights": wd, "generator_blocks": blocks})
    print(q, size, ok, k, dist, wd, flush=True)
    assert ok and dist == 2 * size - 2
json.dump(out, open(outname, "w"), indent=1)
