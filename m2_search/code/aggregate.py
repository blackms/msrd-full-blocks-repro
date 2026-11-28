"""Aggregate the per-worker outputs of the unreduced Run A and compare with Run B (full and/or orbit).

usage: aggregate.py q W out.json
The per-worker files and the Run B files are read from the directory of out.json.
"""
import sys, json, os

M64 = (1 << 64) - 1
q, W, outname = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
D = os.path.dirname(os.path.abspath(outname))   # packaging change: was <script dir>/../out
tot = {"N": {}, "maximal": {}, "hash_sum": {}, "hash_xor": {}, "maxhash_sum": {}, "maxhash_xor": {}}
lvl2 = 0
cpu = 0.0
files = [f"q{q}_A_full.json"] if W == 1 else [f"q{q}_A_full_w{w}of{W}.json" for w in range(W)]
for fn in files:
    d = json.load(open(os.path.join(D, fn)))
    assert d["q"] == q and d["mode"] == "full" and d["W"] == W
    lvl2 += d["level2_nodes"]
    cpu += d["cpu_s"]
    adm = d["admissible_B2"]
    for k in ("N", "maximal"):
        for j, v in d[k].items():
            tot[k][j] = tot[k].get(j, 0) + v
    for k in ("hash_sum", "maxhash_sum"):
        for j, v in d[k].items():
            tot[k][j] = (tot[k].get(j, 0) + int(v, 16)) & M64
    for k in ("hash_xor", "maxhash_xor"):
        for j, v in d[k].items():
            tot[k][j] = tot[k].get(j, 0) ^ int(v, 16)
assert lvl2 == adm, (lvl2, adm)
res = {"q": q, "workers": W, "admissible_B2": adm, "cpu_s_total": round(cpu, 1),
       "N": {j: v for j, v in sorted(tot["N"].items()) if v},
       "maximal": {j: v for j, v in sorted(tot["maximal"].items()) if v}}
for k in ("hash_sum", "hash_xor", "maxhash_sum", "maxhash_xor"):
    res[k] = {j: f"{v:016x}" for j, v in sorted(tot[k].items()) if j in res["N"] and (k.startswith("hash") or j in res["maximal"])}
res["total_nodes"] = sum(res["N"].values())
res["max_size"] = max(int(j) for j in res["N"])
cmp = {}
fb = os.path.join(D, f"q{q}_B_full.json")
if os.path.exists(fb):
    b = json.load(open(fb))
    cmp["B_full_equal"] = all({j: v for j, v in b[k].items() if v not in (0, "0" * 16)} == res[k]
                              for k in ("N", "maximal", "hash_sum", "hash_xor", "maxhash_sum", "maxhash_xor"))
fo = os.path.join(D, f"q{q}_B_orbit.json")
if os.path.exists(fo):
    o = json.load(open(fo))
    implied = {j: v for j, v in o["implied_N"].items()}
    cmp["B_orbit_num_orbits"] = o["num_orbits"]
    cmp["B_orbit_implied_N"] = implied
    cmp["B_orbit_identity_holds"] = all(res["N"].get(j) == v for j, v in implied.items()) and \
        set(implied) == set(res["N"]) - {"1"}
res["comparison"] = cmp
json.dump(res, open(outname, "w"), indent=1)
print(json.dumps(res, indent=1))
