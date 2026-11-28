"""SHA-256 of the canonical sorted list of the configurations of a given size (containing B_1) from Run A
(text file written by msrdA) and from Run B (json 'collected'); also writes the canonical list itself.
Canonical form: each subline = ascending point codes joined by ','; sublines of a configuration sorted
(as integer tuples) and joined by ';'; configurations sorted (as tuples); one per line.
usage: canon_hash.py q size out.json [write_list.txt]
The inputs q{q}_A_full.json.configs.txt and q{q}_B_full.json are read from the directory of out.json."""
import sys, json, hashlib, os

q, size, outname = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
D = os.path.join(os.path.dirname(os.path.abspath(outname)), "")   # packaging change: was the cwd-relative "../out/"


def canon(cfgs):
    cs = sorted(tuple(sorted(tuple(sorted(b)) for b in c)) for c in cfgs)
    text = "".join(";".join(",".join(map(str, b)) for b in c) + "\n" for c in cs)
    return len(cs), hashlib.sha256(text.encode()).hexdigest(), text


A = []
for line in open(D + f"q{q}_A_full.json.configs.txt"):
    c = [[int(x) for x in b.split(",")] for b in line.strip().split(";")]
    if len(c) == size:
        A.append(c)
B = [c for c in json.load(open(D + f"q{q}_B_full.json"))["collected"] if len(c) == size]
na, ha, ta = canon(A)
nb, hb, tb = canon(B)
res = {"q": q, "size": size, "runA_count": na, "runA_sha256": ha, "runB_count": nb, "runB_sha256": hb, "equal": ha == hb and na == nb}
if len(sys.argv) > 4:
    open(sys.argv[4], "w").write(ta)
    res["list_file"] = sys.argv[4]
json.dump(res, open(outname, "w"), indent=1)
print(res)
