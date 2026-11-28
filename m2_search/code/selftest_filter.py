"""Self-test: the candidate filter of Run B equals the definition-level test
(max line weight of S ∪ {B} <= 2, tried for EVERY subline B) at random valid nodes S (q = 3, 4, 5)."""
import sys, json, random
import numpy as np
from geom import Geom
from searchB import Searcher

random.seed(7)
res = {}
for q, ntrial in ((3, 40), (4, 12), (5, 3)):
    G = Geom(q)
    S = Searcher(G)
    w1, cand1 = S.root()
    checked = 0
    for _ in range(ntrial):
        w, cand, blocks = w1, cand1, [G.B1]
        depth = random.randint(1, q - 1)
        while len(blocks) < depth and len(cand):
            b = int(random.choice(cand))
            w = S.add_block(w, b)
            cand = S.filter(w, cand)
            blocks.append(b)
        brute = S.filter_bruteforce(w)
        fast = S.filter(w, np.arange(G.NS))
        assert np.array_equal(brute, fast) and np.array_equal(np.sort(cand), fast), (q, blocks)
        checked += 1
    # root as well
    assert np.array_equal(S.filter_bruteforce(w1), cand1)
    res[str(q)] = {"random_nodes_checked": checked, "root_checked": True, "all_equal": True}
json.dump(res, open(sys.argv[1], "w"), indent=1)
print(res)
