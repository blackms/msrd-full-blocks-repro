"""Remark 6.19 family at q = 8 (codeword checker): one a per norm class."""
import sys, json
from gf import field_for_q
from checker import is_msrd
from validate import family_blocks
q = 8
F = field_for_q(q)
out, seen = [], set()
for a in range(1, F.Q):
    nu = F.pow(a, q + 1)
    if nu in seen:
        continue
    seen.add(nu)
    ok, k, d, wd = is_msrd(F, q, family_blocks(F, q, a, (1, F.prim)))
    out.append({"a": a, "norm": nu, "norm^3==1": F.pow(nu, 3) == 1, "checker_MSRD": ok, "d": d})
    print(out[-1], flush=True)
    assert ok == (F.pow(nu, 3) != 1)
json.dump(out, open(sys.argv[1], "w"), indent=1)
