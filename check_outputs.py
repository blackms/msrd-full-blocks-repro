#!/usr/bin/env python3
"""Compare the outputs produced by `make quick` (or `make full`) in out/ with the reference values.

usage: check_outputs.py [--full] [--markdown] [--out DIR]

For every row three things are compared where available:
  (1) the number(s) extracted from the produced file,
  (2) the value printed in the paper or in README.md (hard-coded below, column "expected"),
  (3) the same extraction applied to the stored reference output under expected/ (or independent_checks/logs/,
      supplementary_checks/expected/).
Rows of kind "lines" compare the produced log line by line with the stored log after removing timings.
Stored outputs in which a local directory prefix was replaced by "<root>" are listed in expected/PATH_SCRUB.md; the
lines concerned (shell timing lines, interpreter warnings, tracebacks) are not compared.
Exit status: 0 if every row that was run matches and no quick row is missing; 1 otherwise.
With --full, rows of the long runs that were not produced count as missing; without it they are listed as "not run".
With --markdown the table is printed as a Markdown table that also contains the command line and the measured time
(both read from the .time files written by tools/run.sh).
"""
import hashlib
import json
import os
import re
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(ROOT, "out")
EXP = os.path.join(ROOT, "expected")
INDLOG = os.path.join(ROOT, "independent_checks", "logs")


# ----------------------------------------------------------------------------------------------- normalisation
def norm_lines(text):
    """Lines of a log with run times, shell wrappers and interpreter warnings removed."""
    out, skip = [], False
    for ln in text.splitlines():
        if skip:
            skip = False
            continue
        if "SyntaxWarning" in ln:          # warning line + the quoted source line that follows it
            skip = True
            continue
        if (not ln.strip() or re.match(r"^exit \d+", ln) or re.search(r"\d+% cpu .* total$", ln)
                or ln.startswith("real\t") or re.match(r"^[0-9.]+s( \d+KB)?$", ln.strip())
                or ln.startswith("Command terminated") or ln.startswith("Command exited")):
            continue
        ln = re.sub(r"\b(time|done in|total time|geometry)\s+[0-9.]+\s*s?\b", r"\1 T", ln)
        ln = re.sub(r"\[[0-9.]+s\]", "[T]", ln)
        ln = re.sub(r"[;,]?\s*[0-9.]+s\s*$", " T", ln)
        ln = re.sub(r"\b[0-9]+s$", "T", ln)
        out.append(ln.rstrip())
    return out


def read(path):
    with open(path, encoding="utf-8", errors="replace") as f:
        return f.read()


def dig(obj, path):
    for k in path:
        obj = obj[k]
    return obj


def strip_keys(obj, ignore):
    if isinstance(obj, dict):
        return {k: strip_keys(v, ignore) for k, v in obj.items() if k not in ignore}
    if isinstance(obj, list):
        return [strip_keys(v, ignore) for v in obj]
    return obj


def short(v, n=58):
    s = v if isinstance(v, str) else json.dumps(v, separators=(",", ":"), sort_keys=True)
    return s if len(s) <= n else s[: n - 3] + "..."


# ----------------------------------------------------------------------------------------------- row constructors
CHECKS = []
TIMING_KEYS = ("wall_s", "cpu_s", "geometry_s", "cpu_s_total", "list_file", "workers")


def J(sec, what, prod, path=(), expect=None, ref=None, tier="quick", log=None, grade="", ignore=TIMING_KEYS):
    """JSON value at `path` of out/<prod>; compared with `expect` and with expected/<ref> at the same path."""
    CHECKS.append(dict(kind="json", sec=sec, what=what, prod=prod, path=list(path), expect=expect, ref=ref, tier=tier,
                       log=log or re.sub(r"\.json$", ".log", prod), grade=grade, ignore=ignore))


def RX(sec, what, prod, regex, expect, refs=(), tier="quick", log=None, grade=""):
    """All matches of `regex` in out/<prod> (list); compared with `expect`; every match must also occur in the refs."""
    CHECKS.append(dict(kind="re", sec=sec, what=what, prod=prod, regex=regex, expect=expect, refs=list(refs), tier=tier,
                       log=log or prod, grade=grade))


def LN(sec, what, prod, refs, only=None, skip=None, exact=False, tier="quick", log=None, grade=""):
    """Normalised lines of out/<prod> must all occur in the stored logs `refs` (exact: same sequence as refs[0])."""
    CHECKS.append(dict(kind="lines", sec=sec, what=what, prod=prod, refs=list(refs), only=only, skip=skip, exact=exact,
                       tier=tier, log=log or prod, grade=grade))


def SHA(sec, what, prod, expect, tier="quick", log=None, grade=""):
    CHECKS.append(dict(kind="sha", sec=sec, what=what, prod=prod, expect=expect, tier=tier, log=log or prod, grade=grade))


E = "expected/"
IND = "independent_checks/logs/"
EXH, ORB, SINGLE, CTRL = "exhaustive", "orbit-reduced", "single implementation", "control"

# =============================================================================== the lemma on partitions
s = "lemma"
RX(s, "flock_checks A: flocks per pair of carriers, q=2,3,4,5,7,8,9", "lemma/flock_A.log",
   r"flocks with carriers 0,oo: (\d+); all centres a=0 \(norm circles\): (\w+)", [["1", "True"]] * 7,
   [E + "lemma/theory/flock_A.log"], grade=EXH)
LN(s, "flock_checks A: log", "lemma/flock_A.log", [E + "lemma/theory/flock_A.log"], exact=True, grade=EXH)
RX(s, "flock_checks B: partitions, 9 pairs (q,m)", "lemma/flock_B_quick.log",
   r"partitions of F\^\* into \d+ scattered rank-\d+ sets: (\d+); all = norm classes with every representation "
   r"monomial x\^\(q\^s\), gcd\(s,m\)=1: (\w+)", [["1", "True"]] * 9, [E + "lemma/theory/flock_B.log"], grade=EXH)
LN(s, "flock_checks B: log (9 of 11 pairs)", "lemma/flock_B_quick.log", [E + "lemma/theory/flock_B.log"], grade=EXH)
LN(s, "flock_checks C: Dickson identity, 7 pairs", "lemma/flock_C.log", [E + "lemma/theory/flock_C.log"], exact=True,
   grade="random sample (seeded)")
LN(s, "minor_checks: minor expansion, 9 pairs", "lemma/minor_checks.log", [E + "lemma/theory/minor_checks.log"],
   exact=True, grade="random sample (seeded)")
RX(s, "check_L: covers / == norm classes / non-monomial, 7 pairs", "lemma/check_L_small.log",
   r"covers by q-1 sets \(overlap allowed=True\): (\d+); covers == \[norm classes\]: (\w+); covers using a "
   r"non-monomial g: (\d+)", [["1", "True", "0"]] * 7, [E + "lemma/reimpl_a/L_small.log"], grade=EXH)
LN(s, "check_L: log, (3,2) (4,2) (5,2) (7,2) (2,3) (3,3) (2,4)", "lemma/check_L_small.log",
   [E + "lemma/reimpl_a/L_small.log"], exact=True, grade=EXH)
RX(s, "check_L: covers / == norm classes / non-monomial, (8,2) (9,2) (4,3) (2,5)", "lemma/check_L_big_quick.log",
   r"covers by q-1 sets \(overlap allowed=True\): (\d+); covers == \[norm classes\]: (\w+); covers using a "
   r"non-monomial g: (\d+)", [["1", "True", "0"]] * 4, [E + "lemma/reimpl_a/L_big.log"], grade=EXH)
LN(s, "check_L: log, (8,2) (9,2) (4,3) (2,5)", "lemma/check_L_big_quick.log", [E + "lemma/reimpl_a/L_big.log"],
   only=r"^\(q,m\)", grade=EXH)
LN(s, "check_GF: Lemma D, lift, minors, girth", "lemma/check_GF.log", [E + "lemma/reimpl_a/check_GF.log"], exact=True,
   grade="exhaustive [3],[4]; random sample (seeded) [1],[2]")
RX(s, "dim2_lemma_free: exact covers, 9 pairs", "lemma/dim2_lemma_free.log",
   r"exact covers of F\^\* by q-1 scattered sets: (\d+)", ["1"] * 9, [E + "lemma/reimpl_b/dim2_lemma_free.log"],
   grade=EXH)
LN(s, "dim2_lemma_free: log", "lemma/dim2_lemma_free.log", [E + "lemma/reimpl_b/dim2_lemma_free.log"], exact=True,
   grade=EXH)
RX(s, "independent program lemmaL: verdict, 14 pairs", "independent_checks/lemmaL.log", r"VERDICT: (.*)",
   ["LEMMA L HOLDS at this (q,m)"] * 14, grade=EXH)
RX(s, "check_L (3,4): normalised scattered g / non-monomial", "lemma/check_L_big.log",
   r"\(q,m\)=\(3,4\).*with \|V\\0\|=theta: (\d+) \(non-monomial: (\d+)", [["36162", "36160"]],
   [E + "lemma/reimpl_a/L_big.log"], tier="full", grade=EXH)
LN(s, "check_L: log, all six large pairs incl. (5,3), (3,4)", "lemma/check_L_big.log", [E + "lemma/reimpl_a/L_big.log"],
   exact=True, tier="full", grade=EXH)
LN(s, "flock_checks B: log, all 11 pairs", "lemma/flock_B.log", [E + "lemma/theory/flock_B.log"], exact=True,
   tier="full", grade=EXH)
LN(s, "independent program lemmaL (2,6)", "independent_checks/lemmaL_2_6.log", [IND + "lemmaL_2_6.log"], exact=True,
   tier="full", grade=EXH)

# =============================================================================== Problem 6.16 for m = 2
s = "m=2"
NJ = {3: {"1": 1, "2": 972, "3": 486}, 4: {"1": 1, "2": 9216, "3": 32256},
      5: {"1": 1, "2": 50000, "3": 1425000, "4": 150000}}
NODES = {3: 1459, 4: 41473, 5: 1625001}
CJ = {3: {"2": 1, "3": 1}, 4: {"2": 1, "3": 7}, 5: {"2": 1, "3": 57, "4": 9},
      7: {"2": 1, "3": 661, "4": 400, "5": 80, "6": 20},
      8: {"2": 1, "3": 1923, "4": 1188, "5": 270, "6": 135, "7": 27},
      9: {"2": 1, "3": 5557, "4": 5595, "5": 1825, "6": 525, "7": 210, "8": 35},
      11: {"2": 1, "3": 22329, "4": 40158, "5": 14544, "6": 6876, "7": 3024, "8": 1512, "9": 432, "10": 54}}
N2 = {q: q ** 5 * (q - 1) ** 2 for q in CJ}
SHA_LIST = {3: (3, "q3_solutions_sha", 486, "4bd0ba354b717cb0f456e56c822d85288ec0ba333988c115ded8cd4a8f31f28b"),
            4: (3, "q4_max_partials_sha", 32256, "e9cbe6e511890e6bd4dd4eade78c140d46135908042a91885c034a23079eef48"),
            5: (4, "q5_max_partials_sha", 150000, "8bd1be19162550e7be4682f4b0891b8025fb94eb293fbbeb9bb887738e290613")}
CTESTS = {3: 8190, 4: 167076, 5: 5754840}
for q in (3, 4, 5):
    g = EXH + " (B_1 fixed), programs A and B"
    J(s, f"q={q} program A: N_j (valid j-sets through B_1)", f"m2_search/q{q}_A_full.json", ["N"], NJ[q],
      E + f"m2_search/out/q{q}_A_full.json", grade=g)
    J(s, f"q={q} program A: whole summary (N, maximal, 64-bit hashes)", f"m2_search/q{q}_A_full.json", [], None,
      E + f"m2_search/out/q{q}_A_full.json", grade=g)
    J(s, f"q={q} A vs B: nodes", f"m2_search/q{q}_summary.json", ["total_nodes"], NODES[q],
      E + f"m2_search/out/q{q}_summary.json", grade=g)
    J(s, f"q={q} A vs B: N_j, maximal sets and multiset hashes equal", f"m2_search/q{q}_summary.json",
      ["comparison", "B_full_equal"], True, E + f"m2_search/out/q{q}_summary.json", grade=g)
    J(s, f"q={q} A vs B: whole comparison file", f"m2_search/q{q}_summary.json", [], None,
      E + f"m2_search/out/q{q}_summary.json", grade=g)
    size, name, cnt, h = SHA_LIST[q]
    J(s, f"q={q} canonical list of {size}-sets: sha256 from A", f"m2_search/{name}.json", ["runA_sha256"], h,
      E + f"m2_search/out/{name}.json", log=f"m2_search/q{q}_canon.log", grade=g)
    J(s, f"q={q} canonical list of {size}-sets: sha256 from B", f"m2_search/{name}.json", ["runB_sha256"], h,
      E + f"m2_search/out/{name}.json", log=f"m2_search/q{q}_canon.log", grade=g)
    J(s, f"q={q} canonical list: number of sets", f"m2_search/{name}.json", ["runA_count"], cnt,
      E + f"m2_search/out/{name}.json", log=f"m2_search/q{q}_canon.log", grade=g)
    J(s, f"q={q} program C (codeword level): c_j", f"m2_search/q{q}_C_codeword.json", ["orbits", 0, "c"], CJ[q],
      E + f"m2_search/out/q{q}_C_codeword.json", grade=ORB + ", codeword level (C imports geometry/rank code of B)")
    J(s, f"q={q} program C: block-extension tests", f"m2_search/q{q}_C_codeword.json", ["block_extension_tests"],
      CTESTS[q], E + f"m2_search/out/q{q}_C_codeword.json", grade=ORB)
    J(s, f"q={q} program C: codeword-valid B_2", f"m2_search/q{q}_C_codeword.json", ["codeword_valid_B2"], N2[q],
      E + f"m2_search/out/q{q}_C_codeword.json", grade=ORB)
for name, h in (("q4_A_full.json.configs.txt", "88e1e2b01eeffb454e7110653b8990248c4cfcdc569c06aac3649dee4ae5c8c2"),
                ("q4_maximal_partials_through_B1.txt", "e9cbe6e511890e6bd4dd4eade78c140d46135908042a91885c034a23079eef48"),
                ("q5_A_full.json.configs.txt", "ac7a5e67beb3f5a3d40a30a49a4841ce41a5ca84ea74e1134e98153bb3fa3a72"),
                ("q5_4sets_through_B1.txt", "8bd1be19162550e7be4682f4b0891b8025fb94eb293fbbeb9bb887738e290613")):
    SHA(s, f"list file {name}: sha256 = stored file (not shipped, 2-15 MB)", f"m2_search/{name}", h,
        log="m2_search/q%s_%s.log" % (name[1], "A_full" if "configs" in name else "canon"),
        grade="bit-for-bit reproduction of the stored list")
for q in (3, 4, 5, 7, 8, 9, 11):
    t = "quick" if q < 11 else "full"
    lg = f"m2_search/run_orbit_q{q}.log"
    J(s, f"q={q} program B, orbit mode: c_j", f"m2_search/q{q}_B_orbit.json", ["orbits", 0, "c"], CJ[q],
      E + f"m2_search/out/q{q}_B_orbit.json", tier=t, log=lg, grade=ORB)
    J(s, f"q={q} program B, orbit mode: number of orbits", f"m2_search/q{q}_B_orbit.json", ["num_orbits"], 1,
      E + f"m2_search/out/q{q}_B_orbit.json", tier=t, log=lg, grade=ORB)
    J(s, f"q={q} program B, orbit mode: N_2 = q^5(q-1)^2", f"m2_search/q{q}_B_orbit.json", ["admissible_B2"], N2[q],
      E + f"m2_search/out/q{q}_B_orbit.json", tier=t, log=lg, grade=ORB)
    J(s, f"q={q} program B, orbit mode: implied N_j", f"m2_search/q{q}_B_orbit.json", ["implied_N"], None,
      E + f"m2_search/out/q{q}_B_orbit.json", tier=t, log=lg, grade=ORB)
    J(s, f"q={q} program A, same representative: c_j", f"m2_search/q{q}_A_reps.json", ["N"], CJ[q],
      E + f"m2_search/out/q{q}_A_reps.json", tier=t, log=lg, grade=ORB)
    J(s, f"q={q} program A, own first admissible subline: c_j", f"m2_search/q{q}_A_first.json", ["N"], CJ[q],
      E + f"m2_search/out/q{q}_A_first.json" if q >= 7 else None, tier=t, log=lg, grade=ORB)   # stored for q >= 7 only
J(s, "q=3 classes: total number of systems", "m2_search/q3_classes.json", ["total_solutions"], 442260,
  E + "m2_search/out/q3_classes.json", grade=EXH)
J(s, "q=3 classes under PGL(3,9)", "m2_search/q3_classes.json", ["num_PGL_classes"], 1,
  E + "m2_search/out/q3_classes.json", grade=EXH)
J(s, "q=3 stabiliser in PGL(3,9)", "m2_search/q3_classes.json", ["PGL_orbits", 0, "stabiliser_in_PGL"], 96,
  E + "m2_search/out/q3_classes.json", grade=EXH)
J(s, "q=3 stabiliser in PGammaL(3,9)", "m2_search/q3_classes.json", ["PGammaL_classes", 0, "stabiliser_in_PGammaL"],
  192, E + "m2_search/out/q3_classes.json", grade=EXH)
J(s, "q=3 characters (a_0,a_1,a_2,a_4)", "m2_search/q3_classes.json", ["PGL_orbits", 0, "characters"],
  {"0": 28, "1": 12, "2": 48, "4": 3}, E + "m2_search/out/q3_classes.json", grade=EXH)
J(s, "q=3 weight distribution of the 486 solutions", "m2_search/q3_classes.json", ["weight_distributions"],
  ['{"0": 1, "4": 408, "5": 96, "6": 224}'], E + "m2_search/out/q3_classes.json", grade=EXH)
J(s, "validation of the checker (Thm 6.18, perturbations, 2010 random sets)", "m2_search/validation.json", [], None,
  E + "m2_search/out/validation.json", grade="control; random part seeded")
J(s, "self-test of the filter of program B", "m2_search/selftest_filter.json", [], None,
  E + "m2_search/out/selftest_filter.json", grade="control; seeded")
for q, d in ((4, 4), (5, 6), (7, 10), (8, 12), (9, 14)):
    J(s, f"q={q}: largest sets found are MSRD with q-1 blocks (d = {d})", f"m2_search/q{q}_partials_checked.json", [],
      None, E + f"m2_search/out/q{q}_partials_checked.json", log=f"m2_search/q{q}_partials.log",
      tier="quick" if q < 9 else "full", grade="positive control, codeword level")
J(s, "Remark 6.19 family at q = 8", "m2_search/rem619_q8.json", [], None, E + "m2_search/out/rem619_q8.json",
  tier="full", grade="control")
RX(s, "enum32 (subspace level): ordered MSRD pairs (U_1,U_2), U_0 fixed", "m2_search/enum32.log",
   r"ordered MSRD pairs \(U_1,U_2\) with U_0 fixed: (\d+)", ["15552"], [E + "m2_search/reimpl_a/enum32.log"], grade=EXH)
LN(s, "enum32: log", "m2_search/enum32.log", [E + "m2_search/reimpl_a/enum32.log"], exact=True, grade=EXH)
RX(s, "enum_k3 q=3: ordered completions (t=3 all B_1 / t=3 reps / t=4 reps)", "m2_search/enum_k3_q3.log",
   r"^q=3, t=\d: ordered completions .*: (\d+)", ["972", "2", "0"], [E + "m2_search/reimpl_a/enum_k3_q3.log"], grade=EXH)
LN(s, "check_T 32: Lemma T on the Thm 6.18 system, triangle by-product", "m2_search/check_T_32.log",
   [E + "m2_search/reimpl_a/check_T_32.log"], exact=True, grade="control; random images seeded")
LN(s, "check_T lrs", "m2_search/check_T_lrs.log", [E + "m2_search/reimpl_a/check_T_lrs.log"], exact=True, grade=CTRL)
LN(s, "m2_checks: reformulation, q=3 list (486), triangle by-product", "m2_search/m2_checks.log",
   [E + "m2_search/theory/m2_checks.log"], exact=True, grade="exhaustive [3]; random sample (seeded) [1]")
for key in ("N", "maximal", "hash_sum", "hash_xor", "maxhash_sum", "maxhash_xor", "total_nodes", "comparison"):
    J(s, f"q=7 unreduced, program A: {key}", "m2_search/q7_summary.json", [key],
      295769587 if key == "total_nodes" else None, E + "m2_search/out/q7_summary.json", tier="full",
      grade=EXH + " (B_1 fixed), one program; B through the orbit identity")
for key in ("N", "maximal", "hash_sum", "hash_xor", "maxhash_sum", "maxhash_xor", "total_nodes", "comparison"):
    J(s, f"q=8 unreduced, program A: {key}", "m2_search/q8_summary.json", [key],
      2340208641 if key == "total_nodes" else None, E + "m2_search/out/q8_summary.json", tier="q8",
      grade=EXH + " (B_1 fixed), one program; B through the orbit identity")
LN(s, "enum_k3 q=4, 5", "m2_search/enum_k3_q4.log", [E + "m2_search/reimpl_a/enum_k3_q4.log"], only=r"^q=", tier="full",
   grade=EXH + " (q=4); B_1 in normal form (q=5)")

# =============================================================================== cells of the companion theorem
s = "thm A"
RX(s, "s2_highk: (q,m,k) -> systems with q-1 full blocks + block of rank k-1", "thmA_cells/s2_highk_quick.log",
   r"\(q,m,k\)=\((\d+),(\d+),(\d+)\).*block of rank k-1: (\d+)",
   [["2", "2", "3", "2"], ["3", "2", "3", "6"], ["2", "3", "3", "0"], ["2", "3", "4", "0"], ["2", "4", "3", "0"],
    ["2", "4", "4", "0"], ["2", "5", "3", "0"], ["3", "3", "3", "0"], ["4", "2", "3", "0"]],
   [E + "thmA_cells/reimpl_b/s2_highk.log", E + "thmA_cells/reimpl_b/s2_highk_part2.log"], grade=EXH)
LN(s, "s2_highk: log (9 short cells)", "thmA_cells/s2_highk_quick.log",
   [E + "thmA_cells/reimpl_b/s2_highk.log", E + "thmA_cells/reimpl_b/s2_highk_part2.log"], grade=EXH)
RX(s, "dim3 V (k=3): normalised MSRD systems, 9 pairs (q,m)", "thmA_cells/s2_k3.log",
   r"normalised MSRD systems \(first column = representative\): (\d+)", ["2", "6", "0", "0", "0", "0", "0", "0", "0"],
   [E + "thmA_cells/reimpl_b/s2_k3.log"], grade=EXH)
LN(s, "dim3 V: log", "thmA_cells/s2_k3.log", [E + "thmA_cells/reimpl_b/s2_k3.log"], exact=True, grade=EXH)
RX(s, "c5_bruteforce rank2, q=2, m=3,4: rank-2 blocks giving MSRD", "thmA_cells/c5_rank2.log",
   r"RESULT rank2 q=2 m=(\d): .*dimension 3: (\d+)", [["3", "0"], ["4", "0"]], [E + "thmA_cells/main/c5.log"],
   grade=EXH)
RX(s, "enum23: 8^6 normal forms, MSRD systems", "thmA_cells/enum23.log",
   r"configurations \(v_2,v_3\): (\d+)  MSRD systems found: (\d+)", [["262144", "0"]],
   [E + "thmA_cells/reimpl_a/enum23.log"], grade=EXH)
LN(s, "check_B: dimension step on random admissible pairs", "thmA_cells/check_B.log",
   [E + "thmA_cells/reimpl_a/check_B.log"], exact=True, grade="random sample (seeded)")
LN(s, "ext33 3 3: completions of the LRS system", "thmA_cells/ext33.log", [E + "thmA_cells/reimpl_a/ext33.log"],
   only=r"^RESULT", grade="exhaustive over third blocks (LRS only: weak test)")
for c, f in (("(3,4,3)", "thmA3e_3_4"), ("(5,3,3)", "thmA3e_5_3")):
    RX(s, f"independent program thmA3e, cell {c}: MSRD systems / verdict", f"independent_checks/{f}.log",
       r"MSRD systems \(all hyperplanes checked\): (\d+)\n(?:.*\n)*?VERDICT: (.*)", [["0", "NO SYSTEM"]],
       [IND + "thmA3e_more.log"], grade=EXH + ", single implementation")
    LN(s, f"independent program thmA3e, cell {c}: log", f"independent_checks/{f}.log", [IND + "thmA3e_more.log"],
       grade=EXH + ", single implementation")
RX(s, "independent program thmA3e: (3,2) (4,2) (5,2) (2,3) (2,4) (2,5) (3,3) (4,3): MSRD systems",
   "independent_checks/thmA3e_small.log", r"MSRD systems \(all hyperplanes checked\): (\d+)",
   ["192", "0", "0", "0", "0", "0", "0", "0"], grade=EXH)
RX(s, "independent program thmA3 (3,2), unnormalised: unordered pairs (= 15552 ordered)",
   "independent_checks/thmA3_3_2.log", r"MSRD systems \(all hyperplanes checked\): (\d+)", ["7776"], grade=EXH)
RX(s, "independent program thmAq2, q=2: (m,k) = (2,2) (2,3) (3,2) | (3,3) (3,4) (4,3..5) (5,3..6)",
   "independent_checks/thmAq2.log", r"VERDICT: (.*)", ["SYSTEMS EXIST"] * 3 + ["NO SYSTEM"] * 9,
   grade=EXH + "; (5,5), (5,6): single implementation")
RX(s, "s2_highk long cells (2,4,5) (2,5,4) (3,3,4)", "thmA_cells/s2_highk_long.log",
   r"\(q,m,k\)=\((\d+),(\d+),(\d+)\): \|P0\|=(\d+), DFS nodes per depth (\[[0-9, ]+\]).*block of rank k-1: (\d+)",
   [["2", "4", "5", "30", "[1, 2, 28, 336, 2688]", "0"], ["2", "5", "4", "124", "[1, 4, 120, 3360]", "0"],
    ["3", "3", "4", "676", "[1, 4, 288, 5184]", "0"]],
   [E + "thmA_cells/reimpl_b/s2_highk.log", E + "thmA_cells/reimpl_b/s2_highk_part2.log"], tier="full", grade=EXH)
LN(s, "independent program thmAq2, (m,k) = (6,3), (6,4), (6,5)", "independent_checks/thmAq2_m6.log",
   [IND + "thmAq2_m6.log"], tier="full", grade=EXH + ", single implementation")

# =============================================================================== normal form and points
s = "points"
RX(s, "c2_dim3_ext, three points: (q,m) -> normal forms (12 pairs)", "thmCD/c2_triple.log",
   r"RESULT \(q,m\)=\((\d+),(\d+)\), profile \(m\^\{q-1\},1\^3\), dim 3: solutions in normal form \(b_1 = 1\): (\d+)",
   [["2", "3", "2"], ["4", "3", "6"], ["2", "5", "12"], ["4", "2", "0"], ["3", "3", "0"], ["5", "2", "0"],
    ["8", "2", "0"], ["2", "4", "0"], ["3", "2", "0"], ["3", "4", "0"], ["5", "3", "0"], ["7", "2", "0"]],
   [E + "dim3_table/main/c2_triple.log"], grade="exhaustive in the normal form of Theorem C")
LN(s, "c2_dim3_ext, three points: log", "thmCD/c2_triple.log", [E + "dim3_table/main/c2_triple.log"],
   grade="exhaustive in the normal form of Theorem C")
LN(s, "c10: q=2, block {(x,x^2,x^4)}, m=3: 24 pairs, 8 triples; m=4: 1 pair, 0 triples", "thmCD/c10.log",
   [E + "dim3_table/main/c10.log"], exact=True, grade=EXH)
RX(s, "dim3 points: third-point sets, 8 pairs (q,m)", "thmCD/s3_points.log",
   r"third-point sets \(set -> #systems\): (.*)", None, [E + "dim3_table/reimpl_b/s3_points.log"], grade=EXH)
LN(s, "dim3 points: log (summary lines)", "thmCD/s3_points.log", [E + "dim3_table/reimpl_b/s3_points.log"],
   skip=r"^\s+rep ", grade=EXH)
RX(s, "triple_construct: (q,m,s) -> MSRD", "thmCD/triple_construct_quick.log",
   r"\(q,m,s\)=\((\d+),(\d+),(\d+)\).*MSRD=(\w+)",
   [["2", "3", "1", "True"], ["2", "5", "1", "True"], ["2", "7", "1", "True"], ["2", "9", "1", "True"],
    ["4", "3", "1", "True"], ["2", "4", "1", "False"], ["2", "6", "1", "False"], ["3", "3", "1", "False"],
    ["4", "2", "1", "False"], ["4", "4", "1", "False"], ["5", "3", "1", "False"], ["3", "5", "1", "False"],
    ["4", "3", "2", "True"], ["2", "9", "3", "False"]],
   [E + "dim3_table/reimpl_b/triple_construct.log"], grade="all lines of one explicit system per cell")
LN(s, "triple_construct: log (14 of 16 systems)", "thmCD/triple_construct_quick.log",
   [E + "dim3_table/reimpl_b/triple_construct.log"], grade="all lines of one explicit system per cell")
RX(s, "independent program thmD exh: systems with three points, 11 pairs", "independent_checks/thmD_exh.log",
   r"\(q,m\)=\((\d+),(\d+)\)(?:.*\n)*?.*MSRD systems with points e1,e2,e3 \(all hyperplanes\): (\d+)",
   [["2", "2", "0"], ["2", "3", "98"], ["2", "4", "0"], ["2", "5", "11532"], ["3", "2", "0"], ["3", "3", "0"],
    ["3", "4", "0"], ["4", "2", "0"], ["5", "2", "0"], ["7", "2", "0"], ["8", "2", "0"]], grade=EXH)
RX(s, "independent program thmD lrs: triply extended LRS, 10 pairs", "independent_checks/thmD_lrs.log",
   r"\(q,m\)=\((\d+),(\d+)\): triply extended LRS.*=> (.*)",
   [["2", "3", "MSRD"], ["4", "3", "MSRD"], ["8", "3", "MSRD"], ["2", "5", "MSRD"], ["2", "7", "MSRD"],
    ["4", "5", "MSRD"], ["3", "3", "NOT MSRD"], ["2", "4", "NOT MSRD"], ["4", "4", "NOT MSRD"],
    ["5", "3", "NOT MSRD"]], grade="all hyperplanes of one explicit system per cell")
RX(s, "c2_dim3_ext, three points, (2,7)", "thmCD/c2_triple_2_7.log",
   r"RESULT \(q,m\)=\(2,7\).*solutions in normal form \(b_1 = 1\): (\d+); LRS-type: (\d+); others: (\d+)",
   [["18", "6", "12"]], [E + "dim3_table/main/c2_triple.log"], tier="full", grade="exhaustive in the normal form")
LN(s, "dim3 points (4,3)", "thmCD/s3_points_43.log", [E + "dim3_table/reimpl_b/s3_points_43.log"], exact=True,
   tier="full", grade=EXH)
LN(s, "triple_construct: full log incl. (8,3), (4,5)", "thmCD/triple_construct.log",
   [E + "dim3_table/reimpl_b/triple_construct.log"], exact=True, tier="full", grade="all lines of one system per cell")

# =============================================================================== the code over F_32
s = "F_32"
RX(s, "cex_f32: sum-rank weight distribution of the [(5,1,1,1,1),4,6] code", "f32/cex_f32.log",
   r"sum-rank weight distribution: (.*)", ["[(6, 29915), (7, 163370), (8, 586210), (9, 269080)]"], grade=EXH)
RX(s, "cex_f32: min distance | Singleton | MSRD", "f32/cex_f32.log",
   r"min distance (\d+) \| Singleton N-k\+1 = (\d+) \| MSRD: (\w+)", [["6", "6", "True"]], grade=EXH)
RX(s, "cex_f32: M(n) > Q+1, kappa", "f32/cex_f32.log",
   r"M\(n\) = theta_4 \+ 4 = (\d+) > Q\+1 = (\d+) \| kappa = min\(k, N-k\) = (\d+)", [["35", "33", "4"]], grade=EXH)
RX(s, "c8 (C): hyperplane histogram of (5,1^4), k=4", "f32/c8.log",
   r"k=4 exponents: 0 1 2 3  points at coords: 0 1 2 3\n.*MSRD: (\w+).*\n.*: (w0:.*)",
   [["YES", "w0:8680 w1:18910 w2:5270 w3:965"]], [E + "f32/main/c8.log"], grade=EXH)
RX(s, "c8 (C): max hyperplane weight, 9 systems", "f32/c8.log", r"max hyperplane weight=(\d)  => MSRD: (\w+)",
   [["3", "YES"]] * 4 + [["4", "YES"]] * 2 + [["3", "YES"], ["2", "YES"], ["4", "YES"]], [E + "f32/main/c8.log"],
   grade=EXH)
LN(s, "c8 (C): log", "f32/c8.log", [E + "f32/main/c8.log"], exact=True, grade=EXH)
RX(s, "s1_check: d for (5,1^4) k=4, (5,1^3) k=4, (5,1^5) k=5 (polynomial basis)", "f32/s1_check.log",
   r"profile \(5,1\^(\d)\) k=(\d): N=\d+ d=(\d+) Singleton=\d+ MSRD=(\w+)",
   [["4", "4", "6", "True"], ["3", "4", "5", "True"], ["5", "5", "6", "True"], ["4", "5", "5", "True"],
    ["3", "3", "6", "True"]] * 2, [E + "f32/reimpl_b/s1_check.log"], tier="full",
   grade=EXH + " (all codewords, two bases, duals)")
LN(s, "s1_check: log (weight distributions)", "f32/s1_check.log", [E + "f32/reimpl_b/s1_check.log"], exact=True,
   tier="full", grade=EXH)
RX(s, "independent program thmE: G_k over F_32, k=2..5; weight distribution", "independent_checks/thmE.log",
   r"sum-rank weight distribution \(profile \(m,1\^k\), N=9\): (.*\S)", ["6: 29915  7: 163370  8: 586210  9: 269080"],
   grade=EXH)
RX(s, "independent program thmE: MSRD verdicts (F_32 k=2,3,4,5,4wd; F_16, F_64, F_128 k=4)",
   "independent_checks/thmE.log", r"=> (.*)", ["MSRD"] * 5 + ["NOT MSRD"] * 3, grade=EXH)
LN(s, "Computation (q = 2, m <= 11), c4_q2_moore m=3..11", "f32/c4_q2_moore.log", [E + "f32/main/c4_rerun.log"], exact=True,
   grade="exact K(S), m <= 11; implementation 1 of 2")
LN(s, "Computation (q = 2, m <= 11), moore_sets m=3..11", "f32/moore_q2.log", [E + "f32/reimpl_b/moore_q2.log"], exact=True,
   grade="implementation 2 of 2")
LN(s, "Computation (q = 2, m <= 11), ghost_q2 m=3..11 (also cells (2,6), (2,7) of the table of profiles)", "f32/ghost_q2.log",
   [E + "f32/reimpl_b/ghost_q2.log"], exact=True, grade="implementation 2 of 2")
RX(s, "c3 (Python): hyperplane histogram of (5,1^4), k=4", "f32/c3.log",
   r"k=4 profile \(5,1\^4\).*\n\s+weight distribution of hyperplanes: (.*)",
   ["[(0, 8680), (1, 18910), (2, 5270), (3, 965)]"], [E + "f32/main/c3.log"], tier="full", grade=EXH)
LN(s, "c3 (Python): log", "f32/c3.log", [E + "f32/main/c3.log"], exact=True, tier="full", grade=EXH)
LN(s, "f128_k5: (7,1,1,1), K=5 over F_128", "f32/f128_k5.log", [E + "f32/reimpl_b/f128_k5.log"], exact=True, tier="full",
   grade=SINGLE)

# =============================================================================== dimension two
s = "dim 2"
RX(s, "s4_orbits: classes = Burnside formula, 13 pairs", "dim2/s4_orbits_quick.log",
   r"\(q,m\)=\((\d+),(\d+)\): systems \d+, classes (\d+) \(Burnside formula (\d+)\), LRS classes \(s constant\) (\d+)",
   [["2", "2", "1", "1", "1"], ["2", "3", "1", "1", "1"], ["2", "4", "1", "1", "1"], ["2", "5", "2", "2", "2"],
    ["2", "7", "3", "3", "3"], ["3", "2", "1", "1", "1"], ["3", "3", "2", "2", "1"], ["3", "4", "2", "2", "1"],
    ["3", "5", "6", "6", "2"], ["4", "2", "1", "1", "1"], ["4", "3", "2", "2", "1"], ["5", "2", "1", "1", "1"],
    ["7", "2", "1", "1", "1"]], [E + "dim2/reimpl_b/s4_orbits.log"], grade="definition-level orbit count")
LN(s, "s4_orbits: log (13 of 14 pairs)", "dim2/s4_orbits_quick.log", [E + "dim2/reimpl_b/s4_orbits.log"],
   grade="definition-level orbit count")
LN(s, "lrs_dual: duals of LRS codes have constant s, 8 pairs", "dim2/lrs_dual.log", [E + "dim2/reimpl_b/lrs_dual.log"],
   exact=True, grade="explicit systems")
RX(s, "c9_checks [2]: classes by orbit enumeration = Burnside formula (15 pairs in the stored log)",
   "dim2/c9_checks_12.log", r"classes by orbit enumeration: (\d+)   Burnside formula: (\d+)",
   [[x, x] for x in ("1", "2", "3", "2", "2", "6", "2", "12", "4", "39", "9", "10", "4179", "1", "38")],
   [E + "dim2/main/c9.log"], grade="orbit enumeration on functions s")
LN(s, "c9_checks [1],[2]: log", "dim2/c9_checks_12.log", [E + "dim2/main/c9.log"],
   grade="orbit enumeration on functions s")
RX(s, "independent program thmF: orbits = formula, 14 pairs", "independent_checks/thmF.log",
   r"ORBITS \(equivalence classes\): (\d+); formula of Theorem F\(c\): (\d+); (\w+)",
   [[x, x, "MATCH"] for x in ("1", "2", "1", "1", "2", "4", "2", "6", "9", "12", "39", "10", "38", "4179")],
   grade="orbits on subspaces; lemma-free at the first four pairs")
LN(s, "s4_orbits: full log incl. (4,4)", "dim2/s4_orbits.log", [E + "dim2/reimpl_b/s4_orbits.log"], exact=True,
   tier="full", grade="definition-level orbit count")
LN(s, "c9_checks: full log (Burnside = orbit enumeration, [2])", "dim2/c9.log", [E + "dim2/main/c9.log"], exact=True,
   tier="full", grade="orbit enumeration on functions s")

# =============================================================================== classifications in dimension three
s = "dim 3 a"   # table of profiles in dimension 3
T1 = [("2", "2", "1", "0"), ("3", "2", "1", "2"), ("4", "2", "1", "0"), ("5", "2", "1", "0"), ("7", "2", "1", "0"),
      ("8", "2", "1", "0"), ("9", "2", "1", "0"), ("11", "2", "1", "0"), ("13", "2", "1", "0"), ("2", "3", "2", "0"),
      ("3", "3", "2", "0"), ("4", "3", "2", "4"), ("5", "3", "2", "0"), ("2", "4", "2", "0"), ("3", "4", "2", "0"),
      ("2", "5", "4", "8"), ("2", "6", "2", "0")]
RX(s, "table of profiles in dim 3, c2_dim3_ext: (q,m) -> LRS / other, 17 cells", "dim3_table/c2_table1_quick.log",
   r"RESULT \(q,m\)=\((\d+),(\d+)\), profile \(m\^\{q-1\},1\^2\).*LRS-type: (\d+); others: (\d+)", [list(t) for t in T1],
   [E + "dim3_table/main/c2_small.log", E + "dim3_table/main/c2_more.log", E + "dim3_table/main/c2_more2.log"],
   grade="normal form of Thm C; see README for the status of each cell")
LN(s, "table of profiles in dim 3, c2_dim3_ext: log", "dim3_table/c2_table1_quick.log",
   [E + "dim3_table/main/c2_small.log", E + "dim3_table/main/c2_more.log", E + "dim3_table/main/c2_more2.log"],
   grade="normal form of Thm C")
# (classify31.py prints a label of the working copy in front of 'normal forms': matched by \S+ below)
RX(s, "table of profiles in dim 3, classify31 (lemma-free): LRS, TM-only, LRS&TM, other", "dim3_table/classify31.log",
   r"\(q,m\)=\((\d+),(\d+)\): normalised systems \d+ = \d+ x \(Q-1\)  -> \S+ 'normal forms': LRS (\d+), "
   r"TM-only (\d+), LRS&TM (\d+), other (\d+)", None, [E + "dim3_table/reimpl_b/classify31.log"],
   grade="lemma-free re-implementation, 9 cells")
LN(s, "table of profiles in dim 3, classify31: log", "dim3_table/classify31.log", [E + "dim3_table/reimpl_b/classify31.log"], exact=True,
   grade="lemma-free re-implementation, 9 cells")
RX(s, "m = 2 cells, c7_m2_criterion: normal forms for q=3,4,5,7,8", "dim3_table/c7.log",
   r"^q=\d+: solutions \(d_1 = 1\): (\d+), of which d_n \* n constant \(LRS\): (\d+)",
   [["3", "1"], ["1", "1"], ["1", "1"], ["1", "1"], ["1", "1"]], [E + "dim3_table/main/c7.log"],
   grade="second program sharing srk.py with the first")
RX(s, "c5_bruteforce pts q=3: systems with 2 / 3 points", "dim3_table/c5_pts_q3.log",
   r"RESULT pts q=3 npts=(\d): .*\(definition\): (\d+)", [["2", "1944"], ["3", "0"]], [E + "dim3_table/main/c5.log"],
   grade="definition-level brute force")
RX(s, "table of profiles in dim 3, cell (3,4) with the lemma-free code", "dim3_table/classify31_cell_3_4.log",
   r"\(q,m\)=\(3,4\): normalised systems (\d+) = 2 x \(Q-1\)  -> \S+ 'normal forms': LRS (\d+), TM-only (\d+), "
   r"LRS&TM (\d+), other (\d+)", [["160", "2", "0", "0", "0"]],
   [E + "dim3_table/reimpl_b/classify31_cell_3_4.log"], tier="full", grade="lemma-free re-implementation")
T1L = [("16", "2", "1", "0"), ("17", "2", "1", "0"), ("2", "7", "6", "12"), ("7", "3", "2", "0"), ("3", "5", "4", "0")]
RX(s, "table of profiles in dim 3, c2_dim3_ext: long cells (16,2) (17,2) (2,7) (7,3) (3,5)", "dim3_table/c2_table1_long.log",
   r"RESULT \(q,m\)=\((\d+),(\d+)\), profile \(m\^\{q-1\},1\^2\).*LRS-type: (\d+); others: (\d+)",
   [list(t) for t in T1L], [E + "dim3_table/main/c2_more2.log", E + "dim3_table/main/c2_more3.log"], tier="full",
   grade=SINGLE + " except (2,7)")
LN(s, "c2_validate_all (summary lines)", "dim3_table/c2_validate_all.log",
   [E + "dim3_table/main/c2_validate_all.log"], only=r"^RESULT|validated from the definition", tier="full",
   grade=CTRL)
RX(s, "c5_bruteforce pts q=4", "dim3_table/c5_pts_q4.log",
   r"RESULT pts q=4 npts=(\d): .*\(definition\): (\d+)", [["2", "3840"], ["3", "0"]],
   [E + "dim3_table/main/c5_q4.log"], tier="full", grade="definition-level brute force")
s = "dim 3 b"   # q-1 blocks of rank 2 in dimension 3, no points
RX(s, "rank-2 blocks in dim 3, c6_pure_dim3 q=4: systems; concurrent+ext2 / non-concurrent", "dim3_table/c6_q4.log",
   r"(?:with q-1 Baer sublines: (\d+)|\('(?:non-)?concurrent', \d, '(?:no-)?ext2'\)  count (\d+))",
   [["7", ""], ["", "5"], ["", "2"]], [E + "dim3_table/main/c6_q4.log"], grade="two programs")
LN(s, "rank-2 blocks in dim 3, c6_pure_dim3 q=4: log", "dim3_table/c6_q4.log", [E + "dim3_table/main/c6_q4.log"], exact=True,
   grade="two programs")
LN(s, "rank-2 blocks in dim 3, pure_dim3 q=3 (972 compatible sublines)", "dim3_table/pure_dim3_q3.log",
   [E + "dim3_table/reimpl_b/pure_dim3.log"], grade=EXH + " (B_1 fixed)")
RX(s, "rank-2 blocks in dim 3, pure_dim3 q=4: compatible / triples / per-B_2 split", "dim3_table/pure_dim3.log",
   r"(?:sublines compatible with B_1: (9216)|MSRD systems of 3 sublines containing B_1: (\d+)|per B_2: .*: (\{.*\}))",
   [["9216", "", ""], ["", "32256", ""], ["", "", "{(5, 2): 9216}"]], [E + "dim3_table/reimpl_b/pure_dim3.log"],
   tier="full", grade=EXH + " (B_1 fixed)")
RX(s, "rank-2 blocks in dim 3, c6_pure_dim3 q=5: systems; all concurrent+ext2", "dim3_table/c6_q5.log",
   r"(?:with q-1 Baer sublines: (\d+)|\('concurrent', 2, 'ext2'\)  count (\d+))", [["9", ""], ["", "9"]],
   [E + "dim3_table/main/c6_q5.log"], tier="full", grade=SINGLE + " for the split")
s = "dim 4"     # q blocks of rank 2 in dimension 4
RX(s, "q rank-2 blocks in dim 4, c1_fullq_dim4 q=4: candidates / MSRD systems", "dim3_table/c1_q4.log",
   r"RESULT q=4: candidates passing the necessary conditions: (\d+); MSRD systems \(definition\): (\d+)",
   [["25", "0"]], [E + "dim3_table/main/c1_q4.log"], grade="confirmed by a second program by another route")
RX(s, "q rank-2 blocks in dim 4, full4_q4 (other route): four-block systems, 2 points", "dim3_table/full4_q4.log",
   r"MSRD systems with four blocks \(2,2,2,2\) in dimension 4: (\d+)", ["0", "0"],
   [E + "dim3_table/reimpl_b/full4_q4.log"], grade="lift over 256 maps, all 4369 hyperplanes")
LN(s, "q rank-2 blocks in dim 4, full4_q4: log", "dim3_table/full4_q4.log", [E + "dim3_table/reimpl_b/full4_q4.log"], exact=True,
   grade="lift over 256 maps")
RX(s, "q rank-2 blocks in dim 4, c1b_fullq_dim4 q=5: candidates / MSRD systems", "dim3_table/c1b_q5.log",
   r"RESULT q=5: single-block candidates in total (\d+); MSRD systems with q blocks \(definition\): (\d+)",
   [["1216", "0"]], [E + "dim3_table/main/c1b_q5.log"], grade=SINGLE)
LN(s, "q rank-2 blocks in dim 4, c1b q=5 'three' (sanity: 7 three-block systems)", "dim3_table/c1b_q5_three.log",
   [E + "dim3_table/main/c1b_q5_three.log"], exact=True, grade=CTRL)
LN(s, "q rank-2 blocks in dim 4, full4_control (positive control of the lift)", "dim3_table/full4_control.log",
   [E + "dim3_table/reimpl_b/full4_control.log"], exact=True, tier="full", grade=CTRL)

# =============================================================================== further computations (single line of programs)
s = "further"
FUR = E + "further_computations/out/"
QUAD = {  # (p,e,m): (q, m, candidates, solutions, joined, stored first-run log, tier)
    (3, 1, 4): ("160", "2", "0", "quad4_3_1_4.log", "quick"), (2, 2, 4): ("1360", "4", "0", "quad4_2_2_4.log", "quick"),
    (3, 1, 5): ("17424", "4", "0", "quad4_3_1_5.log", "quick"),
    (2, 2, 5): ("196416", "24", "48", "quad4_2_2_5.log", "quick"),
    (5, 1, 5): ("1012176", "28", "32", "quad4_5_1_5.log", "quick"),
    (7, 1, 5): ("10083600", "52", "96", "quad4_7_1_5_skip0.log", "quick"),
    (3, 1, 7): ("983700", "6", "0", "quad4_3_1_7_skip1.log", "quick"),
    (3, 1, 8): ("472320", "4", "0", "quad4_3_1_8.log", "quick"),
    (3, 1, 9): ("8856900", "6", "0", "quad4_3_1_9_skip0.log", "quick"),
    (3, 1, 10): ("4251456", "4", "0", "quad4_3_1_10_skip0.log", "quick"),
    (2, 3, 5): ("24266304", "72", "144", "quad4_2_3_5_skip0.log", "full"),
    (3, 2, 5): ("52080336", "76", "128", "quad4_3_2_5_skip0.log", "full"),
    (2, 2, 7): ("19659600", "36", "72", "quad4_2_2_7_skip0.log", "full"),
    (5, 1, 7): ("158201100", "42", "48", "quad4_5_1_7_skip0.log", "full"),
    (11, 1, 5): ("187848720", "100", "192", "quad4_11_1_5_skip0.log", "full"),
    (2, 2, 9): ("314571600", "36", "72", "quad4_2_2_9_skip0.log", "full"),
    (3, 1, 11): ("717441300", "10", "0", "quad4_3_1_11_skip0.log", "full"),
    (2, 2, 10): ("201326400", "8", "0", "quad4_2_2_10_skip0b.log", "full"),
    (13, 1, 5): ("539115984", "124", "224", "quad4_13_1_5_skip0b.log", "full"),
}
for (p, e, m), (cand, sol, joined, reflog, tier) in QUAD.items():
    RX(s, f"quad4 (q,m)=({p ** e},{m}): candidates, solutions, joined, consistent, k=4",
       f"further_computations/quad4_{p}_{e}_{m}_skip0.log",
       r"# step 1: dimension-3 pairs: candidates (\d+), solutions (\d+)\n(?:CERT .*\n)*# step 2: joined candidates (\d+), "
       r"pairwise-consistent (\d+); step 3: two-block systems in dimension 4: (\d+)", [[cand, sol, joined, "0", "0"]],
       [FUR + reflog], tier=tier,
       grade="independent code (bf)" if (p, e, m) == (3, 1, 5) else SINGLE + ", >= 2 stored runs")
RX(s, "bf mode 3 (independent pair list), (3,5)", "further_computations/bf3_3_1_5.log",
   r"# candidates (\d+), solutions (\d+)", [["17424", "4"]], [FUR + "bf3_3_1_5.log"], grade="independent code")
RX(s, "bf mode 3 (independent pair list), (4,5)", "further_computations/bf3_2_2_5.log",
   r"# candidates (\d+), solutions (\d+)", [["196416", "24"]], [FUR + "bf3_2_2_5.log"], tier="full",
   grade="independent code")
RX(s, "bf mode 4, (3,5): normal forms / solutions", "further_computations/bf4_3_1_5.log",
   r"# candidates (\d+), solutions (\d+)", [["8433216", "0"]], [FUR + "bf4_3_1_5.log"], tier="full",
   grade="independent code")
LN(s, "bf mode 4, (3,5): log", "further_computations/bf4_3_1_5.log", [FUR + "bf4_3_1_5.log"], exact=True, tier="full",
   grade="independent code")
RX(s, "bf mode 3, (3,7)", "further_computations/bf3_3_1_7.log", r"# candidates (\d+), solutions (\d+)",
   [["983700", "6"]], [FUR + "bf3_3_1_7.log"], tier="full", grade="independent code")
RX(s, "bf mode 3, (5,5)", "further_computations/bf3_5_1_5.log", r"# candidates (\d+), solutions (\d+)",
   [["1012176", "28"]], [FUR + "bf3_5_1_5.log"], tier="full", grade="independent code")
s = "lemma"
LN(s, "gfcheck (Lemma L): (2,3) (3,3) (2,4)", "further_computations/gfcheck.log", [FUR + "gfcheck.log"],
   grade="exhaustive, single line of programs")
LN(s, "gfcheck (Lemma L): (4,3)", "further_computations/gfcheck_2_2_3.log", [FUR + "gfcheck.log"], tier="full",
   grade="exhaustive, single line of programs")
LN(s, "gfcheck (Lemma L): (2,5)", "further_computations/gfcheck_2_1_5.log", [FUR + "gfcheck_2_1_5.log"], exact=True,
   grade="exhaustive, single line of programs")
s = "F_32"
RX(s, "validate.c on the F_32 system: weight distribution", "further_computations/anchor_f32.log",
   r"weight distribution \(number of non-zero codewords\): (.*\S)", ["6: 29915 7: 163370 8: 586210 9: 269080"],
   [FUR + "anchor_f32.log"], grade="exhaustive, single line of programs")
LN(s, "gen_sys: system file of the F_32 code identical to the stored one", "further_computations/sys_f32_k4.txt",
   [FUR + "sys_f32_k4.txt"], exact=True, log="further_computations/anchor_f32.log", grade="input file")
s = "further"
LN(s, "bfq2 m=3", "further_computations/bfq2_m3.log", [FUR + "bfq2_m3.log"], exact=True, grade="definition-level, single line of programs")
LN(s, "bfq2 m=4", "further_computations/bfq2_m4.log", [FUR + "bfq2_m4.log"], exact=True, grade="definition-level, single line of programs")


# =============================================================================== supplementary checks
# programs behind individual sentences of the paper; README.md, "Supplementary checks", says which sentence each supports
s = "suppl."
SE = "supplementary_checks/expected/"
P1, P2 = "supplementary_checks/code/", "supplementary_checks/code2/"
DEF = "exhaustive, from the definition"
for cell, f, vals in (("(3,4,3)", "thmA_k3_q3_m4", ["70560", "128640", "0"]), ("(2,6,3)", "thmA_k3_q2_m6", ["126", "124", "0"])):
    RX(s, f"thmA_k3 {cell}: scattered with zero x-coefficient / after pruning / MSRD systems", P1 + f + ".log",
       r"scattered \(set S\): (\d+)\n(?:.*\n)*?candidates passing the pruning.*: (\d+)\n"
       r"MSRD systems \(complete test on all hyperplanes\): (\d+)", [vals], [SE + "code/" + f + ".log"],
       grade=DEF + ", lemma-free")
    LN(s, f"thmA_k3 {cell}: log", P1 + f + ".log", [SE + "code/" + f + ".log"], exact=True, grade=DEF + ", lemma-free")
RX(s, "thmA_k3 small cells and controls: (q,m) -> MSRD systems", P1 + "thmA_k3_small.log",
   r"\(q,m,k\) = \((\d),(\d),3\)(?:.*\n)*?MSRD systems \(complete test on all hyperplanes\): (\d+)",
   [["2", "2", "96"], ["3", "2", "15552"], ["2", "3", "0"], ["3", "3", "0"], ["2", "4", "0"], ["2", "5", "0"]],
   [SE + "code/thmA_k3_small.log"], grade=DEF + "; (2,2), (3,2) positive controls")
LN(s, "thmA_k3 small cells and controls: log", P1 + "thmA_k3_small.log", [SE + "code/thmA_k3_small.log"], exact=True,
   grade=DEF)
RX(s, "a1_cor610: hyperplane histogram and codeword weight distribution of (5,1^4), k=4", P1 + "a1_cor610.log",
   r"hyperplane-weight histogram of \(5,1\^4\), k = 4: (\[.*?\]) ; codeword weight distribution .*: (\[.*\])",
   [["[(0, 8680), (1, 18910), (2, 5270), (3, 965)]", "[(6, 29915), (7, 163370), (8, 586210), (9, 269080)]"]],
   [SE + "code/a1_cor610.log"], grade=DEF + " (all hyperplanes)")
RX(s, "a1_cor610: profile, k -> M(n), bound of Cor. 6.10 of the source, attained", P1 + "a1_cor610.log",
   r"^\((5(?:, 1)+)\) \| (\d) \| \d+ \| \d \| (\d+) \| \d \| (\d+) \| (.*)$",
   [["5, 1, 1, 1", "4", "34", "35", "not attained (slack 1)"], ["5, 1, 1, 1, 1", "4", "35", "35", "EQUALITY"],
    ["5, 1, 1, 1, 1", "5", "35", "35", "EQUALITY"], ["5, 1, 1, 1, 1, 1", "5", "36", "36", "EQUALITY"]],
   [SE + "code/a1_cor610.log"], grade="exact (definition of lambda_j)")
LN(s, "a1_cor610: log", P1 + "a1_cor610.log", [SE + "code/a1_cor610.log"], exact=True, grade=DEF)
RX(s, "a1_cor610 full: G_5 with 5 points: max weight, d, Singleton bound, MSRD", P1 + "a1_cor610_full.log",
   r"G_5 with 5 points: N = 10, max hyperplane weight = (\d), d = (\d), Singleton = (\d), MSRD: (\w+)",
   [["4", "6", "6", "True"]], [SE + "code/a1_cor610_full.log"], grade=DEF + " (all hyperplanes)")
LN(s, "a1_cor610 full: log (the stored log predates the last line of the script)", P1 + "a1_cor610_full.log",
   [SE + "code/a1_cor610_full.log", SE + "code/a1_cor610.log"], grade=DEF)
RX(s, "a2_reduction: cases / mismatches", P1 + "a2_reduction.log", r"cases: (\d+) mismatches: (\d+)", [["38508", "0"]],
   [SE + "code/a2_reduction.log"], grade="arithmetic on the parameters")
LN(s, "a2_reduction: log", P1 + "a2_reduction.log", [SE + "code/a2_reduction.log"], exact=True,
   grade="arithmetic on the parameters")
LN(s, "a2_sanity_f9: no point can be added to the three-block system over F_9", P1 + "a2_sanity_f9.log",
   [SE + "code/a2_sanity_f9.log"], exact=True, grade=DEF)
RX(s, "g2_g3_f4: profiles of MSRD systems of dimension 3 over F_4 with a rank-2 block", P1 + "g2_g3_f4.log",
   r"profile \(([\d, ]+)\)  N = \d  kappa = \d  systems: (\d+)", [["2, 1", "16"], ["2, 1, 1", "48"], ["2, 2", "32"]],
   [SE + "code/g2_g3_f4.log"], grade=DEF + ", first block fixed")
LN(s, "g2_g3_f4: log", P1 + "g2_g3_f4.log", [SE + "code/g2_g3_f4.log"], exact=True, grade=DEF)
LN(s, "g5_formulas: change of basis and block scalars in the normal form", P1 + "g5_formulas.log",
   [SE + "code/g5_formulas.log"], exact=True, grade="random sample (seeded)")
RX(s, "lrs_dual TEST 3: s -> pairs tested / LRS presentations, (3,3) and (3,4)", P1 + "lrs_dual.log",
   r"TEST 3  s = (\[\d, \d\]): .*tested: (\d+), LRS presentations found: (\d+)",
   [["[1, 1]", "676", "52"], ["[1, 2]", "676", "0"], ["[1, 1]", "6400", "160"], ["[1, 3]", "6400", "0"]],
   [SE + "code/lrs_dual.log"], grade="exhaustive over generators and evaluation points")
LN(s, "lrs_dual: log (TESTS 1, 2 at six pairs (q,m); TEST 3)", P1 + "lrs_dual.log", [SE + "code/lrs_dual.log"],
   exact=True, grade="explicit systems; TEST 3 exhaustive")
RX(s, "lrs_s_classes (3,5), k=2..5: presentations w.r.t. q^4, q^2, q^3", P1 + "lrs_s_classes.log",
   r"presentations (\d+)$", ["242", "0", "0"] * 4, [SE + "code/lrs_s_classes.log"],
   grade="exhaustive over evaluation points")
LN(s, "lrs_s_classes: log", P1 + "lrs_s_classes.log", [SE + "code/lrs_s_classes.log"], exact=True,
   grade="exhaustive over evaluation points")
RX(s, "twisted: non-zero twists tested / MSRD, 12 (field, k, generator) cases", P1 + "twisted.log",
   r"eta != 0: (\d+) values, MSRD for (\d+) of them",
   [["26", "0"]] * 4 + [["15", "0"]] + [["63", "0"]] * 4 + [["80", "0"]] * 2 + [["24", "0"]], [SE + "code/twisted.log"],
   grade=DEF + " (all codewords)")
LN(s, "twisted: log", P1 + "twisted.log", [SE + "code/twisted.log"], exact=True, grade=DEF)
RX(s, "u1_w: q=3,4,5: delta tested / scattered / norm class for some pair of points", P1 + "u1_w.log",
   r"W: deltas tested \(N\(delta\) not in \{0,1\}\): (\d+); scattered: (\d+); L_W a norm class w.r.t. some pair of "
   r"outside points: (\d+)", [["40", "40", "0"], ["170", "170", "0"], ["6", "6", "0"]], [SE + "code/u1_w.log"],
   grade=DEF + "; q=5: two delta per norm value")
LN(s, "u1_w: log", P1 + "u1_w.log", [SE + "code/u1_w.log"], exact=True, grade=DEF)
RX(s, "lprime_count34: (q,m) -> scattered with zero x-coefficient / monomials", P2 + "lprime_count34.log",
   r"\(q,m\)=\((\d),(\d)\): scattered with zero x-coefficient (\d+); monomials (\d+)",
   [["3", "3", "390", "52"], ["4", "3", "2772", "126"], ["5", "3", "11780", "248"], ["3", "4", "70560", "160"]],
   [SE + "code2/lprime_count34.log"], grade="exhaustive, second program")
LN(s, "lprime_count34: log", P2 + "lprime_count34.log", [SE + "code2/lprime_count34.log"], exact=True,
   grade="exhaustive, second program")
RX(s, "lprime full: (q,m) -> tuples satisfying the hypothesis / not of the claimed form", P2 + "lprime_full.log",
   r"FULL \(q,m\)=\((\d),(\d)\).*satisfying H: (\d+); not of the claimed form: (\d+);.*; (OK|MISMATCH)",
   [["2", "2", "12", "0", "OK"], ["2", "3", "112", "0", "OK"], ["3", "2", "288", "0", "OK"],
    ["4", "2", "12000", "0", "OK"], ["2", "4", "480", "0", "OK"], ["3", "3", "36504", "0", "OK"]],
   [SE + "code2/lprime_full.log"], grade="exhaustive, no reduction")
LN(s, "lprime full: log", P2 + "lprime_full.log", [SE + "code2/lprime_full.log"], exact=True,
   grade="exhaustive, no reduction")
RX(s, "lprime reduced, 9 pairs (q,m): tuples not of the claimed form", P2 + "lprime_reduced.log",
   r"not of the claimed form: (\d+);.*; (OK|MISMATCH)", [["0", "OK"]] * 9, [SE + "code2/lprime_reduced.log"],
   grade="exhaustive up to translation")
LN(s, "lprime reduced: log (the stored run stops with an error at the tenth pair, (3,4))", P2 + "lprime_reduced.log",
   [SE + "code2/lprime_reduced.log"], grade="exhaustive up to translation")
RX(s, "a5_f1_search: (q,m), s -> (generator, points) tried / LRS presentations of the dual", P2 + "a5_f1_search.log",
   r"\(q,m\)=\((\d),(\d)\) s=(\([\d, ]+\)): \(sigma',a''\) tried (\d+); LRS presentations of the dual \(dim n-2\): (\d+)",
   [["3", "3", "(1, 1)", "676", "52"], ["3", "3", "(2, 2)", "676", "52"], ["3", "3", "(1, 2)", "676", "0"],
    ["3", "3", "(2, 1)", "676", "0"], ["2", "3", "(1,)", "14", "14"], ["2", "3", "(2,)", "14", "14"],
    ["4", "3", "(1, 1, 1)", "111132", "126"], ["4", "3", "(1, 1, 2)", "111132", "0"],
    ["4", "3", "(1, 2, 2)", "111132", "0"], ["3", "4", "(1, 1)", "6400", "160"], ["3", "4", "(1, 3)", "6400", "0"]],
   [SE + "code2/a5_f1_search.log"], grade="exhaustive, second program (supersedes TEST C of a5_dual)")
LN(s, "a5_f1_search: log", P2 + "a5_f1_search.log", [SE + "code2/a5_f1_search.log"], exact=True,
   grade="exhaustive, second program")
LN(s, "a5_dual: TESTS A, B (dual = LRS code); TEST C (one representative per norm class: see README)",
   P2 + "a5_dual.log", [SE + "code2/a5_dual.log"], exact=True, grade="random sample (seeded); TEST C superseded")
RX(s, "a3_f4_dim3: profiles of MSRD systems of dimension 3 over F_4 with a rank-2 block (no reduction)",
   P2 + "a3_f4_dim3.log", r"^   \(([\d, ]+)\) (\d+)$", [["2, 1", "30240"], ["2, 1, 1", "272160"], ["2, 2", "30240"]],
   [SE + "code2/a3_f4_dim3.log"], grade=DEF + ", no symmetry reduction")
LN(s, "a3_f4_dim3: log", P2 + "a3_f4_dim3.log", [SE + "code2/a3_f4_dim3.log"], exact=True, grade=DEF)
LN(s, "a4_ghost: q = 2, definition = kernel criterion, 10 cells (m,k)", P2 + "a4_ghost.log",
   [SE + "code2/a4_ghost.log"], exact=True, grade=DEF)
RX(s, "a2_params: mismatches of the two wordings of clause (a) (a1_amend: K <= qm-1; a1_fixed: K <= qm)",
   P2 + "a2_params.log", r"^(a1_\w+) mismatches: (\d+)", [["a1_amend", "1660"], ["a1_fixed", "0"]],
   [SE + "code2/a2_params.log"], grade="arithmetic on the parameters")
LN(s, "a2_params: log (97850 cases)", P2 + "a2_params.log", [SE + "code2/a2_params.log"], exact=True,
   grade="arithmetic on the parameters")


# ----------------------------------------------------------------------------------------------- evaluation
def evaluate(c):
    """returns (status, produced_value, expected_value_text)"""
    prod = os.path.join(OUT, c["prod"])
    if not os.path.exists(prod):
        return "missing", "", ""
    if c["kind"] == "json":
        try:
            val = strip_keys(dig(json.load(open(prod)), c["path"]), c["ignore"])
        except (KeyError, IndexError, ValueError) as ex:
            return "MISMATCH", f"unreadable: {ex!r}", ""
        ok, exp_txt = True, []
        if c["expect"] is not None:
            ok &= val == c["expect"]
            exp_txt.append(short(c["expect"], 40))
        if c["ref"]:
            ref = strip_keys(dig(json.load(open(os.path.join(ROOT, c["ref"]))), c["path"]), c["ignore"])
            ok &= val == ref
            exp_txt.append("= stored " + os.path.basename(c["ref"]))
        return ("match" if ok else "MISMATCH"), short(val, 44), "; ".join(exp_txt)
    if c["kind"] == "sha":
        h = hashlib.sha256(open(prod, "rb").read()).hexdigest()
        return ("match" if h == c["expect"] else "MISMATCH"), h[:16] + "...", c["expect"][:16] + "..."
    text = read(prod)
    reftexts = [read(os.path.join(ROOT, r)) for r in c["refs"]]
    if c["kind"] == "re":
        got = [list(m) if isinstance(m, tuple) else m for m in re.findall(c["regex"], text, re.M)]
        ok = bool(got)
        exp_txt = []
        if c["expect"] is not None:
            ok &= got == c["expect"]
            exp_txt.append(short(c["expect"], 40))
        if reftexts:
            refgot = []
            for t in reftexts:
                refgot += [list(m) if isinstance(m, tuple) else m for m in re.findall(c["regex"], t, re.M)]
            ok &= all(g in refgot for g in got)
            exp_txt.append("in stored log")
        return ("match" if ok else "MISMATCH"), short(got, 44), "; ".join(exp_txt)
    if c["kind"] == "lines":
        a = norm_lines(text)
        if c["only"]:
            a = [x for x in a if re.search(c["only"], x)]
        if c["skip"]:
            a = [x for x in a if not re.search(c["skip"], x)]
        refs = [norm_lines(t) for t in reftexts]
        pool = set(x for r in refs for x in r)
        nok = sum(1 for x in a if x in pool)
        ok = bool(a) and nok == len(a)
        if c["exact"]:
            ok &= a == refs[0]
        return ("match" if ok else "MISMATCH"), f"{nok}/{len(a)} lines" + (" (whole log)" if c["exact"] else ""), \
            "= stored " + ", ".join(os.path.basename(r) for r in c["refs"])
    raise ValueError(c["kind"])


def timing(c):
    """(seconds, command) summed over the lines of the .time file of the log that produced this row."""
    p = os.path.join(OUT, c["log"] + ".time")
    if not os.path.exists(p):
        return None, ""
    tot, cmds = 0.0, []
    for ln in open(p):
        parts = ln.rstrip("\n").split("\t")
        if len(parts) >= 3:
            tot += float(parts[0].split()[0])
            cmds.append(parts[2])
    return tot, cmds


def main():
    global OUT
    args = sys.argv[1:]
    full = "--full" in args
    md = "--markdown" in args
    if "--out" in args:
        OUT = os.path.abspath(args[args.index("--out") + 1])
    rows, bad, missing, notrun, nmatch = [], 0, 0, 0, 0
    for c in CHECKS:
        status, got, exp = evaluate(c)
        if status == "missing":
            if c["tier"] == "quick" or (full and c["tier"] == "full"):
                status = "MISSING"
                missing += 1
            else:
                status = "not run"
                notrun += 1
        elif status == "MISMATCH":
            bad += 1
        else:
            nmatch += 1
        rows.append((c, status, got, exp))
    if md:
        print("| part | what is compared | command(s) | produced | expected | time | grading | status |")
        print("|---|---|---|---|---|---|---|---|")
        for c, status, got, exp in rows:
            t, cmds = timing(c)
            cmd = "<br>".join(f"`{x}`" for x in (cmds[:2] + ([f"… ({len(cmds)} commands, see Makefile)"] if len(cmds) > 2 else []))) if cmds else ""
            print(f"| {c['sec']} | {c['what']} | {cmd} | {got.replace('|', '/')} | {exp.replace('|', '/')} | "
                  f"{'' if t is None else f'{t:.1f} s'} | {c['grade']} | {status} |")
    else:
        w = (8, 66, 46, 44, 8)
        print(f"{'part':<{w[0]}} {'what is compared':<{w[1]}} {'produced':<{w[2]}} {'expected':<{w[3]}} {'status':<{w[4]}}")
        print("-" * (sum(w) + 4))
        for c, status, got, exp in rows:
            print(f"{c['sec']:<{w[0]}} {short(c['what'], w[1]):<{w[1]}} {short(got, w[2]):<{w[2]}} "
                  f"{short(exp, w[3]):<{w[3]}} {status:<{w[4]}}")
        print("-" * (sum(w) + 4))
    print(f"\nrows: {len(rows)}   match: {nmatch}   MISMATCH: {bad}   MISSING: {missing}   "
          f"not run (long runs, not part of make quick): {notrun}", file=sys.stderr if md else sys.stdout)
    return 1 if (bad or missing) else 0


if __name__ == "__main__":
    sys.exit(main())
