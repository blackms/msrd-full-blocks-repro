# Reproducibility package — MSRD codes next to q − 1 full blocks

Programs, build rules, stored outputs and a checker for every computational statement of the paper: the section
"Computations", the section "Further computations" (a single line of programs, kept apart), and the supplementary
checks behind individual sentences of the other sections. All arithmetic is exact (finite-field tables, integers);
no result depends on floating point, on random sampling (where a script samples, the seed is fixed and stated below)
or on the number of threads.

```
make quick                 # ≈ 19 min on one core; builds everything it needs
python3 check_outputs.py   # compares out/ with the stored outputs and with the numbers below; exit code 0 = all match
```

Reference run of these two commands (interpreter of §1 first on `PATH`) from a clean copy of the package:
**1124.3 s (18 min 44 s) wall-clock for `make quick`; `check_outputs.py`: 279 rows, 216 match, 0 mismatch,
0 missing** (63 further rows belong to the long runs of §5 and are listed as "not run"). The table printed
by that run (with every command line and its time) is stored in `expected/reference_run/check_outputs_quick.md`,
the timing files in `expected/reference_run/times_quick.tsv`.

Every record file from which the paper's numbers are read is contained in the package; `tools/check_records_closure.py`
verifies this (§8).

## 0. Layout

| path | content | part of the paper |
|---|---|---|
| `lemma/` | the lemma on partitions of the projective line: `theory/`, `reimpl_a/`, `reimpl_b/` | "Computations", subsection "The lemma" |
| `m2_search/` | Problem 6.16 for m = 2: `code/` (programs A, B, C), `FORMULATION.md`, `RESULTS.md`, `reimpl_a/`, `theory/` | subsection "Problem 6.16 for m = 2" (the exhaustive searches for m = 2 and their two tables) |
| `thmA_cells/` | Theorem A and Theorem B(i), the cells that could be searched: `reimpl_b/`, `reimpl_a/` | subsection "Cells of the companion theorem" |
| `dim3_table/` | dimension 3 (and 4) with points, Theorems C, D: `main/`, `reimpl_b/` | subsections "Normal form and points" and "Computed classifications in dimension three" (Table of profiles in dimension 3) |
| `f32/` | Theorem E, the code over F_32, the Computation "q = 2, m ≤ 11": `cex_f32.py`, `main/`, `reimpl_b/` | subsection "The code over F_32" |
| `dim2/` | Theorem F (classes in dimension 2): `main/`, `reimpl_b/` | subsection "Dimension two" |
| `independent_checks/` | an independent re-implementation in C (own field layer, definitions only), its logs, `NOTE.md` | the same subsections |
| `supplementary_checks/` | programs behind individual sentences, tables and macros outside the tables above: `code/`, `code2/` (second programs), `expected/` | see §4.9 |
| `further_computations/` | **computations reported in the section "Further computations" of the paper (single line of programs)**, kept apart (`code/`, own `README.md`) | section "Further computations" and its table |
| `expected/` | stored outputs (logs, JSON summaries), same sub-directories; `reference_run/` = tables and timings of the reference run of `make quick` and of the long runs that were re-run; `PATH_SCRUB.md` = list of the stored outputs in which a local directory prefix was replaced by `<root>` | |
| `tools/` | `run.sh` (logging/timing wrapper used by the Makefile), `run_cells.py` (runs selected cells of a script without editing it), `check_records_closure.py` (§8) | |
| `Makefile`, `check_outputs.py`, `MANIFEST.sha256` | build and run rules; comparison; sha256 of every file of the package | |

Sub-directories of a claim: `theory/` = scripts written together with the proofs; `main/` (for `m2_search`: `code/`)
= the programs that produced the tables and counts; `reimpl_a/`, `reimpl_b/` = two independent re-implementations
(each with its own field code, see §6). A "second program" below always means a program that shares no module with
the first.

`make` writes binaries to `build/` and outputs to `out/<claim>/`; nothing else is written. Each directory of
programs contains the support modules its scripts import (`gf.py`, `srk.py`, `core.py`, `ff.py`, `gfq.py`, …), so
every script runs as `python3 path/to/script.py …` from any working directory; copies of one module in several
directories are byte-identical (same sha256 in the manifest).

Names used by the programs and their outputs: "Lemma L" = the lemma of the section "A lemma on partitions of the
projective line"; "Corollary L′" = the q-ary statement of the remark that follows it; "Lemma D" = the Dickson
criterion of the appendix "Proof of the lemma"; "Lemma T" = the lemma on tangent hyperplanes of the appendix on
m = 2; "Cor. B′" = the corollary "full blocks"; "Cor. A.3" = the corollary "mixed profiles with at least q full
blocks"; "Cor. F.1" = the corollary "q − 1 full blocks, dimension 2 and codimension 2"; "the source" =
arXiv:2610.23633v1, whose numbering is used for Problem 6.16, Cor. 6.10, Thm 6.18, Rem. 6.19.

## 1. Environment of the reference run

| | |
|---|---|
| OS | Ubuntu 26.10, Linux 7.3.0-10-generic, x86_64 (AMD EPYC 9455) |
| C compiler | gcc (Ubuntu 15.3.0-4ubuntu1) 15.3.0 |
| make | GNU Make 4.4.1 |
| Python | CPython 3.12.16 |
| numpy | 2.5.5 |
| scipy | 1.18.1 (used only by `m2_search/code/searchB.py` in orbit mode and `runC_codeword.py`: connected components) |
| memory | peak ≈ 2.7 GB in `make quick` (`classify31.py`), 2.1 GB for the q = 9 orbit run; long runs: 4.4 GB (`f128_k5.py`), 8.8 GB (q = 11 orbit run) |

Other interpreters: `make quick PY=python3.x` (give a command name, not an absolute path, if the command lines
recorded in `out/**/*.time` are to stay free of local paths). No network access, no data files other than the package.

## 2. Build flags

Every C program is built by the Makefile with **`gcc -O2`** (`CFLAGS`); the programs of `further_computations/` with
`gcc -O2 -fopenmp … -lm` and `supplementary_checks/code/thmA_k3.c` with `gcc -O2 -fopenmp` (only `bf.c`, `quad4.c`
and `thmA_k3.c` contain OpenMP pragmas; `OMP_NUM_THREADS` defaults to 1 in the Makefile). All times in this file
were measured with these flags on one core. Stored timings that were obtained otherwise:

- the unreduced q = 8 run of the m = 2 search (22 190 CPU-seconds) used a binary built with `-O3 -march=native`
  (`make build/msrdA_fast`); `m2_search/RESULTS.md` states that this build was checked equal to the `-O2` build on a
  q = 7 slice. The q = 3, 4, 5, 7 runs and all orbit runs used `-O2`;
- the build flags of the stored binaries of `further_computations/` were not recorded, and those runs used several
  OpenMP threads; e.g. `bf 4 3 1 5 0` has a stored time of 17.4 s and takes 94 s here (`-O2`, one thread);
- the stored runs of `thmA_k3` used 3 and 4 OpenMP threads (the `time` lines of their logs).

Flags and thread counts change no count: every number compared by `check_outputs.py` is identical.

## 3. What was changed with respect to the working copies

Sources are copies of the working copies in which the computations were made; no binary and no `__pycache__` is
included. The edits are the following (everything else is byte-identical to the working copies):

| file | change | effect on outputs |
|---|---|---|
| `m2_search/code/run_full_par.sh`, `run_orbit.sh`, `run_q5.sh` | absolute paths of the working directory and of the interpreter removed: output directory = optional last argument (default `out/m2_search/` of the package), `BIN` and `PY` from the environment | none (same command lines are issued) |
| `m2_search/code/canon_hash.py`, `check_partials.py`, `aggregate.py` | input files are read from the directory of the `out.json` argument (was: `../out/` relative to the current directory, resp. to the script) — one line each, marked `# packaging change` | none: sha256 of the three canonical lists and all JSON fields equal to the stored ones (rows "canonical list", "A vs B", "largest sets" of the checker) |
| `f32/main/c8_verify_cex.c` | argument check + usage message at the top of `main` (the stored program read `argv[1]` unconditionally and crashed without arguments) — 8 lines, marked `packaging change`; **no line of the computation touched** | none: `out/f32/c8.log` is identical to the stored `c8.log` for all nine systems (row "c8 (C): log") |
| the 16 Python programs of `supplementary_checks/code/`, `code2/` (all files except the modules `ff.py`, `gfq.py`, `a5_dual_lib.py`) | a usage block of 4 lines before the first import, marked `packaging change`: `-h` / `--help` prints the usage line and exits; `lprime.py` (which crashed without its argument) also prints it when the argument is not `full` or `reduced`. **No line of the computation touched** | none: the 39 rows "suppl." of the checker compare the outputs with the stored logs, line for line |
| comments and docstrings of 44 source files (28 in the directories of §4.1–§4.8, 16 in `supplementary_checks/`) | wording only: references to working notes that are not part of the package, and internal labels of the working copies, were replaced by a description of the program or by the name of the file it re-implements | none. Checked mechanically for the 47 source files that differ from the working copies (these 44 and the three programs that received only a usage block): for the Python files the syntax trees with docstrings (and the usage block) removed are equal to those of the working copies; for the C files and headers the comment-stripped sources (`gcc -fpreprocessed -dD -E -P`) are equal; for the shell scripts all non-comment lines are equal |
| `m2_search/RESULTS.md` | one word of the title removed; the names of the job records in its sections 4 and 5 follow `expected/PATH_SCRUB.md` (four lines) | none (text) |
| directory names | `main/`, `reimpl_a/`, `reimpl_b/`, `independent_checks/`, `further_computations/`, `supplementary_checks/code`, `code2` are names given in this package; no program refers to a directory by name | none |
| 13 stored outputs, 6 job records | a local directory prefix replaced by `<root>`; in the job records also a project label replaced by `job` (file name and `id` field). Listed, with the sha256 of the original and of the cleaned copy, in `expected/PATH_SCRUB.md` | the lines concerned are shell timing lines, interpreter warnings, a traceback and a `command` field; the checker does not compare them |

No other line was touched. Scripts whose list of cells is hard-coded in their `__main__` block (`s2_highk.py`,
`classify31.py`, `s4_orbits.py`, `triple_construct.py`, `flock_checks.py`, `c9_checks.py`, `lprime.py`) are left as
they are; where only some cells are wanted, the Makefile calls the script's own function (`run`, `part_B`, `check1`,
`check2`, `reduced`) through `tools/run_cells.py`, which imports the script and changes nothing in it.

Two strings that the programs print were left as they are, because they are part of stored outputs: `classify31.py`
prints a label of the working copy in front of the words `'normal forms'` (they are the normal forms of the Table of
profiles in dimension 3), and `a2_params.py` prints the keys `a1_amend`, `a1_fixed` (§4.9). The stored log
`expected/f32/reimpl_b/ghost_q2.log` and four others quote, in an interpreter warning or a traceback, the name of a
sub-directory of the working copy.

## 4. One command per result

Conventions. Commands are run from the package root; `PY` = the interpreter; binaries are built by `make build`.
"time" = wall-clock of a run on one core of the machine of §1; † = not re-run for this package, time taken from the
stored log. The **target** column says which `make` target issues the command (`-full` targets are not part of
`make quick`). Grading: *exhaustive* (complete enumeration, at most with B_1 or a first block fixed by a transitive
group), *orbit-reduced* (second object restricted to computed orbit representatives), *normal form* (enumeration
inside a normal form that is a theorem of the paper), *single implementation* (one program, or several programs that
share modules), *control* (validation of a checker, not a claim).
Command lines: the stored logs do not record them (except the job records in `expected/m2_search/sentinels/`, §7 of
`m2_search/RESULTS.md` and the `time` lines of some logs of `supplementary_checks/`); they were reconstructed from
the usage strings and the log headers, and every command of the tables below that carries a measured time reproduced
its stored log line for line (timings excepted).

### 4.1 The lemma (subsection "The lemma" of "Computations")

| what | command | expected output | time | target | grading |
|---|---|---|---|---|---|
| `flock_checks.py` A, q = 2, 3, 4, 5, 7, 8, 9 | `PY lemma/theory/flock_checks.py A` | 7 lines `flocks with carriers 0,oo: 1; all centres a=0 (norm circles): True` | 0.29 s | lemma | exhaustive (exact cover) |
| `flock_checks.py` B, (2..5,2), (2..4,3), (2,4), (2,5) | `PY tools/run_cells.py lemma/theory/flock_checks.py part_B 2,2 3,2 4,2 5,2 2,3 3,3 4,3 2,4 2,5` | 9 lines `partitions … : 1; all = norm classes with every representation monomial … : True` | 0.20 s | lemma | exhaustive |
| same, all 11 pairs (adds (5,3), (3,4)) | `PY lemma/theory/flock_checks.py B` | 11 such lines = `flock_B.log` | 58 s | lemma-full | exhaustive |
| same, (2,6); (7,3), (2,7) not completed | stored only: `flock_B3.log`, `flock_B2.log` (time limit) | (2,6): one partition; the others: **no information** | † | — | — |
| `flock_checks.py` C; `minor_checks.py` | `PY lemma/theory/flock_checks.py C`; `PY lemma/theory/minor_checks.py` | logs identical to the stored ones | 0.07 s; 0.06 s | lemma | random sample, fixed seeds |
| `reimpl_a/check_L.py`, 11 of the 13 pairs | `PY lemma/reimpl_a/check_L.py 3,2 4,2 5,2 7,2 2,3 3,3 2,4`; `PY lemma/reimpl_a/check_L.py 8,2 9,2 4,3 2,5` | per pair `covers by q-1 sets (overlap allowed=True): 1; covers == [norm classes]: True; covers using a non-monomial g: 0`; last line `ALL OK` | 0.08 s; 18.5 s | lemma | exhaustive over all (q−1)-tuples |
| `reimpl_a/check_L.py`, (5,3) and (3,4) | `PY lemma/reimpl_a/check_L.py 8,2 9,2 4,3 5,3 2,5 3,4` | as above; at (3,4): `with \|V\0\|=theta: 36162 (non-monomial: 36160` | 244 s | lemma-full | exhaustive |
| `reimpl_a/check_GF.py` | `PY lemma/reimpl_a/check_GF.py` | 24 lines ending in `True`, then `ALL OK` | 0.29 s | lemma | [3], [4] exhaustive; [1], [2] random, seed 11 |
| `reimpl_b/dim2_lemma_free.py`, 9 pairs | `PY lemma/reimpl_b/dim2_lemma_free.py` | 9 × `exact covers of F^* by q-1 scattered sets: 1` and `all monomial with gcd(s,m)=1: True` | 6.9 s | lemma | exhaustive, lemma-free |
| independent program `lemmaL`, 14 pairs | `build/independent/lemmaL p n e` for (2,2), (2,3), (2,4), (2,5), (3,2), (3,3), (3,4), (4,2), (4,3), (5,2), (5,3), (7,2), (8,2), (9,2) | 14 × `VERDICT: LEMMA L HOLDS at this (q,m)` | 3.2 s | lemma | exhaustive over all q-polynomials, lemma-free |
| independent program `lemmaL`, (2,6) | `build/independent/lemmaL 2 6 1` | `independent_checks/logs/lemmaL_2_6.log` | † 1738 s | lemma-full | exhaustive |
| `further_computations/code/gfcheck.c`, (2,3), (3,3), (2,4), (2,5) | `build/further/gfcheck 2 1 3`, `… 3 1 3`, `… 2 1 4`, `… 2 1 5` | `lemma VERIFIED for (q,m) = …` | 0.01 s; 2.6 s | further | exhaustive, single line of programs |
| same, (4,3); (5,3), (3,4) stopped | `build/further/gfcheck 2 2 3` | verified; stored `gfcheck_3_1_4.log` is empty (stopped after 900 s): **no information** | 19.6 s | further-full | exhaustive, single line of programs |

### 4.2 Problem 6.16 for m = 2 (the exhaustive searches for m = 2)

Programs: **A** = `m2_search/code/msrdA.c` (C; forbidden points, ascending order, own field and geometry);
**B** = `searchB.py` (Python; line weights, descending order; `geom.py`, `gf.py`); **C** = `runC_codeword.py`
(codeword level). `msrdA p n q tmax full W w out.json [collect]` / `msrdA p n q tmax reps repsfile|- out.json [collect]`.
`run_orbit.sh q p n outdir` runs B in orbit mode, then A on B's representative, then A on its own first admissible
subline. The rows "A unreduced" give the table of the numbers N_j, the rows "orbit-reduced" the table of the
counts c_j.

| what | command | expected output | time | target | grading |
|---|---|---|---|---|---|
| q = 3, A unreduced | `build/msrdA 3 2 3 3 full 1 0 out/m2_search/q3_A_full.json 3` | `"N": {"1": 1, "2": 972, "3": 486}` (nodes 1 459) | 0.00 s | m2-search | exhaustive, B_1 fixed |
| q = 4, A unreduced | `build/msrdA 2 4 4 4 full 1 0 out/m2_search/q4_A_full.json 3` | `"N": {"1": 1, "2": 9216, "3": 32256}` (nodes 41 473; no 4-set) | 0.07 s | m2-search | exhaustive, B_1 fixed |
| q = 5, A unreduced | `build/msrdA 5 2 5 5 full 1 0 out/m2_search/q5_A_full.json 4` | `"N": {"1": 1, "2": 50000, "3": 1425000, "4": 150000}` (nodes 1 625 001; no 5-set) | 2.7 s | m2-search | exhaustive, B_1 fixed |
| q = 3, 4, 5, B unreduced | `PY m2_search/code/searchB.py Q full --collect C --out out/m2_search/qQ_B_full.json` (C = 3, 3, 4) | same N_j | 0.11 s; 2.8 s; 92 s | m2-search | exhaustive, B_1 fixed |
| A = B (N_j, maximal sets, 64-bit multiset hashes) | `PY m2_search/code/aggregate.py Q 1 out/m2_search/qQ_summary.json` | `"total_nodes"` 1459 / 41473 / 1625001, `"B_full_equal": true`, `"B_orbit_identity_holds": true` | 0.01 s; 0.05 s; 0.47 s | m2-search | two code-independent programs |
| canonical lists, identical from A and B | `PY m2_search/code/canon_hash.py 3 3 out/m2_search/q3_solutions_sha.json out/m2_search/q3_solutions_through_B1.txt`; `… 4 3 …/q4_max_partials_sha.json …/q4_maximal_partials_through_B1.txt`; `… 5 4 …/q5_max_partials_sha.json …/q5_4sets_through_B1.txt` | 486 sets, sha256 `4bd0ba35…8f31f28b`; 32 256 sets, `e9cbe6e5…079eef48`; 150 000 sets, `8bd1be19…8e290613`; `"equal": true` | 0.02 s; 0.38 s; 3.9 s | m2-search | two code-independent programs |
| orbit-reduced counts c_j, q = 3, 4, 5, 7, 8 | `sh m2_search/code/run_orbit.sh 3 3 2 out/m2_search`; `… 4 2 4 …`; `… 5 5 2 …`; `… 7 7 2 …`; `… 8 2 6 …` | one orbit of size q⁵(q−1)²; c = (1) / (7, 0) / (57, 9, 0) / (661, 400, 80, 20, 0) / (1923, 1188, 270, 135, 27, 0), same from B, from A on B's representative and from A on its own subline | 0.16 s; 0.22 s; 0.50 s; 4.7 s; 15.0 s | m2-search | orbit-reduced, A and B |
| q = 9 | `sh m2_search/code/run_orbit.sh 9 3 4 out/m2_search` | c = (5557, 5595, 1825, 525, 210, 35, 0) | 42 s | m2-search | **orbit reduction only**, A and B agree |
| q = 11 | `sh m2_search/code/run_orbit.sh 11 11 2 out/m2_search` | c = (22329, 40158, 14544, 6876, 3024, 1512, 432, 54, 0) | 247 s, 8.8 GB | m2-search-full | **orbit reduction only**, A and B agree |
| run C, q = 3, 4, 5 | `PY m2_search/code/runC_codeword.py Q out/m2_search/qQ_C_codeword.json` | codeword-valid B_2 = 972 / 9216 / 50000; c = (1,1) / (1,7) / (1,57,9); 8 190 / 167 076 / 5 754 840 block-extension tests | 0.27 s; 2.4 s; 41 s | m2-search | orbit-reduced, codeword level; shares geometry and rank code with B |
| q = 3: 442 260 systems, 1 class | `PY m2_search/code/classify.py 3 out/m2_search/q3_classes.json` | `"total_solutions": 442260`, `"num_PGL_classes": 1`, stabilisers 96 and 192, characters (28,12,48,3), weights {0: 1, 4: 408, 5: 96, 6: 224} | 2.0 s | m2-search | exhaustive |
| validation of the checker | `PY m2_search/code/validate.py out/m2_search/validation.json`; `PY m2_search/code/selftest_filter.py out/m2_search/selftest_filter.json` | JSON equal to the stored ones (Thm 6.18 of the source for 4 values of a, 144 perturbations fail, 2010 random block sets, Rem. 6.19 for q = 4, 5, 7) | 13.1 s; 5.2 s | m2-search | control; seeds 20261127 and 7 |
| largest sets are MSRD with q − 1 blocks | `PY m2_search/code/check_partials.py Q nmax out/m2_search/qQ_partials_checked.json` for (Q,nmax) = (4,7), (5,9), (7,2), (8,1) | all `"MSRD": true`; d = 4, 6, 10, 12 | 0.16 s; 0.95 s; 4.3 s; 9.9 s | m2-search | positive control |
| same for q = 9; Rem. 6.19 family at q = 8 | `PY m2_search/code/check_partials.py 9 1 …`; `PY m2_search/code/rem619_q8.py out/m2_search/rem619_q8.json` | d = 14; MSRD ⇔ N(a)³ ≠ 1 | 31 s; 15.6 s | m2-search-full | control |
| `reimpl_a/enum32.py` (q = 3, subspace level) | `PY m2_search/reimpl_a/enum32.py` | `ordered MSRD pairs (U_1,U_2) with U_0 fixed: 15552 (predicted 15552)`; 486 unordered; N(a_0a_1a_2) = −1 always | 10.3 s | m2-search | exhaustive |
| `reimpl_a/enum_k3.py`, q = 3 | `PY m2_search/reimpl_a/enum_k3.py 3 3 full`; `… 3 3`; `… 3 4` | 972 ordered completions; 2 over representatives; t = 4: 0 | 0.68 s | m2-search | exhaustive |
| `reimpl_a/enum_k3.py`, q = 4 (no normal form), q = 5 (B_1 in normal form) | `PY m2_search/reimpl_a/enum_k3.py 4 4`; `… 4 4 full`; `… 4 3 full`; `… 5 5`; `… 5 4` | t = 4: 0 (reps and ALL B_1); t = 3: 64512; q = 5: t = 5: 0, t = 4: 72 | 119 s | m2-search-full | exhaustive (q = 4); normal form for B_1 (q = 5) |
| `theory/m2_checks.py` | `PY m2_search/theory/m2_checks.py` | `[3] … solutions {B1,B2,B3} containing the fixed B1: 486`; `[4]` 4 of 8, 18 of 27, 48 of 64 | 5.2 s | m2-search | [3] exhaustive; [1] random, seed 12345 |
| tangent hyperplanes, triangle by-product (`reimpl_a/check_T.py`) | `PY m2_search/reimpl_a/check_T.py 32 tri`; `PY m2_search/reimpl_a/check_T.py lrs` | logs identical to `check_T_32.log`, `check_T_lrs.log` | 1.3 s; 0.85 s | m2-search | control; seed 20261127 |
| **q = 7, A unreduced** | `make m2-q7-unreduced` (= `sh m2_search/code/run_full_par.sh 7 7 2 W out/m2_search`; `PY m2_search/code/aggregate.py 7 W out/m2_search/q7_summary.json`) | N = (605052, 199969686, 80673600, 12101040, 2420208), nodes 295 769 587, `"B_orbit_identity_holds": true` | 1 598 s with one worker (`JOBS7=1`); stored run: 1 593 CPU-s on 6 workers, 270 s wall | m2-search-full | exhaustive (B_1 fixed) by **one program**; B enters through the identity (j−1)N_j = Σ\|O\|c_j(O) |
| **q = 8, A unreduced** | `make m2-q8-unreduced` (builds `build/msrdA_fast`; `run_full_par.sh 8 2 6 W`; `aggregate.py 8 W`) | N = (1605632, 1543815168, 635830272, 108380160, 43352064, 7225344), nodes 2 340 208 641 | † 22 190 CPU-s (5 workers, 81 min wall) | (explicit target only) | as for q = 7 |

### 4.3 Theorem A and Theorem B(i), m ≥ 3 (subsection "Cells of the companion theorem")

| what | command | expected output | time | target | grading |
|---|---|---|---|---|---|
| `reimpl_b/s2_highk.py`: (2,2,3), (3,2,3), (2,3,3), (2,3,4), (2,4,3), (2,4,4), (2,5,3), (3,3,3), (4,2,3) | `PY tools/run_cells.py thmA_cells/reimpl_b/s2_highk.py run 2,2,3 3,2,3 2,3,3 2,3,4 2,4,3 2,4,4 2,5,3 3,3,3 4,2,3` | `… MSRD systems with q-1 full blocks + block of rank k-1:` 2, 6 (controls), then 0 seven times | 7.8 s | thmA-cells | exhaustive |
| `reimpl_b/s2_highk.py`: (2,4,5), (2,5,4), **(3,3,4)** | `PY tools/run_cells.py thmA_cells/reimpl_b/s2_highk.py run 2,4,5 2,5,4 3,3,4` | 0, 0, 0; at (3,3,4): `\|P0\|=676, DFS nodes per depth [1, 4, 288, 5184]` | 567 s | thmA-cells-full | exhaustive |
| `reimpl_b/dim3.py` (k = 3; stored log `s2_k3.log`): (2,2), (3,2), (4,2), (5,2), (2,3), (2,4), (2,5), (3,3), (4,3) | `PY thmA_cells/reimpl_b/dim3.py q m V` for the nine pairs | `normalised MSRD systems (first column = representative):` 2, 6, 0, 0, 0, 0, 0, 0, 0 | 11.5 s | thmA-cells | exhaustive |
| `main/c5_bruteforce.py rank2`, (2,3,3), (2,3,4) | `PY dim3_table/main/c5_bruteforce.py rank2 3`; `… rank2 4` | `rank-2 blocks E with ({(x,x^2,x^4)}, E) MSRD in dimension 3: 0` twice | 0.41 s | thmA-cells | exhaustive, lemma-free |
| `reimpl_a/enum23.py` | `PY thmA_cells/reimpl_a/enum23.py` | `configurations (v_2,v_3): 262144  MSRD systems found: 0` | 0.27 s | thmA-cells | exhaustive (8⁶ normal forms) |
| `reimpl_a/check_B.py` | `PY thmA_cells/reimpl_a/check_B.py` | 6 histograms with keys ⊆ {0, 1}; `Theorem-B step OK` | 1.6 s | thmA-cells | random sample, seed 7 |
| `reimpl_a/ext33.py` | `PY thmA_cells/reimpl_a/ext33.py 3 3` | `RESULT (q,m)=(3,3): … completions of the LRS system by a full block: 0` | 0.49 s | thmA-cells | weak test (LRS only) |
| independent program, **(3,4,3)** | `build/independent/thmA3e 3 4 1 2` | `normalised first blocks: 12480; … MSRD systems (all hyperplanes checked): 0`, `VERDICT: NO SYSTEM` | 12.2 s | thmA-cells | exhaustive; second program for this cell: `thmA_k3` (§4.9) |
| independent program, **(5,3,3)** | `build/independent/thmA3e 5 3 1 4` | `normalised first blocks: 29760; … : 0`, `VERDICT: NO SYSTEM` | 35 s | thmA-cells | exhaustive, **single implementation** |
| independent program, (3,2,3), (4,2,3), (5,2,3), (2,3,3), (2,4,3), (2,5,3), (3,3,3), (4,3,3) | `build/independent/thmA3e p n e nb` (see Makefile, `ind-thmA`); `build/independent/thmA3 3 2 1 2 0` | 192 normalised systems at (3,2) (7 776 unordered = 15 552 ordered pairs), 0 elsewhere | 14.2 s; 0.03 s | thmA-cells | exhaustive, second implementation of these cells |
| independent program, **q = 2 cells**, block of rank k − 1 + one full block: (m,k) = (3,3), (3,4), (4,3), (4,4), (4,5), (5,3), (5,4), (5,5), (5,6) | `build/independent/thmAq2 m k` | `VERDICT: NO SYSTEM` nine times (and `SYSTEMS EXIST` for the sanity cells (2,2), (2,3), (3,2)) | 2.6 s | thmA-cells | exhaustive; **(5,5), (5,6) single implementation** |
| independent program, q = 2: (6,3), (6,4), (6,5) | `build/independent/thmAq2 6 3`; `… 6 4`; `… 6 5` | 3 906 / 78 120 / 1 093 680 tuples, 0 MSRD | 94 s | thmA-cells-full | exhaustive; **(6,4), (6,5) single implementation**; second program for (6,3): `thmA_k3 2 6 1` (§4.9) |
| third program `thmA_k3`: (3,4,3), (2,6,3), controls | see §4.9 | | | supplementary | exhaustive, lemma-free |

### 4.4 Theorems C and D (subsection "Normal form and points")

| what | command | expected output | time | target | grading |
|---|---|---|---|---|---|
| `main/c2_dim3_ext.py`, normal-form search, three points, 12 of the 13 pairs | `PY dim3_table/main/c2_dim3_ext.py p e m 3` | `solutions in normal form (b_1 = 1):` 2 at (2,3), 6 at (4,3), 12 at (2,5); 0 at (3,2), (4,2), (5,2), (7,2), (8,2), (3,3), (5,3), (2,4), (3,4) | 10.4 s | thmCD | normal form of Theorem C |
| same, (2,7) | `PY dim3_table/main/c2_dim3_ext.py 2 1 7 3` | 18 (LRS-type 6, others 12) | 72 s | thmCD-full | normal form |
| `main/c10_three_points_q2.py`: q = 2, block {(x,x²,x⁴)}, m = 3, 4 | `PY dim3_table/main/c10_three_points_q2.py` | m = 3: 24 pairs, 8 triples; m = 4: 1 pair, 0 triples | 0.04 s | thmCD | exhaustive |
| stored re-check `c10_recheck.log` | **no script** among the sources (stored log only: `expected/dim3_table/reimpl_b/c10_recheck.log`) | — | — | — | — |
| `reimpl_b/dim3.py`, third point arbitrary, 8 pairs | `PY dim3_table/reimpl_b/dim3.py q m points` for (2,2), (2,3), (2,4), (2,5), (3,2), (3,3), (4,2), (5,2) | a third point exists only at (2,3), (2,5): `third-point sets …` as in `s3_points.log` | 7.7 s | thmCD | exhaustive |
| same, (4,3) | `PY dim3_table/reimpl_b/dim3.py 4 3 points` | `s3_points_43.log` (378 normalised systems, third point = ghost point) | 24 s, 2.7 GB | thmCD-full | exhaustive |
| `reimpl_b/triple_construct.py`, construction of Theorem D(i) | `PY tools/run_cells.py dim3_table/reimpl_b/triple_construct.py run 2,3 2,5 2,7 2,9 4,3 2,4 2,6 3,3 4,2 4,4 5,3 3,5 4,3,2 2,9,3` | `MSRD=True` at (2,3), (2,5), (2,7), (2,9), (4,3); `False` at (2,4), (2,6), (3,3), (4,2), (4,4), (5,3), (3,5) | 6.5 s | thmCD | all lines of one explicit system per cell |
| same, with (8,3), (4,5) | `PY dim3_table/reimpl_b/triple_construct.py` | `MSRD=True` at (8,3), (4,5) | 82 s | thmCD-full | as above |
| independent program `thmD exh`, 11 pairs | `build/independent/thmD exh p n e` | 98 systems at (2,3), 11 532 at (2,5), `VERDICT: NONE` at (2,2), (2,4), (3,2), (3,3), (3,4), (4,2), (5,2), (7,2), (8,2) | 3.1 s | thmCD | exhaustive, definition only |
| independent program `thmD lrs`, 10 pairs | `build/independent/thmD lrs p n e` | `MSRD` at (2,3), (4,3), (8,3), (2,5), (2,7), (4,5); `NOT MSRD` at (3,3), (2,4), (4,4), (5,3) | 11.2 s | thmCD | all hyperplanes of one system per cell |

### 4.5 Theorem E: the F_32 code [(5,1,1,1,1),4,6] (subsection "The code over F_32")

| implementation | command | expected output | time | target |
|---|---|---|---|---|
| stand-alone script (all 32⁴ − 1 codewords) | `PY -I f32/cex_f32.py` | `sum-rank weight distribution: [(6, 29915), (7, 163370), (8, 586210), (9, 269080)]` / `min distance 6 \| Singleton N-k+1 = 6 \| MSRD: True` / `M(n) = theta_4 + 4 = 35 > Q+1 = 33 \| kappa = min(k, N-k) = 4` | 1.9 s | f32 |
| `main/c8_verify_cex.c` (C, no shared code) | `build/c8_verify_cex 4 0 1 2 3 0 1 2 3` (and the eight other systems of `c8.log`, see Makefile) | `max hyperplane weight=3  => MSRD: YES`; `w0:8680 w1:18910 w2:5270 w3:965` | 16.8 s | f32 |
| `main/c3_counterexample.py` (Python) | `PY f32/main/c3_counterexample.py` | `weight distribution of hyperplanes: [(0, 8680), (1, 18910), (2, 5270), (3, 965)]`; max weight 3 for k = 4, 4 for k = 5 | 78 s | f32-full |
| `reimpl_b/s1_check.py` (all codewords, two bases, duals) | `PY f32/reimpl_b/s1_check.py` | d = 6, 5, 6 for (5,1⁴) k = 4, (5,1³) k = 4, (5,1⁵) k = 5; `weightdist=[1, 0, 0, 0, 0, 0, 29915, 163370, 586210, 269080]` | 50 s | f32-full |
| independent program `thmE.c` | `build/independent/thmE 2 5 1 k` (k = 2, …, 5), `build/independent/thmE 2 5 1 4 wd`, `build/independent/thmE 2 n 1 4` (n = 4, 6, 7) | `=> MSRD` for F_32; `6: 29915  7: 163370  8: 586210  9: 269080`; `=> NOT MSRD` over F_16, F_64, F_128 | 3.5 s | f32 |
| `further_computations/code/validate.c` | `PY further_computations/code/gen_sys.py 2 1 5 0 4 0,1,2,3 0,0,0,0:0,1,2,3 > out/further_computations/sys_f32_k4.txt`; `build/further/validate out/further_computations/sys_f32_k4.txt` | `weight distribution (number of non-zero codewords): 6: 29915 7: 163370 8: 586210 9: 269080` | 0.01 s | further |
| `supplementary_checks/code/a1_cor610.py`; `code2/a4_ghost.py` (the systems (5,1³), k = 4, at codeword level) | see §4.9 | | | supplementary |
| Computation "q = 2, m ≤ 11", `main/c4_q2_moore.py`, m ≤ 11 | `PY f32/main/c4_q2_moore.py 3 4 5 6 7 8 9 10 11` | log identical to `c4_rerun.log` (κ ≥ 4 only for m = 5) | 0.13 s | f32 |
| Computation "q = 2, m ≤ 11", `reimpl_b/moore_sets.py`, `ghost_q2.py` | `PY f32/reimpl_b/moore_sets.py 2 m 6` (m = 3, …, 11); `PY f32/reimpl_b/ghost_q2.py` | logs identical to `moore_q2.log`, `ghost_q2.log` | 0.49 s; 0.13 s | f32 |
| `reimpl_b/f128_k5.py`: (7,1,1,1), K = 5 over F_128 | `PY f32/reimpl_b/f128_k5.py` | `compatible triples (profile (7,1,1,1), K=5): 0` for s = 1, 2, 3 | 67 s, 4.4 GB | f32-full |

The programs of the package that test at least one of the F_32 systems from the definition are `cex_f32.py`,
`c8_verify_cex.c`, `c3_counterexample.py`, `s1_check.py`, `thmE.c`, `validate.c`, `a1_cor610.py` and `a4_ghost.py`.
The seven that print a weight distribution or a hyperplane histogram use different field code (`cex_f32.py` and
`c8_verify_cex.c` are self-contained; `c3_counterexample.py` uses `main/gf.py`; `s1_check.py` uses `reimpl_b/gf.py`;
`thmE.c` the `ff.h` of `independent_checks/`; `validate.c` the `ff.h` of `further_computations/`; `a1_cor610.py` the
`ff.py` of `supplementary_checks/code/`).

### 4.6 Theorem F (subsection "Dimension two")

| what | command | expected output | time | target | grading |
|---|---|---|---|---|---|
| `main/c9_checks.py`: Burnside formula = orbit enumeration | `PY tools/run_cells.py dim2/main/c9_checks.py check2 -` (after `check1 -`) | 15 lines `classes by orbit enumeration: n   Burnside formula: n`; e.g. (5,5): 39, (9,5): 4179, (4,7): 38. The stored `c9.log` has 15 pairs | 0.11 s | dim2 | orbit enumeration on the functions s |
| whole `main/c9_checks.py` ([3], [4]: merging points over F_32 and at q = 2) | `PY dim2/main/c9_checks.py` | log identical to `c9.log` | 466 s | dim2-full | control |
| `reimpl_b/s4_orbits.py`, 13 of 14 pairs | `PY tools/run_cells.py dim2/reimpl_b/s4_orbits.py run 2,2 2,3 2,4 2,5 2,7 3,2 3,3 3,4 3,5 4,2 4,3 5,2 7,2` | `classes n (Burnside formula n)`, LRS classes φ/2, `classes mixing constant and non-constant s: 0` | 3.3 s | dim2 | definition-level orbit count (union-find on vector sets) |
| same, with (4,4) | `PY dim2/reimpl_b/s4_orbits.py` | 4 913 000 systems, 2 classes | 37 s | dim2-full | as above |
| `reimpl_b/lrs_dual.py`: duals of LRS codes, 8 pairs | `PY dim2/reimpl_b/lrs_dual.py` | `s constant on the dual: True` on every line | 0.31 s | dim2 | explicit systems |
| independent program `thmF.py`, 14 pairs | `PY independent_checks/code/thmF.py p n e full\|mono\|fast` | `ORBITS (equivalence classes): n; formula of Theorem F(c): n; MATCH` with n = 1, 2, 1, 1, 2, 4, 2, 6, 9, 12, 39, 10, 38, 4179 | 4.0 s | dim2 | orbits on subspaces; lemma-free at (3,2), (3,3), (4,2), (2,3) |
| duality with the standard bilinear form; the example over F_27; the m = 4 alternative | `supplementary_checks/code/lrs_dual.py`, `u1_w.py`, `code2/a5_dual.py`, `a5_f1_search.py`: see §4.9 | | | supplementary | |

### 4.7 Subsection "Computed classifications in dimension three"

**Table of profiles in dimension 3** — profile (m^{q−1},1,1), dimension 3, normal forms [doubly extended LRS /
other]. One command per cell: `PY dim3_table/main/c2_dim3_ext.py p e m 2` prints
`RESULT (q,m)=…: solutions in normal form (b_1 = 1): N; LRS-type: L; others: O`.

| cell (q,m) | arguments `p e m` | expected L / O | time | target | second program |
|---|---|---|---|---|---|
| (2,2), (3,2), (4,2), (5,2), (2,3), (3,3), (2,4), (2,5), (4,3) | `2 1 2`, `3 1 2`, `2 2 2`, `5 1 2`, `2 1 3`, `3 1 3`, `2 1 4`, `2 1 5`, `2 2 3` | 1/0, 1/2, 1/0, 1/0, 2/0, 2/0, 2/0, 4/8, 2/4 | (9 of the 17 cells of the next row) | dim3-table | independent re-implementation **without the lemma**: `PY dim3_table/reimpl_b/classify31.py` (31 s, 2.7 GB), log identical to `classify31.log` |
| (2,6) | `2 1 6` | 2/0 | 26 s for the 17 quick cells | dim3-table | through the q = 2 criterion: `PY f32/reimpl_b/ghost_q2.py` (`m=6: (m,1^2),k=3: 1 exponent pairs` = 2 ordered) |
| (2,7) | `2 1 7` | 6/12 | † 131 s | dim3-table-full | as (2,6): `m=7: … 9 exponent pairs` = 18 ordered |
| (7,2), (8,2), (9,2), (11,2), (13,2) | `7 1 2`, `2 3 2`, `3 2 2`, `11 1 2`, `13 1 2` | 1/0 each | (in the 17 quick cells) | dim3-table | **single implementation** |
| (16,2), (17,2) | `2 4 2`, `17 1 2` | 1/0 each | † 297 s, † 1159 s | dim3-table-full | **single implementation** |
| (5,3) | `5 1 3` | 2/0 | (in the 17 quick cells) | dim3-table | **single implementation** |
| (3,4) | `3 1 4` | 2/0 | (in the 17 quick cells) | dim3-table | the lemma-free code run on this cell: `PY tools/run_cells.py dim3_table/reimpl_b/classify31.py run 3,4` → `normalised systems 160 = 2 x (Q-1) … LRS 2, TM-only 0, LRS&TM 0, other 0` (33 s, target dim3-table-full; stored log `expected/dim3_table/reimpl_b/classify31_cell_3_4.log`) |
| (7,3), (3,5) | `7 1 3`, `3 1 5` | 2/0, 4/0 | † 1309 s, † 755 s | dim3-table-full | **single implementation** |
| the m = 2 cells: second program sharing `srk.py` with the first | `PY dim3_table/main/c7_m2_criterion.py p e` for q = 3, 4, 5, 7, 8 | `solutions (d_1 = 1):` 3, 1, 1, 1, 1 | 0.14 s | dim3-table | shares `srk.py` |
| definition-level brute force, q = 3 | `PY dim3_table/main/c5_bruteforce.py pts 3 1 2`; `… pts 3 1 3` | 1944; 0 | 1.5 s | dim3-table | definition level |
| same, q = 4 | `PY dim3_table/main/c5_bruteforce.py pts 2 2 2`; `… pts 2 2 3` | 3840; 0 | 42 s | dim3-table-full | definition level |
| all normal forms validated from the definition | `PY dim3_table/main/c2_validate_all.py` | summary lines of `c2_validate_all.log` | 165 s | dim3-table-full | control |

The stored log `c2_more2.log` also contains the cells (4,4): 2/0 and (19,2): 1/0, which are not among the 22 cells
listed above.

**q − 1 blocks of rank 2 in dimension 3, no points** (prose of the same subsection).

| q | command | expected output | time | target | status |
|---|---|---|---|---|---|
| 3 | `PY dim3_table/reimpl_b/pure_dim3.py 3` | `sublines compatible with B_1: 972`; 972 systems, all concurrent | 0.86 s | dim3-table | independent re-implementation (972 = N_2 of §4.2) |
| 4 | `PY dim3_table/main/c6_pure_dim3.py 2 2` | `… with q-1 Baer sublines: 7`; `('concurrent', 2, 'ext2')  count 5`; `('non-concurrent', 0, 'no-ext2')  count 2` | 8.8 s | dim3-table | two programs (next row) |
| 4 (second program) | `PY dim3_table/reimpl_b/pure_dim3.py 3 4` | 9216 compatible sublines, 32 256 triples through B_1, `per B_2: … {(5, 2): 9216}` | 29 s | dim3-table-full | second implementation |
| 5 | `PY dim3_table/main/c6_pure_dim3.py 5 1` | 9 systems, all `('concurrent', 2, 'ext2')` | 131 s | dim3-table-full | **single implementation** for the split (the total 9 = c_4 of §4.2) |

**q blocks of rank 2 in dimension 4** (prose of the same subsection).

| q | command | expected output | time | target | status |
|---|---|---|---|---|---|
| 4 | `PY dim3_table/main/c1_fullq_dim4.py 2 2` | `RESULT q=4: candidates passing the necessary conditions: 25; MSRD systems (definition): 0` | 0.85 s | dim3-table | confirmed by a second program by a different route (next row) |
| 4 (second program) | `PY dim3_table/reimpl_b/full4_q4.py` | `… MSRD systems with four blocks (2,2,2,2) in dimension 4: 0` for both points | 0.17 s | dim3-table | different route (lifts over 256 maps, 4369 hyperplanes) |
| 4 (control of the lift) | `PY dim3_table/reimpl_b/full4_control.py` | `full4_control.log` | 40 s | dim3-table-full | control |
| 5 | `PY dim3_table/main/c1b_fullq_dim4.py 5 1` (sanity: `… 5 1 three` → 7 three-block systems) | `RESULT q=5: single-block candidates in total 1216; MSRD systems with q blocks (definition): 0` | 7.7 s; 0.70 s | dim3-table | **single implementation** |
| 7 | `PY dim3_table/main/c1b_fullq_dim4.py 7 1` | not completed in the stored run (`c1b_q7.log`, stopped after 25 min; its last line was written by hand): **no information** | — | (not in the Makefile) | no information |

### 4.8 Further computations (section "Further computations" and its table)

Everything in `further_computations/` comes from a single line of programs (see its `README.md`); the paper uses it
as evidence for a conjecture only. The computation of the table: `build/further/quad4 p e m 0` prints
`# step 1: dimension-3 pairs: candidates C, solutions S` and
`# step 2: joined candidates J, pairwise-consistent 0; step 3: two-block systems in dimension 4: 0`.

| (q,m) | arguments `p e m` | expected C / S / J | time | target | independent of `quad4` |
|---|---|---|---|---|---|
| (3,4) | `3 1 4` | 160 / 2 / 0 | 0.00 s | further | — |
| (4,4) | `2 2 4` | 1360 / 4 / 0 | 0.01 s | further | — |
| (3,5) | `3 1 5` | 17424 / 4 / 0 | 0.01 s | further | `build/further/bf 3 3 1 5 0` → `# candidates 17424, solutions 4` (0.21 s); `build/further/bf 4 3 1 5 0` → `# candidates 8433216, solutions 0` (94 s, further-full) |
| (4,5) | `2 2 5` | 196416 / 24 / 48 | 0.07 s | further | `build/further/bf 3 2 2 5 0` → `# candidates 196416, solutions 24` (14.7 s, further-full); 48 certificates |
| (5,5) | `5 1 5` | 1012176 / 28 / 32 | 0.41 s | further | `build/further/bf 3 5 1 5 0` († 125 s, further-full); 32 certificates |
| (7,5) | `7 1 5` | 10083600 / 52 / 96 | 5.9 s | further | 96 certificates |
| (8,5) | `2 3 5` | 24266304 / 72 / 144 | 16.0 s | further-full | 144 certificates |
| (9,5) | `3 2 5` | 52080336 / 76 / 128 | 41 s | further-full | 128 certificates |
| (11,5) | `11 1 5` | 187848720 / 100 / 192 | 185 s | further-full | 192 certificates |
| (13,5) | `13 1 5` | 539115984 / 124 / 224 | 669 s | further-full | 224 certificates |
| (16,5) | `2 4 5` | 1972998720 / 168 / 336 | † 1142 s (3 threads) | (not in the Makefile) | none listed |
| (3,7) | `3 1 7` | 983700 / 6 / 0 | 0.34 s | further | `build/further/bf 3 3 1 7 0` (28 s, further-full) |
| (4,7) | `2 2 7` | 19659600 / 36 / 72 | 9.3 s | further-full | 72 certificates |
| (5,7) | `5 1 7` | 158201100 / 42 / 48 | 103 s | further-full | 48 certificates |
| (7,7) | `7 1 7` | 3088282500 / 78 / 144 | † 1318 s (3 threads) | (not in the Makefile) | none listed |
| (3,8) | `3 1 8` | 472320 / 4 / 0 | 0.23 s | further | — |
| (3,9) | `3 1 9` | 8856900 / 6 / 0 | 4.4 s | further | — |
| (4,9) | `2 2 9` | 314571600 / 36 / 72 | 226 s | further-full | 72 certificates |
| (3,10) | `3 1 10` | 4251456 / 4 / 0 | 2.7 s | further | — |
| (4,10) | `2 2 10` | 201326400 / 8 / 0 | 193 s | further-full | — |
| (3,11) | `3 1 11` | 717441300 / 10 / 0 | 502 s | further-full | — |

Status: *computed, independent code* for the dimension-4 statement only at (3,5) and for the step-1 lists at (3,5),
(4,5), (5,5), (3,7); *single implementation, ≥ 2 stored runs* for every other row; no certificate check is listed for
(16,5) and (7,7). Second runs (other primitive polynomial: last argument 1; plain sweep: `-sweep`), certificates
(`certcheck3 p e m 0 < quad4 output`) and the other computations of that section (F_9 and F_16 searches: `arcsub`,
`arcsub_check.py`, `arcsub_check2.py`; (m^{q−1},2): `rank2comp`, `bf332`, `rank2q2`; dimension 5: `mono5`, `mono5c`;
anchors: `validate`) are not issued by the Makefile except `bfq2.py 3`, `bfq2.py 4` and the F_32 anchor: their stored
logs are in `expected/further_computations/out/` and their command lines in the stored batch scripts
`further_computations/code/run_batch_*.sh` (run `make further-inplace` first: the scripts expect the binaries next to
them and write to `further_computations/out/`). See `further_computations/README.md` for what is known about the
stored binaries.

### 4.9 Supplementary checks (`supplementary_checks/`)

Programs behind individual sentences, tables and macros of the paper that are not covered by §4.1–§4.8. `code/` =
first programs (field code `ff.py`; `thmA_k3.c` is self-contained); `code2/` = second programs written separately
(field code `gfq.py`); stored outputs in `supplementary_checks/expected/code/`, `…/code2/`; outputs of `make
supplementary` in `out/supplementary_checks/code/`, `…/code2/`. Every program prints a usage line (`-h`; `thmA_k3`
without arguments). The column "supports" names the sentence or table of the paper and the macros of its
`numbers.tex` whose values are read from the stored log. All commands are part of `make quick` (target
`supplementary`, ≈ 9 min in total); none takes five minutes, so there is no `-full` part.

| program | command | expected output | time | supports |
|---|---|---|---|---|
| `code/thmA_k3.c` (exhaustive, lemma-free, from the definition, dimension 3; arguments `p m norm`) | `build/supplementary/thmA_k3 3 4 1` | `candidates with zero x-coefficient: 531440; scattered (set S): 70560` … `candidates passing the pruning … : 128640`; `MSRD systems (complete test on all hyperplanes): 0` | 141 s | "Cells of the companion theorem", item (3): the cell (3,4,3); macros `\nbScatZeroThreeFour`, `\nbPrunedThreeFour` |
| same | `build/supplementary/thmA_k3 2 6 1` | `scattered (set S): 126` … `MSRD systems …: 0` | 109 s | same sentence: the cell (2,6,3) |
| same, small cells and controls | `build/supplementary/thmA_k3 p m norm` for `2 2 0`, `3 2 0`, `2 3 1`, `3 3 1`, `2 4 1`, `2 5 1` | MSRD systems: 96, 15552 (controls, not normalised), then 0 four times | 0.43 s | same sentence: the positive controls; macros `\nbCtrlTwoTwo`, `\nbCtrlThreeTwo` (15 552 = the count of §4.2) |
| `code/a1_cor610.py` | `PY supplementary_checks/code/a1_cor610.py` | four table lines `profile \| k \| N \| kappa \| M(n) \| lambda \| Q+1+lambda \| attained` (34/35 not attained; 35/35, 35/35, 36/36 `EQUALITY`); `G_4 with 3 points … MSRD: True`, `G_4 with 4 points … MSRD: True`; `hyperplane-weight histogram of (5,1^4), k = 4: [(0, 8680), (1, 18910), (2, 5270), (3, 965)] ; codeword weight distribution …: [(6, 29915), (7, 163370), (8, 586210), (9, 269080)]` | 1.7 s | the table of the systems of Theorem E (columns M(n) and bound of Cor. 6.10 of the source, "recomputed from the definition"); the weight distribution printed after Theorem E, macros `\nbWSix`, `\nbWSeven`, `\nbWEight`, `\nbWNine`; the hyperplane histogram of "The code over F_32", macros `\nbHZero`, `\nbHOne`, `\nbHTwo`, `\nbHThree` |
| same, with the fifth system | `PY supplementary_checks/code/a1_cor610.py full` | adds `G_5 with 5 points: N = 10, max hyperplane weight = 4, d = 6, Singleton = 6, MSRD: True` | 24 s | the row (5,1⁵), k = 5 of the same table. The stored `a1_cor610_full.log` was written before the last line (the histogram) was added to the script: the present script prints its nine lines and that line |
| `code/a2_reduction.py` | `PY supplementary_checks/code/a2_reduction.py` | `cases: 38508 mismatches: 0`; the lists of pairs (K,N) not excluded | 0.1 s | the remark "reduction to the full-block case", items (a)–(c) (arithmetic on the parameters; the script also checks two closed forms, (d), (e), that the paper does not print) |
| `code2/a2_params.py` (second program: closure under the three operations) | `PY supplementary_checks/code2/a2_params.py` | `cases 97850`; `a1_amend mismatches: 1660`; `a1_fixed mismatches: 0`; all other keys 0 | 62 s | the same remark. `a1_fixed` = item (a) as printed ("if and only if K ≤ qm"); `a1_amend` = the wording "K ≤ qm − 1", which fails exactly at K = qm (1 660 cases); key `A3` = the corollary "mixed profiles with at least q full blocks" |
| `code/a2_sanity_f9.py` | `PY supplementary_checks/code/a2_sanity_f9.py` | `max hyperplane weight = 2`; `points P … (profile (2,2,2,1), K = 3): 0 of 91` | 0.02 s | sanity check for the exception (q,m) = (3,2) of the same corollary and remark: no point can be added to the three-block system of Thm 6.18 of the source |
| `code/g2_g3_f4.py` | `PY supplementary_checks/code/g2_g3_f4.py` | Part 1: profiles `(2, 1)`, `(2, 1, 1)`, `(2, 2)` (16, 48, 32 systems modulo block scalars, first block fixed); Part 2: `({(x^2,x^2,x)}, <e1>, <e2>) … MSRD: True`; 432 systems with profile (2,1,1), all with exponents (1,1) | 0.5 s | the sentence after the corollary "dimension 3, complete list": for (q,m) = (2,2) the profiles are exactly (2,1), (2,1,1), (2,2); part (3) of the proposition "hereditary-Moore criterion" (the example over F_4, exponents not distinct for m = 2) |
| `code2/a3_f4_dim3.py` (second program, no symmetry reduction) | `PY supplementary_checks/code2/a3_f4_dim3.py` | `(2, 1) 30240`, `(2, 1, 1) 272160`, `(2, 2) 30240`; `systems containing a rank-2 block whose F_4-span is a point: 0` | 15.8 s | the same sentence on (q,m) = (2,2) (brute force for the profiles) |
| `code2/a4_ghost.py` (second program) | `PY supplementary_checks/code2/a4_ghost.py` | ten lines `(q,m,k)=(2,m,k): … definition==criterion(3) on n/n …`; `F_4 example … min sum-rank weight over 63 codewords = 2`; five lines `F_32 ghost form k=4 …` | 76 s | part (3) of the proposition "hereditary-Moore criterion": the kernel criterion equals the definition at q = 2 in 10 cells (m,k); for m = 2 the exponents repeat; the criterion of part (1) differs |
| `code/g5_formulas.py` | `PY supplementary_checks/code/g5_formulas.py` | three lines `… formulas (i) and (ii) hold on 200 random blocks` (F_27, F_16, F_64) | 0.06 s | the remark "uniqueness of the normal form" (change of basis and block scalars); random sample, seed 7 |
| `code/lrs_dual.py` (arguments: optional pairs `q,m`) | `PY supplementary_checks/code/lrs_dual.py` | TEST 1 `… ALL` and TEST 2 `… 2-dim LRS system (s constant)` at (3,3), (4,3), (3,4), (5,2), (2,5), (5,3); TEST 3 at (3,3): `tested: 676, LRS presentations found: 52` for s = [1,1], `found: 0` for s = [1,2]; at (3,4): 6400 / 160 and 6400 / 0 | 1.3 s | "Dimension two" (of "Computations"): the duality statement used in the corollary "q − 1 full blocks, dimension 2 and codimension 2", macro `\nbDualPairs`; the Example over F_27 after that corollary, macros `\nbDualTestedA`, `\nbDualFoundA`; its analogue at (3,4), macros `\nbDualTestedB`, `\nbDualFoundB` |
| `code2/a5_f1_search.py` (second program for TEST 3) | `PY supplementary_checks/code2/a5_f1_search.py` | 11 lines; (3,3): 676 tried, 52 presentations for s = (1,1), (2,2), 0 for (1,2), (2,1); (4,3): 111 132 tried, 126 / 0 / 0; (3,4): 6 400 tried, 160 / 0 | 42 s | the same Example and its analogue (same counts as TEST 3 of `lrs_dual.py`); adds (4,3) and (2,3) |
| `code2/a5_dual.py` (second program for TESTS 1, 2) | `PY supplementary_checks/code2/a5_dual.py` | TEST A: `dual == LRS_(n-k)(sigma,1/c,gamma) with full-rank gamma in n/n cases` at 8 pairs (75 cases); TEST B: 6 mixed-rank lines (40 cases); TEST C: see the limit below | 0.3 s | the duality statement of "Dimension two" (seed 20261128) |
| `code/lrs_s_classes.py` (arguments: optional values of k) | `PY supplementary_checks/code/lrs_s_classes.py` | (q,m) = (3,5), k = 2, …, 5: `a'' tested 29282, presentations 242` w.r.t. σ′ = q⁴ and `presentations 0` w.r.t. q², q³ | 58 s | side check for "Related work", paragraph "The number of classes of LRS codes"; no number of the paper is read from it; single program |
| `code/twisted.py` | `PY supplementary_checks/code/twisted.py` | 12 lines `theta = q^s: eta = 0 (LRS) is MSRD [control]; eta != 0: n values, MSRD for 0 of them` (F_27, k = 2, 4; F_16, k = 3; F_64, k = 2, 7; F_81, k = 2; F_25, k = 3) | 0.1 s | "Related work", paragraph "Twisted codes, and what 'non-LRS' means here": no code of the twisted shape with q − 1 blocks is MSRD in these cases (the values are asserted, not printed, by the paper's number script); single program |
| `code/u1_w.py` | `PY supplementary_checks/code/u1_w.py` | q = 3: `deltas tested … : 40; scattered: 40; L_W a norm class w.r.t. some pair of outside points: 0`; q = 4: 170 / 170 / 0; q = 5: 6 / 6 / 0 (two δ per norm value); controls `… making L_V a norm class: 2` | 5.9 s | the section "Dimension two", paragraph on m = 4 (the alternative 𝒲): macros `\nbWdeltaThree`, `\nbWdeltaFour`, `\nbWdeltaFive`; single program |
| `code2/lprime_count34.py` | `PY supplementary_checks/code2/lprime_count34.py` | `(q,m)=(3,3): scattered with zero x-coefficient 390; monomials 52`; (4,3): 2772 / 126; (5,3): 11780 / 248; (3,4): 70560 / 160 | 10.5 s | the remark "a q-ary version of a second theorem of …" after the lemma: macros `\nbLprimeScatA`, `\nbLprimeMonoA`, `\nbLprimeScatB`, `\nbLprimeMonoB` (70 560 = the count of `thmA_k3 3 4 1`; 390 = that of `thmA_k3 3 3 1`: two programs) |
| `code2/lprime.py` (argument `full` or `reduced`) | `PY supplementary_checks/code2/lprime.py full` | six lines `FULL (q,m)=…: … not of the claimed form: 0; … OK` at (2,2), (2,3), (3,2), (4,2), (2,4), (3,3) | 7.2 s | the q-ary statement of the same remark, by brute force over all q-polynomials and all ordered (q−1)-tuples |
| same, up to translation | `PY tools/run_cells.py supplementary_checks/code2/lprime.py reduced 2,2 2,3 3,2 3,3 4,2 5,2 2,4 2,5 4,3` | nine lines `… not of the claimed form: 0; … OK` | 11.9 s | the same statement at nine pairs. `lprime.py reduced` itself goes on to a tenth pair, (3,4), where it stops with an `OverflowError` (64-bit masks, Q = 81): the stored `lprime_reduced.log` ends with that traceback, and (3,4) is **not** covered |

Known limits.

- **`a5_dual.py`, TEST C** searches for a presentation of the dual as an LRS code using a single representative of
  each norm class as evaluation point. That is not sufficient to conclude that no presentation exists (its stored
  output reports 4 presentations at (3,3) for constant s and 1 at (3,4), where the complete search finds 52 and
  160). TEST C is superseded by `a5_f1_search.py`, which runs over all elements of each norm class; only that
  program and TEST 3 of `lrs_dual.py` support the Example over F_27. TESTS A and B are not affected.
- `lrs_s_classes.py`, `twisted.py`, `u1_w.py`, `g5_formulas.py`, `a2_sanity_f9.py` have no second program.
- `thmA_k3.c` handles p ∈ {2, 3} and Q ≤ 128 only.

## 5. Not reproduced by `make quick`

`make full` adds the `-full` targets (each row above says which). None of the following was re-run when the package
was assembled, unless a measured time without † appears in §4; for these the evidence is the stored output.

| run | why not in quick | stored output (under `expected/`) |
|---|---|---|
| **q = 7 unreduced** (program A, 295 769 587 nodes) | 1 593 CPU-seconds | `m2_search/out/q7_A_full_w{0..5}of6.json`, `q7_summary.json`, `sentinels/job_q7.DONE.json` |
| **q = 8 unreduced** (program A, 2 340 208 641 nodes) | 22 190 CPU-seconds (6.2 core-hours); only via `make m2-q8-unreduced` | `m2_search/out/q8_A_full_w{0..4}of5.json`, `q8_summary.json`, `sentinels/job_q8.DONE.json` |
| q = 11 orbit run | 245 s, 8.8 GB | `m2_search/out/q11_B_orbit.{json,log}`, `q11_A_reps.json`, `q11_A_first.json`, `sentinels/job_q11.DONE.json` |
| cells (2,4,5), (2,5,4), (3,3,4) of the companion theorem | 213 s, 134 s, 215 s | `thmA_cells/reimpl_b/s2_highk.log`, `s2_highk_part2.log` |
| cells (16,2), (17,2), (2,7), (7,3), (3,5) of the Table of profiles in dimension 3 | 297 s, 1159 s, 131 s, 1309 s, 755 s | `dim3_table/main/c2_more2.log`, `c2_more3.log` |
| the lemma by the independent program at (2,6) | 1738 s | `independent_checks/logs/lemmaL_2_6.log` (outside `expected/`) |
| further computations: (16,5), (7,7) and second runs | 19–31 min each, several threads | `further_computations/out/quad4_2_4_5_skip0.log`, `…_skip1c.log`, `quad4_7_1_7_skip0.log`, `…_skip1c.log` |

Long runs that *were* re-run while the package was assembled (same machine, `make <claim>-full` in a working copy,
one core per target): every command of the `-full` targets except q = 8 unreduced, the five long cells of the Table of
profiles, `lemmaL 2 6 1` and `bf 3 5 1 5 0`. In particular **q = 7 unreduced was traversed again** (one worker,
1 598 s): N_j, the counts of maximal sets, the twelve 64-bit multiset hashes and the node total 295 769 587 are equal
to those of the stored six-worker run; the q = 11 orbit run, the cells (2,4,5), (2,5,4), (3,3,4) of the companion
theorem and all rows of §4 whose time carries no †. Result of `check_outputs.py` on that working copy for the rows
of the long runs: 52 of the 63 long-run rows were produced and all 52 match; 3 rows are missing (long cells of the
Table of profiles, `lemmaL` at (2,6), `bf` mode 3 at (5,5)) and the 8 rows of q = 8 were not run
(`expected/reference_run/check_outputs_long_runs.md`; that table was produced before the directories of the package
were given their present names, and its command lines and file names were rewritten accordingly; the long runs
were not repeated after the renaming).

sha256 of the stored outputs of the two unreduced runs (all files of the package are in `MANIFEST.sha256`; the two
job records are the cleaned copies of `expected/PATH_SCRUB.md`):

```
0c2ad5d9a8ba7b8e91e4bf3ab8661df003b69be0e7e3b4b216064910509503eb  expected/m2_search/out/q7_summary.json
50eef200844a7787b9907b9df1034109be64deccc77ac4fc76c3ffcbc9a7da3c  expected/m2_search/out/q7_A_full_w0of6.json
eaf64ca074e29fca50de98482525bc790c6c93afac485d92d34c68ee2f3f5a15  expected/m2_search/out/q7_A_full_w1of6.json
a4d5c71d0e06eb17560571ad5f0983bdaa795ae789c467621fec4a3a2bb480ed  expected/m2_search/out/q7_A_full_w2of6.json
03df321c0334789aefebc2ac8f679ff5dd89d758c832b4cdb552045ee919bf86  expected/m2_search/out/q7_A_full_w3of6.json
a1995de8aa0fff5d53c5d97cffc21c7aa8a4aa0c42dd0207dcfd29c8bc665624  expected/m2_search/out/q7_A_full_w4of6.json
cf7ae8011ffb165a5a162bffde5b2fb49a7d825b3ede9a0ff3d19a2092d759e9  expected/m2_search/out/q7_A_full_w5of6.json
7488e0e8c39c09df72f75b1b155a82bebd78c8e498e4e8c026ed54096e21e16b  expected/m2_search/sentinels/job_q7.DONE.json
08659d432f2dd6754e07a6feddd1db38e2e15dd6e9308cd19f811f16e323071d  expected/m2_search/out/q8_summary.json
c0b9924c89c645ee1f15030dd5aa551f8bf3865514b8194e5b9ff80e3c5677f4  expected/m2_search/out/q8_A_full_w0of5.json
f4cd7613d03ea6000999151905b8e8b37fad21add35f852649aa431804fecd4a  expected/m2_search/out/q8_A_full_w1of5.json
e226e18c4f1c04e73a927b38f8c26432b778fdde4c06ff174d3b66a91774fff9  expected/m2_search/out/q8_A_full_w2of5.json
bf7238b38c6e4dfeac7f250ab8fdcf99c864e4ccd307b26cf505a7ca8e53da09  expected/m2_search/out/q8_A_full_w3of5.json
52a49259e8567ab60f8dc0b99694018cc7064816049f61662a696abc24098b22  expected/m2_search/out/q8_A_full_w4of5.json
bbe5fc30eb03612a9dc238ac7cb98718aab8b650028528be7b52a751aaa9fa37  expected/m2_search/sentinels/job_q8.DONE.json
```

`make m2-q7-unreduced JOBS7=6` reproduces the six per-worker files (their `"N"`, `"maximal"` and hash fields; the
`cpu_s` fields differ); with another number of workers only the totals in `q7_summary.json` are comparable, and
`check_outputs.py --full` compares exactly those.

Six stored files are too large to ship (2–40 MB: the complete lists of configurations for q = 4, 5 and the Run B
outputs that embed them). Their sha256 and sizes are in `expected/m2_search/LARGE_FILES_NOT_SHIPPED.sha256`;
`make quick` regenerates all six in `out/m2_search/`. The four text lists are reproduced bit for bit
(`cd out/m2_search && sha256sum q4_A_full.json.configs.txt q4_maximal_partials_through_B1.txt
q5_A_full.json.configs.txt q5_4sets_through_B1.txt`); the two `*_B_full.json` files contain a wall-clock field and are
compared field by field through the canonical hashes.

## 6. Which programs are code-independent of which

- **m = 2 search.** Program C (`runC_codeword.py`) imports the geometry (`geom.Geom`), the search driver
  (`searchB.Searcher`, used for the orbit computation) and the rank routine (`checker.rank_q`) of program B's code
  base. **Only A versus {B, C} is code-independent**: A is a self-contained C program with its own field
  construction and geometry; B and C share `gf.py`, `geom.py`, `checker.py`. A description of A, B, C as three
  programs sharing no code would therefore be too strong. C still tests a different *criterion* (minimum over all
  Q³ − 1 codewords instead of line weights).
- `classify.py`, `validate.py`, `check_partials.py`, `selftest_filter.py`, `rem619_q8.py` belong to the same code
  base as B and C.
- **`reimpl_a/`** (field code `ff.py`), **`reimpl_b/`** (`core.py` + `gf.py`), **`main/`** (`srk.py` + `gf.py`) and
  the **m = 2 search** (`m2_search/code/`) were written separately and share no module with each other. `main/gf.py`
  and `theory/gf.py` are the same file (sha256 `4697b2c1…`): the `theory/` scripts and the `main/` scripts share
  their field arithmetic. Within `main/`, `c7_m2_criterion.py` and `c5_bruteforce.py` are second programs that share
  `srk.py` with `c2_dim3_ext.py`.
- **`independent_checks/`**: own `ff.h`; written from the definitions, without use of the other programs.
- **`further_computations/`**: own `ff.h` (different from that of `independent_checks/`); `pairs3.c`, `quad4.c`
  share primitives; `bf.c` is the independent brute force (same `ff.h`); `bfq2.py`, `arcsub_check*.py` have their own
  field code.
- **`supplementary_checks/code/`**: own `ff.py` (not the `ff.py` of `reimpl_a/`); `thmA_k3.c` is self-contained;
  `lrs_s_classes.py` and `twisted.py` execute the functions of `lrs_dual.py`. **`supplementary_checks/code2/`**: own
  `gfq.py`, no module of `code/`; `lprime_count34.py` imports `lprime.py`; `a5_f1_search.py` imports
  `a5_dual_lib.py`.
- F_32 code: see the sentence after the table of §4.5.

## 7. Statements without a script or without a stored log

1. Two earlier implementations of the F_32 check and of the Computation "q = 2, m ≤ 11", and an exhaustive check of
   the lemma at (3,3) made with one of them, have no script and no log among the sources. They are not in the
   package, and no row of §4 depends on them.
2. The m = 2 search at q = 4 was preceded by a first probe (single implementation): no script, no log.
3. `thmA_cells/reimpl_b/s2_highk.py` lists the cell (2,5,5), for which there is no logged result (the stored
   `s2_highk.log` ends at (2,5,4)); `s2_highk_part2.log` ((3,3,3), (3,3,4), (4,2,3)) was produced with an edited cell
   list that is not stored. The package reproduces all logged cells through `tools/run_cells.py`.
4. The second line of `expected/thmA_cells/reimpl_a/enum23_control.log` (control on 150 random configurations) is
   printed by no stored script (`enum23.py` has no control mode); its first line is reproduced.
5. `expected/dim3_table/reimpl_b/c10_recheck.log` has no script (it restates `c10.log`, which is reproduced, and
   adds m = 5).
6. Table of profiles in dimension 3, cell (3,4) by the lemma-free code: the log is stored
   (`expected/dim3_table/reimpl_b/classify31_cell_3_4.log`) but not its command; reproduced with
   `tools/run_cells.py` (33 s, identical). q blocks of rank 2 in dimension 4, q = 7: stopped run, no information.
7. Stored logs whose producing command differs from the plain script output: `s3_points.log` lacks the
   `rep …: survivors` lines printed by the stored `dim3.py`; `c7.log`, `ext33.log` and `c2_validate_all.log` keep
   only the summary lines; `enum_k3_q3.log` lacks one `B_1 rep 288` line of the t = 4 run; `thmA_k3_small.log` has
   one `== args: …` line per cell, written by the shell loop that called the program (the Makefile writes the same
   lines); `a1_cor610_full.log` lacks the last line of the present script (§4.9). The numbers are identical; the
   checker compares the summary lines.
8. `independent_checks/`: logs exist for four runs only (`independent_checks/NOTE.md`); the other results are re-run
   by `make quick` and compared with the numbers listed in that note.
9. `further_computations/`: by file times the stored binaries `quad4`, `rank2comp`, `arcsub` were older than the
   stored sources `quad4.c`, `rank2comp.c`, `arcsub.c` (which correspond to the later builds `quad4_cert`,
   `rank2comp_v2`, `arcsub_nf`), so the logs written by the earlier binaries have no exactly matching source; build
   flags unrecorded; the job launcher is external. For `quad4` the count lines of the present source are identical
   to the stored first-run logs at every cell run here.
10. `supplementary_checks/code2/lprime.py reduced`: the stored run stops with an error at its tenth pair, (3,4)
    (§4.9); there is no result for that pair.
11. No stored log records its command line, except those named in the conventions of §4.

## 8. Records of the paper

The numbers of the paper are read by its number script from a set of record files (logs and JSON summaries).
`tools/check_records_closure.py [RECORDS_DIR]` checks that every such file is contained in this package: byte for
byte, or — for the records that contained a local directory prefix — after the substitution documented in
`expected/PATH_SCRUB.md`, in which case the sha256 of the record must equal the "sha256 of the original" listed
there. Result for the 125 record files of the paper (`python3 tools/check_records_closure.py`, with the record
directory next to the package): **125 of 125 found; 115 byte-identical, 10 identical after the substitution of the
directory prefix** (one line each: seven `time` lines of `supplementary_checks/expected/code/*.log`, two interpreter
warnings in `ghost_q2.log` and `s2_highk.log`, one `time` line in `c1_q4.log`). `--list` prints the file of the
package that contains each record. When the package was assembled, the paper's number script was also run on these
125 files as taken from the package (the 10 cleaned copies included): it wrote the same file of macros, byte for
byte, as from the records, so no number of the paper depends on a replaced line.

## 9. Manifest

`MANIFEST.sha256` lists the sha256 of every file of the package (itself excepted); `make check-manifest` or
`sha256sum -c MANIFEST.sha256` verifies it. `build/` and `out/` are not part of the package (`make clean` removes
them).
