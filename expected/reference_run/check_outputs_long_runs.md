# Long runs re-run while the package was assembled

Rows of `check_outputs.py --full` that belong to the `-full` targets, as obtained in a working copy of the package on
the reference machine (one core per target; sources identical to the package up to comments). Not part of the
reference run of `make quick`. Differences from a plain `make full`: the q = 7 unreduced run used one worker
(`JOBS7=1`); the five long cells of the Table of profiles in dimension 3, `lemmaL 2 6 1`, `bf 3 5 1 5 0` and the q = 8
unreduced run were not run (rows MISSING / absent below). The table was produced before the directories of the
package were given their present names: the columns "part", "what is compared" and "grading" are those of the present
`check_outputs.py`, the directory names in the command lines were rewritten, and the columns "produced", "expected",
"time" and "status" are unchanged. The long runs were not repeated after the renaming.

| part | what is compared | command(s) | produced | expected | time | grading | status |
|---|---|---|---|---|---|---|---|
| lemma | check_L (3,4): normalised scattered g / non-monomial | `python3 lemma/reimpl_a/check_L.py 8,2 9,2 4,3 5,3 2,5 3,4` | [["36162","36160"]] | [["36162","36160"]]; in stored log | 244.4 s | exhaustive | match |
| lemma | check_L: log, all six large pairs incl. (5,3), (3,4) | `python3 lemma/reimpl_a/check_L.py 8,2 9,2 4,3 5,3 2,5 3,4` | 7/7 lines (whole log) | = stored L_big.log | 244.4 s | exhaustive | match |
| lemma | flock_checks B: log, all 11 pairs | `python3 lemma/theory/flock_checks.py B` | 11/11 lines (whole log) | = stored flock_B.log | 57.7 s | exhaustive | match |
| lemma | independent program lemmaL (2,6) |  |  |  |  | exhaustive | MISSING |
| m=2 | q=11 program B, orbit mode: c_j | `sh m2_search/code/run_orbit.sh 11 11 2 out/m2_search` | {"10":54,"2":1,"3":22329,"4":40158,"5":14... | {"10":54,"2":1,"3":22329,"4":40158,"5...; = stored q11_B_orbit.json | 247.5 s | orbit-reduced | match |
| m=2 | q=11 program B, orbit mode: number of orbits | `sh m2_search/code/run_orbit.sh 11 11 2 out/m2_search` | 1 | 1; = stored q11_B_orbit.json | 247.5 s | orbit-reduced | match |
| m=2 | q=11 program B, orbit mode: N_2 = q^5(q-1)^2 | `sh m2_search/code/run_orbit.sh 11 11 2 out/m2_search` | 16105100 | 16105100; = stored q11_B_orbit.json | 247.5 s | orbit-reduced | match |
| m=2 | q=11 program B, orbit mode: implied N_j | `sh m2_search/code/run_orbit.sh 11 11 2 out/m2_search` | {"10":96630600,"2":16105100,"3":179805388... | = stored q11_B_orbit.json | 247.5 s | orbit-reduced | match |
| m=2 | q=11 program A, same representative: c_j | `sh m2_search/code/run_orbit.sh 11 11 2 out/m2_search` | {"10":54,"2":1,"3":22329,"4":40158,"5":14... | {"10":54,"2":1,"3":22329,"4":40158,"5...; = stored q11_A_reps.json | 247.5 s | orbit-reduced | match |
| m=2 | q=11 program A, own first admissible subline: c_j | `sh m2_search/code/run_orbit.sh 11 11 2 out/m2_search` | {"10":54,"2":1,"3":22329,"4":40158,"5":14... | {"10":54,"2":1,"3":22329,"4":40158,"5...; = stored q11_A_first.json | 247.5 s | orbit-reduced | match |
| m=2 | q=9: largest sets found are MSRD with q-1 blocks (d = 14) | `python3 m2_search/code/check_partials.py 9 1 out/m2_search/q9_partials_checked.json` | {"available":35,"checked":[{"MSRD":true,"... | = stored q9_partials_checked.json | 31.3 s | positive control, codeword level | match |
| m=2 | Remark 6.19 family at q = 8 | `python3 m2_search/code/rem619_q8.py out/m2_search/rem619_q8.json` | [{"a":1,"checker_MSRD":false,"d":3,"norm"... | = stored rem619_q8.json | 15.6 s | control | match |
| m=2 | q=7 unreduced, program A: N | `python3 m2_search/code/aggregate.py 7 1 out/m2_search/q7_summary.json` | {"1":1,"2":605052,"3":199969686,"4":80673... | = stored q7_summary.json | 0.0 s | exhaustive (B_1 fixed), one program; B through the orbit identity | match |
| m=2 | q=7 unreduced, program A: maximal | `python3 m2_search/code/aggregate.py 7 1 out/m2_search/q7_summary.json` | {"3":124943238,"4":56471520,"6":2420208} | = stored q7_summary.json | 0.0 s | exhaustive (B_1 fixed), one program; B through the orbit identity | match |
| m=2 | q=7 unreduced, program A: hash_sum | `python3 m2_search/code/aggregate.py 7 1 out/m2_search/q7_summary.json` | {"1":"22e5c48580f06755","2":"c424ba6666cc... | = stored q7_summary.json | 0.0 s | exhaustive (B_1 fixed), one program; B through the orbit identity | match |
| m=2 | q=7 unreduced, program A: hash_xor | `python3 m2_search/code/aggregate.py 7 1 out/m2_search/q7_summary.json` | {"1":"22e5c48580f06755","2":"d97056722add... | = stored q7_summary.json | 0.0 s | exhaustive (B_1 fixed), one program; B through the orbit identity | match |
| m=2 | q=7 unreduced, program A: maxhash_sum | `python3 m2_search/code/aggregate.py 7 1 out/m2_search/q7_summary.json` | {"3":"7f683b4d22210a52","4":"1aa4b3fd85b4... | = stored q7_summary.json | 0.0 s | exhaustive (B_1 fixed), one program; B through the orbit identity | match |
| m=2 | q=7 unreduced, program A: maxhash_xor | `python3 m2_search/code/aggregate.py 7 1 out/m2_search/q7_summary.json` | {"3":"c0a76e615a0af95c","4":"1998776d7dae... | = stored q7_summary.json | 0.0 s | exhaustive (B_1 fixed), one program; B through the orbit identity | match |
| m=2 | q=7 unreduced, program A: total_nodes | `python3 m2_search/code/aggregate.py 7 1 out/m2_search/q7_summary.json` | 295769587 | 295769587; = stored q7_summary.json | 0.0 s | exhaustive (B_1 fixed), one program; B through the orbit identity | match |
| m=2 | q=7 unreduced, program A: comparison | `python3 m2_search/code/aggregate.py 7 1 out/m2_search/q7_summary.json` | {"B_orbit_identity_holds":true,"B_orbit_i... | = stored q7_summary.json | 0.0 s | exhaustive (B_1 fixed), one program; B through the orbit identity | match |
| m=2 | enum_k3 q=4, 5 | `python3 m2_search/reimpl_a/enum_k3.py 4 4`<br>`python3 m2_search/reimpl_a/enum_k3.py 4 4 full`<br>`… (5 commands, see Makefile)` | 10/10 lines | = stored enum_k3_q4.log | 119.3 s | exhaustive (q=4); B_1 in normal form (q=5) | match |
| thm A | s2_highk long cells (2,4,5) (2,5,4) (3,3,4) | `python3 tools/run_cells.py thmA_cells/reimpl_b/s2_highk.py run 2,4,5 2,5,4 3,3,4` | [["2","4","5","30","[1, 2, 28, 336, 2688]... | [["2","4","5","30","[1, 2, 28, 336, 2...; in stored log | 566.8 s | exhaustive | match |
| thm A | independent program thmAq2, (m,k) = (6,3), (6,4), (6,5) | `build/independent/thmAq2 6 3`<br>`build/independent/thmAq2 6 4`<br>`… (3 commands, see Makefile)` | 9/9 lines | = stored thmAq2_m6.log | 93.6 s | exhaustive, single implementation | match |
| points | c2_dim3_ext, three points, (2,7) | `python3 dim3_table/main/c2_dim3_ext.py 2 1 7 3` | [["18","6","12"]] | [["18","6","12"]]; in stored log | 71.7 s | exhaustive in the normal form | match |
| points | dim3 points (4,3) | `python3 dim3_table/reimpl_b/dim3.py 4 3 points` | 18/18 lines (whole log) | = stored s3_points_43.log | 24.0 s | exhaustive | match |
| points | triple_construct: full log incl. (8,3), (4,5) | `python3 dim3_table/reimpl_b/triple_construct.py` | 16/16 lines (whole log) | = stored triple_construct.log | 82.0 s | all lines of one system per cell | match |
| F_32 | s1_check: d for (5,1^4) k=4, (5,1^3) k=4, (5,1^5) k=5 (polynomial basis) | `python3 f32/reimpl_b/s1_check.py` | [["4","4","6","True"],["3","4","5","True"... | [["4","4","6","True"],["3","4","5","T...; in stored log | 49.6 s | exhaustive (all codewords, two bases, duals) | match |
| F_32 | s1_check: log (weight distributions) | `python3 f32/reimpl_b/s1_check.py` | 18/18 lines (whole log) | = stored s1_check.log | 49.6 s | exhaustive | match |
| F_32 | c3 (Python): hyperplane histogram of (5,1^4), k=4 | `python3 f32/main/c3_counterexample.py` | ["[(0, 8680), (1, 18910), (2, 5270), (3, ... | ["[(0, 8680), (1, 18910), (2, 5270), ...; in stored log | 77.9 s | exhaustive | match |
| F_32 | c3 (Python): log | `python3 f32/main/c3_counterexample.py` | 18/18 lines (whole log) | = stored c3.log | 77.9 s | exhaustive | match |
| F_32 | f128_k5: (7,1,1,1), K=5 over F_128 | `python3 f32/reimpl_b/f128_k5.py` | 12/12 lines (whole log) | = stored f128_k5.log | 66.6 s | single implementation | match |
| dim 2 | s4_orbits: full log incl. (4,4) | `python3 dim2/reimpl_b/s4_orbits.py` | 15/15 lines (whole log) | = stored s4_orbits.log | 36.8 s | definition-level orbit count | match |
| dim 2 | c9_checks: full log (Burnside = orbit enumeration, [2]) | `python3 dim2/main/c9_checks.py` | 25/25 lines (whole log) | = stored c9.log | 465.8 s | orbit enumeration on functions s | match |
| dim 3 a | table of profiles in dim 3, cell (3,4) with the lemma-free code | `python3 tools/run_cells.py dim3_table/reimpl_b/classify31.py run 3,4` | [["160","2","0","0","0"]] | [["160","2","0","0","0"]]; in stored log | 33.2 s | lemma-free re-implementation | match |
| dim 3 a | table of profiles in dim 3, c2_dim3_ext: long cells (16,2) (17,2) (2,7) (7,3) (3,5) |  |  |  |  | single implementation except (2,7) | MISSING |
| dim 3 a | c2_validate_all (summary lines) | `python3 dim3_table/main/c2_validate_all.py` | 14/14 lines | = stored c2_validate_all.log | 164.8 s | control | match |
| dim 3 a | c5_bruteforce pts q=4 | `python3 dim3_table/main/c5_bruteforce.py pts 2 2 2`<br>`python3 dim3_table/main/c5_bruteforce.py pts 2 2 3` | [["2","3840"],["3","0"]] | [["2","3840"],["3","0"]]; in stored log | 42.1 s | definition-level brute force | match |
| dim 3 b | rank-2 blocks in dim 3, pure_dim3 q=4: compatible / triples / per-B_2 split | `python3 dim3_table/reimpl_b/pure_dim3.py 3 4` | [["9216","",""],["","32256",""],["","","{... | [["9216","",""],["","32256",""],["","...; in stored log | 29.3 s | exhaustive (B_1 fixed) | match |
| dim 3 b | rank-2 blocks in dim 3, c6_pure_dim3 q=5: systems; all concurrent+ext2 | `python3 dim3_table/main/c6_pure_dim3.py 5 1` | [["9",""],["","9"]] | [["9",""],["","9"]]; in stored log | 131.2 s | single implementation for the split | match |
| dim 4 | q rank-2 blocks in dim 4, full4_control (positive control of the lift) | `python3 dim3_table/reimpl_b/full4_control.py` | 6/6 lines (whole log) | = stored full4_control.log | 40.1 s | control | match |
| further | quad4 (q,m)=(8,5): candidates, solutions, joined, consistent, k=4 | `build/further/quad4 2 3 5 0` | [["24266304","72","144","0","0"]] | [["24266304","72","144","0","0"]]; in stored log | 16.0 s | single implementation, >= 2 stored runs | match |
| further | quad4 (q,m)=(9,5): candidates, solutions, joined, consistent, k=4 | `build/further/quad4 3 2 5 0` | [["52080336","76","128","0","0"]] | [["52080336","76","128","0","0"]]; in stored log | 40.8 s | single implementation, >= 2 stored runs | match |
| further | quad4 (q,m)=(4,7): candidates, solutions, joined, consistent, k=4 | `build/further/quad4 2 2 7 0` | [["19659600","36","72","0","0"]] | [["19659600","36","72","0","0"]]; in stored log | 9.3 s | single implementation, >= 2 stored runs | match |
| further | quad4 (q,m)=(5,7): candidates, solutions, joined, consistent, k=4 | `build/further/quad4 5 1 7 0` | [["158201100","42","48","0","0"]] | [["158201100","42","48","0","0"]]; in stored log | 103.0 s | single implementation, >= 2 stored runs | match |
| further | quad4 (q,m)=(11,5): candidates, solutions, joined, consistent, k=4 | `build/further/quad4 11 1 5 0` | [["187848720","100","192","0","0"]] | [["187848720","100","192","0","0"]]; in stored log | 185.3 s | single implementation, >= 2 stored runs | match |
| further | quad4 (q,m)=(4,9): candidates, solutions, joined, consistent, k=4 | `build/further/quad4 2 2 9 0` | [["314571600","36","72","0","0"]] | [["314571600","36","72","0","0"]]; in stored log | 225.7 s | single implementation, >= 2 stored runs | match |
| further | quad4 (q,m)=(3,11): candidates, solutions, joined, consistent, k=4 | `build/further/quad4 3 1 11 0` | [["717441300","10","0","0","0"]] | [["717441300","10","0","0","0"]]; in stored log | 501.6 s | single implementation, >= 2 stored runs | match |
| further | quad4 (q,m)=(4,10): candidates, solutions, joined, consistent, k=4 | `build/further/quad4 2 2 10 0` | [["201326400","8","0","0","0"]] | [["201326400","8","0","0","0"]]; in stored log | 192.8 s | single implementation, >= 2 stored runs | match |
| further | quad4 (q,m)=(13,5): candidates, solutions, joined, consistent, k=4 | `build/further/quad4 13 1 5 0` | [["539115984","124","224","0","0"]] | [["539115984","124","224","0","0"]]; in stored log | 669.1 s | single implementation, >= 2 stored runs | match |
| further | bf mode 3 (independent pair list), (4,5) | `build/further/bf 3 2 2 5 0` | [["196416","24"]] | [["196416","24"]]; in stored log | 14.7 s | independent code | match |
| further | bf mode 4, (3,5): normal forms / solutions | `build/further/bf 4 3 1 5 0` | [["8433216","0"]] | [["8433216","0"]]; in stored log | 93.8 s | independent code | match |
| further | bf mode 4, (3,5): log | `build/further/bf 4 3 1 5 0` | 4/4 lines (whole log) | = stored bf4_3_1_5.log | 93.8 s | independent code | match |
| further | bf mode 3, (3,7) | `build/further/bf 3 3 1 7 0` | [["983700","6"]] | [["983700","6"]]; in stored log | 27.6 s | independent code | match |
| further | bf mode 3, (5,5) |  |  |  |  | independent code | MISSING |
| lemma | gfcheck (Lemma L): (4,3) | `build/further/gfcheck 2 2 3` | 4/4 lines | = stored gfcheck.log | 19.6 s | exhaustive, single line of programs | match |
