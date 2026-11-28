# RESULTS — Problem 6.16 (m = 2), arXiv:2610.23633v1 — implementation B

Date 2026-11-27. Formulation and proofs: `FORMULATION.md`. All arithmetic exact (integer tables).

## Answer

| q | valid q-set of sublines (= MSRD code, k = 3, q blocks of length 2 over F_{q²}) | max. number of blocks | status |
|---|---|---|---|
| 3 | **yes**, 442 260 systems, **1 class** (PGL(3,9) and PΓL(3,9)); = Thm 6.18 | 3 | exhaustive, A = B unreduced, + C |
| 4 | **none** | 3 = q−1 | exhaustive, A = B unreduced, + orbit runs, + C (codeword level) |
| 5 | **none** | 4 = q−1 | exhaustive, A = B unreduced, + orbit runs, + C (codeword level) |
| 7 | **none** | 6 = q−1 | exhaustive: A unreduced (C program only) + orbit runs of A and B agree, identity S2 exact |
| 8 | **none** | 7 = q−1 | exhaustive: A unreduced (C program only) + orbit runs of A and B agree, identity S2 exact |
| 9 | **none** | 8 = q−1 | exhaustive under S2 only, A and B agree (no unreduced run) |
| 11 | **none** | 10 = q−1 | exhaustive under S2 only, A and B agree (no unreduced run) |

Nothing was sampled in any of the claims above. The only sampled run is the cost estimate made before launching the unreduced q = 8 run (§5).
"Exhaustive under S2" = B_1 fixed (S1) and B_2 restricted to representatives of the H-orbits, H ≤ Stab(B_1) (FORMULATION §4, S2); the orbits are computed, not assumed (always exactly one orbit, of size q⁵(q−1)²).

## 1. Validation (`code/validate.py` → `out/validation.json`, `code/selftest_filter.py`, `code/check_partials.py`)

- Checker `code/checker.py`: all q⁶ codewords, rk_q = log_q |F_q-span of the block entries|; uses no geometry.
- Thm 6.18, (q,m) = (3,2): MSRD for each of the 4 values a with a⁴ = −1; d = 4; weight distribution {0:1, 4:408, 5:96, 6:224} = Cor. 4.4 with (a_0,a_1,a_2,a_4) = (28,12,48,3) (Thm 4.2).
- Perturbations: a with a⁴ = 1 (4 values): d = 3, not MSRD. All 144 single-entry perturbations of the generator matrix (a = 4): 144 fail, 0 pass.
- Three criteria (codewords / hyperplane weights from the definition / sublines (C1),(C2)) agree on all of the above and on 2010 random block sets (q = 3: t = 3, 2; q = 4: t = 3, 4): 0 disagreements (99 MSRD cases among the random t = 2 sets; random t ≥ 3 sets were never MSRD, so the positive side of the agreement at t ≥ 3 rests on the example and on the search outputs below).
- Rem. 6.19 family (3 blocks): q = 5, 7, 8: MSRD ⇔ N(a)³ ≠ 1 (one a per norm class, all classes; q = 8: `out/rem619_q8.json`); q = 4: never MSRD (all three norms).
- Search outputs through the checker: q = 3 all 486 solutions through B_1 pass; q = 4 all 7 three-block sets ⊇ {B_1,B_2}; q = 5 all 9 four-block sets; q = 7 two six-block sets (d = 10); q = 8 one seven-block set (d = 12); q = 9 one eight-block set (d = 14): all MSRD with q−1 blocks (positive control: the search does not over-prune).
- Filter of Run B = definition-level test over all sublines at 55 random nodes + roots (q = 3,4,5).

## 2. Counts with B_1 fixed (N_j = number of valid j-sets of sublines containing B_1)

Unreduced runs. A = `code/msrdA.c` (forbidden points, ascending order, own geometry); B = `code/searchB.py full` (line weights, descending order, own geometry).

| q | N_2 | N_3 | N_4 | N_5 | N_6 | N_7 | N_q | nodes (ΣN_j) | maximal sets by size |
|---|---|---|---|---|---|---|---|---|---|
| 3 | 972 | 486 | | | | | 486 | 1 459 | 3: 486 |
| 4 | 9 216 | 32 256 | 0 | | | | **0** | 41 473 | 3: 32 256 |
| 5 | 50 000 | 1 425 000 | 150 000 | 0 | | | **0** | 1 625 001 | 3: 975 000; 4: 150 000 |
| 7 | 605 052 | 199 969 686 | 80 673 600 | 12 101 040 | 2 420 208 | 0 | **0** | 295 769 587 | 3: 124 943 238; 4: 56 471 520; 6: 2 420 208 |
| 8 | 1 605 632 | 1 543 815 168 | 635 830 272 | 108 380 160 | 43 352 064 | 7 225 344 | **0** | 2 340 208 641 | 3: 1 175 322 624; 4: 491 323 392; 7: 7 225 344 |

- q = 3, 4, 5: A and B give identical N_j, identical maximal counts and identical 64-bit multiset hashes (sum and xor) per size, for all nodes and for maximal nodes (`out/q{3,4,5}_summary.json`: `B_full_equal: true`). Node counts are equal by construction (both visit every valid set through B_1 once); the hashes show they are the same sets.
- q = 7, 8: unreduced run by A only (q = 7: 6 workers, 1 593 CPU-s; q = 8: 5 workers, 22 190 CPU-s, binary built with `-O3 -march=native`, checked equal to the `-O2` build on a q = 7 slice); B in orbit mode; identity (j−1)N_j = Σ_O |O| c_j(O) holds exactly for every j (`out/q7_summary.json`, `out/q8_summary.json`). For q = 7, 8 the unreduced tree was therefore traversed by one program only; the second program enters through the identity.
- N_2 = q⁵(q−1)² in all cases (FORMULATION S3).

Orbit-reduced runs (B_2 = representative r; c_j = number of valid j-sets ⊇ {B_1, r}); python `searchB.py orbit` and C `msrdA reps` (same representative) and C `msrdA reps -` (its own first admissible subline) give identical c_j and maximal counts:

| q | H-orbits on admissible B_2 | c_3 | c_4 | c_5 | c_6 | c_7 | c_8 | c_9 | c_10 | c_q | nodes below (B_1,r) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 3 | 1 (972) | 1 | | | | | | | | 1 | 2 |
| 4 | 1 (9 216) | 7 | 0 | | | | | | | **0** | 8 |
| 5 | 1 (50 000) | 57 | 9 | 0 | | | | | | **0** | 67 |
| 7 | 1 (605 052) | 661 | 400 | 80 | 20 | 0 | | | | **0** | 1 162 |
| 8 | 1 (1 605 632) | 1 923 | 1 188 | 270 | 135 | 27 | 0 | | | **0** | 3 544 |
| 9 | 1 (3 779 136) | 5 557 | 5 595 | 1 825 | 525 | 210 | 35 | 0 | | **0** | 13 748 |
| 11 | 1 (16 105 100) | 22 329 | 40 158 | 14 544 | 6 876 | 3 024 | 1 512 | 432 | 54 | **0** | 88 930 |

Run C (`code/runC_codeword.py`, q = 3, 4, 5): the same reduced tree re-derived at codeword level — every one of the (Q²+Q+1)q(q²+1) blocks is tried as extension of every node and accepted iff min over all Q³−1 nonzero codewords of the sum-rank weight equals N−2: codeword-valid B_2 = 972 / 9 216 / 50 000 (= admissible set), c = (1,1) / (1,7,0) / (1,57,9,0); 8 190 / 167 076 / 5 754 840 block-extension tests. Same result as A and B.

## 3. q = 3 (`code/classify.py` → `out/q3_classes.json`)

- 486 solutions through B_1 (every admissible B_2 has exactly one completion); closure under PGL(3,9): 442 260 = 486·2730/3 solutions in total (as unordered triples of sublines).
- One orbit under PGL(3,9) (stabiliser order 96), hence one under PΓL(3,9) (stabiliser 192). The four systems of Thm 6.18 lie in it. So the MSRD code of Problem 6.16 at (q,m) = (3,2) is unique up to equivalence (FORMULATION §2: G ↦ MG, block permutations, G_i ↦ c_i G_i A_i).
- Invariants: the three lines ℓ_i are not concurrent; characters (a_0,a_1,a_2,a_4) = (28,12,48,3); every point of L lies on exactly one tangent (Prop. 6.17).
- Canonical list `out/q3_solutions_through_B1.txt`, sha256 4bd0ba35…f31f28b, identical from A and B.

## 4. q = 4, q = 5: certificates of "none"

- q = 4: every valid pair extends, every valid triple is maximal (32 256 through B_1). Complete list of the maximal partial configurations through B_1: `out/q4_maximal_partials_through_B1.txt` (sha256 e9cbe6e5…079eef48, identical from A and B). Reduced: the 7 triples ⊇ {B_1, r} admit no fourth block (A, B, and C at codeword level over all 18 564 blocks).
- q = 5: maximal partial configurations through B_1: 975 000 of size 3 and 150 000 of size 4 (multiset hashes identical in A and B; `out/q5_summary.json`); complete list of the 4-sets: `out/q5_4sets_through_B1.txt` (sha256 8bd1be19…8e290613, identical from A and B). Reduced: 57 triples, 9 four-sets ⊇ {B_1, r}, no fifth block (A, B, and C at codeword level over all 84 630 blocks).
- Sizes: no estimate from a sample was needed for q = 5 (the unreduced C run takes 2.7 s, 1 625 001 nodes; python 88 s). The q = 5 job was nevertheless run through the job launcher (`sentinels/job_q5.DONE.json`; `job_q5C.DONE.json` for Run C). `out/q5_B_full.json` was afterwards regenerated inline with `--collect 4` (same counts and hashes) to obtain the 4-set list.

## 5. q = 7, 8, 9, 11

- q = 7: none; unreduced A (`sentinels/job_q7.DONE.json`) + orbit runs; see §2.
- q = 8: none; orbit runs of A and B agree; unreduced A completed (`sentinels/job_q8.DONE.json`, 81 min wall on 5 workers, machine heavily loaded by other jobs towards the end). Its cost had been estimated beforehand from a 1/3000 sample of the level-2 nodes (6.9 s ⇒ ≈ 5.4 core-hours; actual 6.2).
- q = 9, 11: none under S2 (A and B agree; `job_q9`, `job_q11`); no unreduced run (implied N_3 ≈ 1.05·10¹⁰ and 1.8·10¹¹).
- In all cases the largest valid sets have q−1 blocks (the number reached by linearized Reed–Solomon codes); 20 / 27 / 35 / 54 of them contain a given admissible pair for q = 7 / 8 / 9 / 11 (7 / 9 for q = 4 / 5).

## 6. Paper statements checked

No inaccuracy found in the statements checked: Thm 6.18 (incl. the "equivalently" code form), Rem. 6.19 (q = 4, 5, 7; the non-concurrence of the three lines), Prop. 6.17 for m = 2, Cor. 6.14 for (k,m) = (3,2) (t ≤ q; never exceeded), Thm 4.2 / Cor. 4.4 (characters and weight distributions of all codes checked), Lemma 4.6.
Observations beyond the paper (computed here): the example of Thm 6.18 is unique up to equivalence; Problem 6.16 at m = 2 has a negative answer for q = 4, 5, 7, 8, 9, 11.

## 7. Reproduce

```
cd code; gcc -O2 -o msrdA msrdA.c
python validate.py ../out/validation.json; python selftest_filter.py ../out/selftest_filter.json
./msrdA 3 2 3 3 full 1 0 ../out/q3_A_full.json 3;  ./msrdA 2 4 4 4 full 1 0 ../out/q4_A_full.json 3;  ./msrdA 5 2 5 5 full 1 0 ../out/q5_A_full.json 4
python searchB.py Q full --collect C --out ../out/qQ_B_full.json;  python searchB.py Q orbit --collect C --out ../out/qQ_B_orbit.json
sh run_full_par.sh 7 7 2 6;  python aggregate.py 7 6 ../out/q7_summary.json;  BIN=./msrdA_fast sh run_full_par.sh 8 2 6 5;  python aggregate.py 8 5 ../out/q8_summary.json;  sh run_orbit.sh 9 3 4
python classify.py 3 ../out/q3_classes.json;  python runC_codeword.py 5 ../out/q5_C_codeword.json;  python canon_hash.py 4 3 ../out/q4_max_partials_sha.json
```
