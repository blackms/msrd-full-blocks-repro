# Reproducibility package -- MSRD codes next to q-1 full blocks (computations of the sections "Computations" and
# "Further computations" of the paper, and the supplementary checks behind individual sentences).
#
#   make quick            everything whose single commands take less than about five minutes; about twenty minutes in
#                         total on one core (the supplementary checks are about half of it)
#   make full             quick + the long runs (hours; see README.md, "Not reproduced by make quick")
#   make <claim>          lemma  m2-search  thmA-cells  thmCD  f32  dim2  dim3-table  further  supplementary  (quick part)
#   make <claim>-full     the long part of that claim (there is none for "supplementary")
#   python3 check_outputs.py        after make quick (or make full): compare out/ with the stored outputs
#   make check-manifest   verify MANIFEST.sha256
#   make clean            remove build/ and out/
#
# Compiler flags.  Every C program of the package is built with  $(CC) -O2  (further_computations/ and
# supplementary_checks/: -O2 -fopenmp; only bf.c, quad4.c and thmA_k3.c contain OpenMP pragmas).  All timings in
# README.md were measured with these flags and one thread.  Stored timings obtained with other flags: the unreduced
# q = 8 run of the m = 2 search (binary "msrdA_fast", -O3 -march=native; target build/msrdA_fast below), and the stored
# timings of further_computations/ (build flags of the stored binaries were not recorded; e.g. bf mode 4 at (3,5):
# stored 17.4 s, 94 s here).  Flags and thread counts do not change any count.

# CC is set unconditionally (make predefines CC = cc, so "?=" would not take effect); override with  make CC=...
SHELL   := /bin/sh
PY      ?= python3
CC      = gcc
CFLAGS  ?= -O2
OMPFLAG ?= -fopenmp
FASTFLAGS ?= -O3 -march=native
OMP_NUM_THREADS ?= 1
JOBS7   ?= 4
JOBS8   ?= 4
export OMP_NUM_THREADS
export PYTHONDONTWRITEBYTECODE = 1
export PY

B := build
O := out
R := tools/run.sh
CELLS := $(PY) tools/run_cells.py

.PHONY: quick full build clean check check-manifest manifest \
        lemma m2-search thmA-cells thmCD f32 dim2 dim3-table further independent \
        lemma-full m2-search-full thmA-cells-full thmCD-full f32-full dim2-full dim3-table-full further-full \
        m2-q7-unreduced m2-q8-unreduced further-inplace ind-lemma ind-thmA ind-thmD ind-thmE ind-thmF supplementary

quick: lemma m2-search thmA-cells thmCD f32 dim2 dim3-table further supplementary
	@echo "make quick finished; now run:  $(PY) check_outputs.py"

full: quick lemma-full m2-search-full thmA-cells-full thmCD-full f32-full dim2-full dim3-table-full further-full
	@echo "make full finished; now run:  $(PY) check_outputs.py --full"

independent: ind-lemma ind-thmA ind-thmD ind-thmE ind-thmF

check:
	$(PY) check_outputs.py

check-manifest:
	sha256sum --quiet -c MANIFEST.sha256 && echo "MANIFEST.sha256: all files match"

# maintainer target: rewrite MANIFEST.sha256 (every file of the package except the manifest, build/ and out/)
manifest:
	find . -type f ! -path './build/*' ! -path './out/*' ! -name MANIFEST.sha256 ! -name '*.pyc' | LC_ALL=C sort | xargs sha256sum > MANIFEST.sha256
	@wc -l MANIFEST.sha256

clean:
	rm -rf $(B) $(O)
	cd further_computations/code && rm -f arcsub bf bf332 certcheck certcheck3 gfcheck mono5 mono5c pairs3 quad4 quad4_cert rank2comp rank2comp_v2 rank2q2 validate

# ---------------------------------------------------------------------------------------------------- binaries
INDPROGS := lemmaL thmA3 thmA3b thmA3c thmA3d thmA3e thmAq2 thmD thmE
FURPROGS := arcsub bf bf332 certcheck certcheck3 gfcheck mono5 mono5c pairs3 quad4 rank2comp rank2q2 validate
INDBIN := $(addprefix $(B)/independent/,$(INDPROGS))
FURBIN := $(addprefix $(B)/further/,$(FURPROGS))

build: $(B)/msrdA $(B)/c8_verify_cex $(INDBIN) $(FURBIN) $(B)/supplementary/thmA_k3

$(B)/msrdA: m2_search/code/msrdA.c
	@mkdir -p $(B)
	$(CC) $(CFLAGS) -o $@ $<

$(B)/msrdA_fast: m2_search/code/msrdA.c
	@mkdir -p $(B)
	$(CC) $(FASTFLAGS) -o $@ $<

$(B)/c8_verify_cex: f32/main/c8_verify_cex.c
	@mkdir -p $(B)
	$(CC) $(CFLAGS) -o $@ $<

$(B)/independent/%: independent_checks/code/%.c independent_checks/code/ff.h
	@mkdir -p $(B)/independent
	$(CC) $(CFLAGS) -o $@ $<

$(B)/further/%: further_computations/code/%.c further_computations/code/ff.h
	@mkdir -p $(B)/further
	$(CC) $(CFLAGS) $(OMPFLAG) -o $@ $< -lm

$(B)/supplementary/thmA_k3: supplementary_checks/code/thmA_k3.c
	@mkdir -p $(B)/supplementary
	$(CC) $(CFLAGS) $(OMPFLAG) -o $@ $<

# the stored batch scripts (further_computations/code/run_batch_*.sh) expect the binaries next to them
further-inplace: $(FURBIN)
	cp $(FURBIN) further_computations/code/
	cp $(B)/further/quad4 further_computations/code/quad4_cert
	cp $(B)/further/rank2comp further_computations/code/rank2comp_v2

# ---------------------------------------------------------------------------------------------------- the lemma on partitions of the projective line
L := $(O)/lemma
lemma: ind-lemma
	$(R) $(L)/flock_A.log $(PY) lemma/theory/flock_checks.py A
	$(R) $(L)/flock_C.log $(PY) lemma/theory/flock_checks.py C
	$(R) $(L)/flock_B_quick.log $(CELLS) lemma/theory/flock_checks.py part_B 2,2 3,2 4,2 5,2 2,3 3,3 4,3 2,4 2,5
	$(R) $(L)/minor_checks.log $(PY) lemma/theory/minor_checks.py
	$(R) $(L)/check_L_small.log $(PY) lemma/reimpl_a/check_L.py 3,2 4,2 5,2 7,2 2,3 3,3 2,4
	$(R) $(L)/check_L_big_quick.log $(PY) lemma/reimpl_a/check_L.py 8,2 9,2 4,3 2,5
	$(R) $(L)/check_GF.log $(PY) lemma/reimpl_a/check_GF.py
	$(R) $(L)/dim2_lemma_free.log $(PY) lemma/reimpl_b/dim2_lemma_free.py

lemma-full: $(B)/independent/lemmaL
	$(R) $(L)/flock_B.log $(PY) lemma/theory/flock_checks.py B
	$(R) $(L)/check_L_big.log $(PY) lemma/reimpl_a/check_L.py 8,2 9,2 4,3 5,3 2,5 3,4
	$(R) $(O)/independent_checks/lemmaL_2_6.log $(B)/independent/lemmaL 2 6 1

ind-lemma: $(B)/independent/lemmaL
	@rm -f $(O)/independent_checks/lemmaL.log*
	set -e; for c in "2 2 1" "2 3 1" "2 4 1" "2 5 1" "3 2 1" "3 3 1" "3 4 1" "2 4 2" "2 6 2" "5 2 1" "5 3 1" "7 2 1" "2 6 3" "3 4 2"; do \
	  $(R) -a $(O)/independent_checks/lemmaL.log $(B)/independent/lemmaL $$c; done

# ---------------------------------------------------------------------------------------------------- Problem 6.16 for m = 2
M := $(O)/m2_search
MC := m2_search/code
m2-search: $(B)/msrdA
	@mkdir -p $(M)
	$(R) $(M)/q3_A_full.log $(B)/msrdA 3 2 3 3 full 1 0 $(M)/q3_A_full.json 3
	$(R) $(M)/q4_A_full.log $(B)/msrdA 2 4 4 4 full 1 0 $(M)/q4_A_full.json 3
	$(R) $(M)/q5_A_full.log $(B)/msrdA 5 2 5 5 full 1 0 $(M)/q5_A_full.json 4
	$(R) $(M)/q3_B_full.log $(PY) $(MC)/searchB.py 3 full --collect 3 --out $(M)/q3_B_full.json
	$(R) $(M)/q4_B_full.log $(PY) $(MC)/searchB.py 4 full --collect 3 --out $(M)/q4_B_full.json
	$(R) $(M)/q5_B_full.log $(PY) $(MC)/searchB.py 5 full --collect 4 --out $(M)/q5_B_full.json
	$(R) $(M)/run_orbit_q3.log sh $(MC)/run_orbit.sh 3 3 2 $(M)
	$(R) $(M)/run_orbit_q4.log sh $(MC)/run_orbit.sh 4 2 4 $(M)
	$(R) $(M)/run_orbit_q5.log sh $(MC)/run_orbit.sh 5 5 2 $(M)
	$(R) $(M)/run_orbit_q7.log sh $(MC)/run_orbit.sh 7 7 2 $(M)
	$(R) $(M)/run_orbit_q8.log sh $(MC)/run_orbit.sh 8 2 6 $(M)
	$(R) $(M)/run_orbit_q9.log sh $(MC)/run_orbit.sh 9 3 4 $(M)
	$(R) $(M)/q3_summary.log $(PY) $(MC)/aggregate.py 3 1 $(M)/q3_summary.json
	$(R) $(M)/q4_summary.log $(PY) $(MC)/aggregate.py 4 1 $(M)/q4_summary.json
	$(R) $(M)/q5_summary.log $(PY) $(MC)/aggregate.py 5 1 $(M)/q5_summary.json
	$(R) $(M)/q3_C_codeword.log $(PY) $(MC)/runC_codeword.py 3 $(M)/q3_C_codeword.json
	$(R) $(M)/q4_C_codeword.log $(PY) $(MC)/runC_codeword.py 4 $(M)/q4_C_codeword.json
	$(R) $(M)/q5_C_codeword.log $(PY) $(MC)/runC_codeword.py 5 $(M)/q5_C_codeword.json
	$(R) $(M)/q3_canon.log $(PY) $(MC)/canon_hash.py 3 3 $(M)/q3_solutions_sha.json $(M)/q3_solutions_through_B1.txt
	$(R) $(M)/q4_canon.log $(PY) $(MC)/canon_hash.py 4 3 $(M)/q4_max_partials_sha.json $(M)/q4_maximal_partials_through_B1.txt
	$(R) $(M)/q5_canon.log $(PY) $(MC)/canon_hash.py 5 4 $(M)/q5_max_partials_sha.json $(M)/q5_4sets_through_B1.txt
	$(R) $(M)/q3_classes.log $(PY) $(MC)/classify.py 3 $(M)/q3_classes.json
	$(R) $(M)/validation.log $(PY) $(MC)/validate.py $(M)/validation.json
	$(R) $(M)/selftest_filter.log $(PY) $(MC)/selftest_filter.py $(M)/selftest_filter.json
	$(R) $(M)/q4_partials.log $(PY) $(MC)/check_partials.py 4 7 $(M)/q4_partials_checked.json
	$(R) $(M)/q5_partials.log $(PY) $(MC)/check_partials.py 5 9 $(M)/q5_partials_checked.json
	$(R) $(M)/q7_partials.log $(PY) $(MC)/check_partials.py 7 2 $(M)/q7_partials_checked.json
	$(R) $(M)/q8_partials.log $(PY) $(MC)/check_partials.py 8 1 $(M)/q8_partials_checked.json
	$(R) $(M)/enum32.log $(PY) m2_search/reimpl_a/enum32.py
	$(R) $(M)/enum_k3_q3.log $(PY) m2_search/reimpl_a/enum_k3.py 3 3 full
	$(R) -a $(M)/enum_k3_q3.log $(PY) m2_search/reimpl_a/enum_k3.py 3 3
	$(R) -a $(M)/enum_k3_q3.log $(PY) m2_search/reimpl_a/enum_k3.py 3 4
	$(R) $(M)/check_T_32.log $(PY) m2_search/reimpl_a/check_T.py 32 tri
	$(R) $(M)/check_T_lrs.log $(PY) m2_search/reimpl_a/check_T.py lrs
	$(R) $(M)/m2_checks.log $(PY) m2_search/theory/m2_checks.py

m2-search-full: m2-q7-unreduced
	$(R) $(M)/rem619_q8.log $(PY) $(MC)/rem619_q8.py $(M)/rem619_q8.json
	$(R) $(M)/q9_partials.log $(PY) $(MC)/check_partials.py 9 1 $(M)/q9_partials_checked.json
	$(R) $(M)/run_orbit_q11.log sh $(MC)/run_orbit.sh 11 11 2 $(M)
	$(R) $(M)/enum_k3_q4.log $(PY) m2_search/reimpl_a/enum_k3.py 4 4
	$(R) -a $(M)/enum_k3_q4.log $(PY) m2_search/reimpl_a/enum_k3.py 4 4 full
	$(R) -a $(M)/enum_k3_q4.log $(PY) m2_search/reimpl_a/enum_k3.py 4 3 full
	$(R) -a $(M)/enum_k3_q4.log $(PY) m2_search/reimpl_a/enum_k3.py 5 5
	$(R) -a $(M)/enum_k3_q4.log $(PY) m2_search/reimpl_a/enum_k3.py 5 4
	@echo "q = 8 unreduced (about 6 core-hours) is not part of 'make full': run 'make m2-q8-unreduced' explicitly."

# q = 7 unreduced: 295 769 587 nodes, about 27 CPU-minutes, split over JOBS7 workers (stored run: 6 workers).
# The totals do not depend on the number of workers; the per-worker files do.
# (With one worker the program is called directly: aggregate.py expects the file name q7_A_full.json when W = 1.)
m2-q7-unreduced: $(B)/msrdA
	if [ $(JOBS7) -eq 1 ]; then $(R) $(M)/run_full_q7.log $(B)/msrdA 7 2 7 7 full 1 0 $(M)/q7_A_full.json 7; \
	else $(R) $(M)/run_full_q7.log env BIN=$(B)/msrdA sh $(MC)/run_full_par.sh 7 7 2 $(JOBS7) $(M); fi
	$(R) $(M)/q7_summary.log $(PY) $(MC)/aggregate.py 7 $(JOBS7) $(M)/q7_summary.json

# q = 8 unreduced: 2 340 208 641 nodes, about 6.2 core-hours (stored run: 5 workers, -O3 -march=native binary).
m2-q8-unreduced: $(B)/msrdA_fast
	if [ $(JOBS8) -eq 1 ]; then $(R) $(M)/run_full_q8.log $(B)/msrdA_fast 2 6 8 8 full 1 0 $(M)/q8_A_full.json 8; \
	else $(R) $(M)/run_full_q8.log env BIN=$(B)/msrdA_fast sh $(MC)/run_full_par.sh 8 2 6 $(JOBS8) $(M); fi
	$(R) $(M)/q8_summary.log $(PY) $(MC)/aggregate.py 8 $(JOBS8) $(M)/q8_summary.json

# ---------------------------------------------------------------------------------------------------- cells of the companion theorem
A := $(O)/thmA_cells
thmA-cells: ind-thmA
	$(R) $(A)/s2_highk_quick.log $(CELLS) thmA_cells/reimpl_b/s2_highk.py run 2,2,3 3,2,3 2,3,3 2,3,4 2,4,3 2,4,4 2,5,3 3,3,3 4,2,3
	@rm -f $(A)/s2_k3.log*
	set -e; for c in "2 2" "3 2" "4 2" "5 2" "2 3" "2 4" "2 5" "3 3" "4 3"; do \
	  $(R) -a $(A)/s2_k3.log $(PY) thmA_cells/reimpl_b/dim3.py $$c V; done
	$(R) $(A)/c5_rank2.log $(PY) dim3_table/main/c5_bruteforce.py rank2 3
	$(R) -a $(A)/c5_rank2.log $(PY) dim3_table/main/c5_bruteforce.py rank2 4
	$(R) $(A)/enum23.log $(PY) thmA_cells/reimpl_a/enum23.py
	$(R) $(A)/check_B.log $(PY) thmA_cells/reimpl_a/check_B.py
	$(R) $(A)/ext33.log $(PY) thmA_cells/reimpl_a/ext33.py 3 3

thmA-cells-full: $(B)/independent/thmAq2
	$(R) $(A)/s2_highk_long.log $(CELLS) thmA_cells/reimpl_b/s2_highk.py run 2,4,5 2,5,4 3,3,4
	$(R) $(O)/independent_checks/thmAq2_m6.log $(B)/independent/thmAq2 6 3
	$(R) -a $(O)/independent_checks/thmAq2_m6.log $(B)/independent/thmAq2 6 4
	$(R) -a $(O)/independent_checks/thmAq2_m6.log $(B)/independent/thmAq2 6 5

ind-thmA: $(B)/independent/thmA3 $(B)/independent/thmA3e $(B)/independent/thmAq2
	$(R) $(O)/independent_checks/thmA3e_3_4.log $(B)/independent/thmA3e 3 4 1 2
	$(R) $(O)/independent_checks/thmA3e_5_3.log $(B)/independent/thmA3e 5 3 1 4
	@rm -f $(O)/independent_checks/thmA3e_small.log* $(O)/independent_checks/thmAq2.log*
	set -e; for c in "3 2 1 2" "2 4 2 3" "5 2 1 4" "2 3 1 1" "2 4 1 1" "2 5 1 1" "3 3 1 2" "2 6 2 3"; do \
	  $(R) -a $(O)/independent_checks/thmA3e_small.log $(B)/independent/thmA3e $$c; done
	$(R) $(O)/independent_checks/thmA3_3_2.log $(B)/independent/thmA3 3 2 1 2 0
	set -e; for c in "2 2" "2 3" "3 2" "3 3" "3 4" "4 3" "4 4" "4 5" "5 3" "5 4" "5 5" "5 6"; do \
	  $(R) -a $(O)/independent_checks/thmAq2.log $(B)/independent/thmAq2 $$c; done

# ---------------------------------------------------------------------------------------------------- normal form and points
D3 := $(O)/dim3_table
CD := $(O)/thmCD
thmCD: ind-thmD
	@rm -f $(CD)/c2_triple.log* $(CD)/s3_points.log*
	set -e; for c in "2 1 3 3" "2 2 3 3" "2 1 5 3" "2 2 2 3" "3 1 3 3" "5 1 2 3" "2 3 2 3" "2 1 4 3" "3 1 2 3" "3 1 4 3" "5 1 3 3" "7 1 2 3"; do \
	  $(R) -a $(CD)/c2_triple.log $(PY) dim3_table/main/c2_dim3_ext.py $$c; done
	$(R) $(CD)/c10.log $(PY) dim3_table/main/c10_three_points_q2.py
	set -e; for c in "2 2" "2 3" "2 4" "2 5" "3 2" "3 3" "4 2" "5 2"; do \
	  $(R) -a $(CD)/s3_points.log $(PY) dim3_table/reimpl_b/dim3.py $$c points; done
	$(R) $(CD)/triple_construct_quick.log $(CELLS) dim3_table/reimpl_b/triple_construct.py run 2,3 2,5 2,7 2,9 4,3 2,4 2,6 3,3 4,2 4,4 5,3 3,5 4,3,2 2,9,3

thmCD-full:
	$(R) $(CD)/c2_triple_2_7.log $(PY) dim3_table/main/c2_dim3_ext.py 2 1 7 3
	$(R) $(CD)/s3_points_43.log $(PY) dim3_table/reimpl_b/dim3.py 4 3 points
	$(R) $(CD)/triple_construct.log $(PY) dim3_table/reimpl_b/triple_construct.py

ind-thmD: $(B)/independent/thmD
	@rm -f $(O)/independent_checks/thmD_exh.log* $(O)/independent_checks/thmD_lrs.log*
	set -e; for c in "2 2 1" "2 3 1" "2 4 1" "2 5 1" "3 2 1" "3 3 1" "3 4 1" "2 4 2" "5 2 1" "7 2 1" "2 6 3"; do \
	  $(R) -a $(O)/independent_checks/thmD_exh.log $(B)/independent/thmD exh $$c; done
	set -e; for c in "2 3 1" "2 6 2" "2 9 3" "2 5 1" "2 7 1" "2 10 2" "3 3 1" "2 4 1" "2 8 2" "5 3 1"; do \
	  $(R) -a $(O)/independent_checks/thmD_lrs.log $(B)/independent/thmD lrs $$c; done

# ---------------------------------------------------------------------------------------------------- the code over F_32
F := $(O)/f32
f32: $(B)/c8_verify_cex ind-thmE
	$(R) $(F)/cex_f32.log $(PY) -I f32/cex_f32.py
	@rm -f $(F)/c8.log* $(F)/moore_q2.log*
	set -e; for c in "4 0 1 2 3 0 1 2 3" "4 0 1 2 3 0 1 2" "4 0 1 2 3 1 2 3" "4 0 1 2 3 0 1 3" "5 0 1 2 3 4 0 1 2 3 4" \
	                 "5 0 1 2 3 4 0 1 2 3" "4 0 1 2 4 0 1 2 3" "3 0 1 2 0 1 2" "5 0 1 2 3 4 0 1 2"; do \
	  $(R) -a $(F)/c8.log $(B)/c8_verify_cex $$c; done
	$(R) $(F)/c4_q2_moore.log $(PY) f32/main/c4_q2_moore.py 3 4 5 6 7 8 9 10 11
	set -e; for m in 3 4 5 6 7 8 9 10 11; do \
	  $(R) -a $(F)/moore_q2.log $(PY) f32/reimpl_b/moore_sets.py 2 $$m 6; done
	$(R) $(F)/ghost_q2.log $(PY) f32/reimpl_b/ghost_q2.py

f32-full:
	$(R) $(F)/s1_check.log $(PY) f32/reimpl_b/s1_check.py
	$(R) $(F)/c3.log $(PY) f32/main/c3_counterexample.py
	$(R) $(F)/f128_k5.log $(PY) f32/reimpl_b/f128_k5.py

ind-thmE: $(B)/independent/thmE
	@rm -f $(O)/independent_checks/thmE.log*
	set -e; for c in "2 5 1 2" "2 5 1 3" "2 5 1 4" "2 5 1 5" "2 5 1 4 wd" "2 4 1 4" "2 6 1 4" "2 7 1 4"; do \
	  $(R) -a $(O)/independent_checks/thmE.log $(B)/independent/thmE $$c; done

# ---------------------------------------------------------------------------------------------------- dimension two
D2 := $(O)/dim2
dim2: ind-thmF
	$(R) $(D2)/s4_orbits_quick.log $(CELLS) dim2/reimpl_b/s4_orbits.py run 2,2 2,3 2,4 2,5 2,7 3,2 3,3 3,4 3,5 4,2 4,3 5,2 7,2
	$(R) $(D2)/lrs_dual.log $(PY) dim2/reimpl_b/lrs_dual.py
	$(R) $(D2)/c9_checks_12.log $(CELLS) dim2/main/c9_checks.py check1 -
	$(R) -a $(D2)/c9_checks_12.log $(CELLS) dim2/main/c9_checks.py check2 -

dim2-full:
	$(R) $(D2)/s4_orbits.log $(PY) dim2/reimpl_b/s4_orbits.py
	$(R) $(D2)/c9.log $(PY) dim2/main/c9_checks.py

ind-thmF:
	@rm -f $(O)/independent_checks/thmF.log*
	set -e; for c in "3 2 1 full" "3 3 1 full" "2 4 2 full" "2 3 1 full" "3 4 1 mono" "5 3 1 mono" "2 6 2 mono" "3 5 1 mono" \
	                 "7 3 1 mono" "2 10 2 fast" "5 5 1 fast" "2 9 3 fast" "2 14 2 fast" "3 10 2 fast"; do \
	  $(R) -a $(O)/independent_checks/thmF.log $(PY) independent_checks/code/thmF.py $$c; done

# ---------------------------------------------------------------------------------------------------- classifications in dimension three
dim3-table:
	@rm -f $(D3)/c2_table1_quick.log* $(D3)/c7.log*
	set -e; for c in "2 1 2" "3 1 2" "2 2 2" "5 1 2" "7 1 2" "2 3 2" "3 2 2" "11 1 2" "13 1 2" "2 1 3" "3 1 3" "2 2 3" "5 1 3" \
	                 "2 1 4" "3 1 4" "2 1 5" "2 1 6"; do \
	  $(R) -a $(D3)/c2_table1_quick.log $(PY) dim3_table/main/c2_dim3_ext.py $$c 2; done
	$(R) $(D3)/classify31.log $(PY) dim3_table/reimpl_b/classify31.py
	set -e; for c in "3 1" "2 2" "5 1" "7 1" "2 3"; do \
	  $(R) -a $(D3)/c7.log $(PY) dim3_table/main/c7_m2_criterion.py $$c; done
	$(R) $(D3)/c5_pts_q3.log $(PY) dim3_table/main/c5_bruteforce.py pts 3 1 2
	$(R) -a $(D3)/c5_pts_q3.log $(PY) dim3_table/main/c5_bruteforce.py pts 3 1 3
	$(R) $(D3)/c6_q4.log $(PY) dim3_table/main/c6_pure_dim3.py 2 2
	$(R) $(D3)/pure_dim3_q3.log $(PY) dim3_table/reimpl_b/pure_dim3.py 3
	$(R) $(D3)/c1_q4.log $(PY) dim3_table/main/c1_fullq_dim4.py 2 2
	$(R) $(D3)/c1b_q5.log $(PY) dim3_table/main/c1b_fullq_dim4.py 5 1
	$(R) $(D3)/c1b_q5_three.log $(PY) dim3_table/main/c1b_fullq_dim4.py 5 1 three
	$(R) $(D3)/full4_q4.log $(PY) dim3_table/reimpl_b/full4_q4.py

dim3-table-full:
	@rm -f $(D3)/c2_table1_long.log*
	set -e; for c in "2 4 2" "17 1 2" "2 1 7" "7 1 3" "3 1 5"; do \
	  $(R) -a $(D3)/c2_table1_long.log $(PY) dim3_table/main/c2_dim3_ext.py $$c 2; done
	$(R) $(D3)/classify31_cell_3_4.log $(CELLS) dim3_table/reimpl_b/classify31.py run 3,4
	$(R) $(D3)/c2_validate_all.log $(PY) dim3_table/main/c2_validate_all.py
	$(R) $(D3)/c5_pts_q4.log $(PY) dim3_table/main/c5_bruteforce.py pts 2 2 2
	$(R) -a $(D3)/c5_pts_q4.log $(PY) dim3_table/main/c5_bruteforce.py pts 2 2 3
	$(R) $(D3)/c6_q5.log $(PY) dim3_table/main/c6_pure_dim3.py 5 1
	$(R) $(D3)/pure_dim3.log $(PY) dim3_table/reimpl_b/pure_dim3.py 3 4
	$(R) $(D3)/full4_control.log $(PY) dim3_table/reimpl_b/full4_control.py

# ---------------------------------------------------------------------------------------------------- further computations (single line of programs)
FO := $(O)/further_computations
FB := $(B)/further
further: $(FURBIN)
	@mkdir -p $(FO)
	set -e; for c in "3 1 4" "2 2 4" "3 1 5" "2 2 5" "5 1 5" "7 1 5" "3 1 7" "3 1 8" "3 1 9" "3 1 10"; do \
	  $(R) $(FO)/quad4_$$(echo $$c | tr ' ' '_')_skip0.log $(FB)/quad4 $$c 0; done
	$(R) $(FO)/bf3_3_1_5.log $(FB)/bf 3 3 1 5 0
	@rm -f $(FO)/gfcheck.log*
	set -e; for c in "2 1 3" "3 1 3" "2 1 4"; do \
	  $(R) -a $(FO)/gfcheck.log $(FB)/gfcheck $$c; done
	$(R) $(FO)/gfcheck_2_1_5.log $(FB)/gfcheck 2 1 5
	$(PY) further_computations/code/gen_sys.py 2 1 5 0 4 0,1,2,3 0,0,0,0:0,1,2,3 > $(FO)/sys_f32_k4.txt
	$(R) $(FO)/anchor_f32.log $(FB)/validate $(FO)/sys_f32_k4.txt
	$(R) $(FO)/bfq2_m3.log $(PY) further_computations/code/bfq2.py 3
	$(R) $(FO)/bfq2_m4.log $(PY) further_computations/code/bfq2.py 4

further-full: $(FURBIN)
	$(R) $(FO)/gfcheck_2_2_3.log $(FB)/gfcheck 2 2 3
	set -e; for c in "2 3 5" "3 2 5" "2 2 7" "5 1 7" "11 1 5" "2 2 9" "3 1 11" "2 2 10" "13 1 5"; do \
	  $(R) $(FO)/quad4_$$(echo $$c | tr ' ' '_')_skip0.log $(FB)/quad4 $$c 0; done
	$(R) $(FO)/bf3_2_2_5.log $(FB)/bf 3 2 2 5 0
	$(R) $(FO)/bf4_3_1_5.log $(FB)/bf 4 3 1 5 0
	$(R) $(FO)/bf3_3_1_7.log $(FB)/bf 3 3 1 7 0
	$(R) $(FO)/bf3_5_1_5.log $(FB)/bf 3 5 1 5 0
	@echo "(16,5) and (7,7) [quad4 2 4 5 0, quad4 7 1 7 0: stored runs 19-31 min each with 2-3 threads] and the side searches"
	@echo "of run_batch_c/e/f/i.sh are not launched by make; see README.md."

# ---------------------------------------------------------------------------------------------------- supplementary checks
# Programs behind individual sentences of the paper (README.md, "Supplementary checks").  code/ = first programs,
# code2/ = second programs with their own field code.  Every command takes less than five minutes; the two long ones
# are thmA_k3 3 4 1 (about 2.5 min) and thmA_k3 2 6 1 (about 2 min with one thread).
S1 := $(O)/supplementary_checks/code
S2 := $(O)/supplementary_checks/code2
SC := supplementary_checks/code
SC2 := supplementary_checks/code2
TK3 := $(B)/supplementary/thmA_k3
supplementary: $(TK3)
	@mkdir -p $(S1) $(S2)
	$(R) $(S1)/thmA_k3_q3_m4.log $(TK3) 3 4 1
	$(R) $(S1)/thmA_k3_q2_m6.log $(TK3) 2 6 1
	@rm -f $(S1)/thmA_k3_small.log*
	set -e; for c in "2 2 0" "3 2 0" "2 3 1" "3 3 1" "2 4 1" "2 5 1"; do \
	  echo "== args: $$c" >> $(S1)/thmA_k3_small.log; \
	  $(R) -a $(S1)/thmA_k3_small.log $(TK3) $$c; done
	$(R) $(S1)/a1_cor610.log $(PY) $(SC)/a1_cor610.py
	$(R) $(S1)/a1_cor610_full.log $(PY) $(SC)/a1_cor610.py full
	$(R) $(S1)/a2_reduction.log $(PY) $(SC)/a2_reduction.py
	$(R) $(S1)/a2_sanity_f9.log $(PY) $(SC)/a2_sanity_f9.py
	$(R) $(S1)/g2_g3_f4.log $(PY) $(SC)/g2_g3_f4.py
	$(R) $(S1)/g5_formulas.log $(PY) $(SC)/g5_formulas.py
	$(R) $(S1)/lrs_dual.log $(PY) $(SC)/lrs_dual.py
	$(R) $(S1)/lrs_s_classes.log $(PY) $(SC)/lrs_s_classes.py
	$(R) $(S1)/twisted.log $(PY) $(SC)/twisted.py
	$(R) $(S1)/u1_w.log $(PY) $(SC)/u1_w.py
	$(R) $(S2)/a2_params.log $(PY) $(SC2)/a2_params.py
	$(R) $(S2)/a3_f4_dim3.log $(PY) $(SC2)/a3_f4_dim3.py
	$(R) $(S2)/a4_ghost.log $(PY) $(SC2)/a4_ghost.py
	$(R) $(S2)/a5_dual.log $(PY) $(SC2)/a5_dual.py
	$(R) $(S2)/a5_f1_search.log $(PY) $(SC2)/a5_f1_search.py
	$(R) $(S2)/lprime_count34.log $(PY) $(SC2)/lprime_count34.py
	$(R) $(S2)/lprime_full.log $(PY) $(SC2)/lprime.py full
	$(R) $(S2)/lprime_reduced.log $(CELLS) $(SC2)/lprime.py reduced 2,2 2,3 3,2 3,3 4,2 5,2 2,4 2,5 4,3
