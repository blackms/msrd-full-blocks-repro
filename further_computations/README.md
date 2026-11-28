# Further computations (single line of programs)

Everything in this directory belongs to the computations reported in the section "Further computations" of the paper
and in the table of its appendix. They come from a single line of programs: there is no
independent re-implementation of the reductions these programs rely on, except where the paper says so (the brute
force `bf.c` for the dimension-4 statement at (q,m) = (3,5) and for the lists of pairs at (3,5), (4,5), (5,5),
(3,7)). Nothing here supports a theorem of the paper, only the corrected conjecture of that section. A second run of
the join step and of the brute force at (q,m) = (3,5) with the same sources gave the same output; that is a second
run, not a second program.

- `code/` — sources as stored: `ff.h` (field layer), `pairs3.c`, `quad4.c` (the computation of the table), `bf.c`
  (independent brute force, modes 3 and 4), `certcheck3.c`, `certcheck.c` (certificates from the definition),
  `gfcheck.c` (the lemma on partitions), `validate.c` + `gen_sys.py` (definition-level codeword sweep of a system
  file), `mono5.c`, `mono5c.c`, `arcsub.c`, `arcsub_check.py`, `arcsub_check2.py`, `rank2comp.c`, `bf332.c`,
  `rank2q2.c`, `bfq2.py`, `summ.py`, `summ2.py`, `analyse_sol.py`, and the stored job scripts `run_batch_*.sh`,
  `run_quad4_batch.sh`.
- stored logs: `../expected/further_computations/out/` (213 files, verbatim; `quad4_table.md` is the table of all `quad4` runs, in the
  format printed by `code/summ.py`).

Build: `make build` (top level) compiles every program with `gcc -O2 -fopenmp … -lm` into `build/further/`.
`make further` runs the short cells (see `../README.md`, "Further computations"), `make further-full` the longer
ones.

Caveats recorded while packaging:

- The build flags of the stored binaries are unknown, and the stored timings were obtained with several OpenMP
  threads; they are not comparable with the single-thread `-O2` times of the top-level README.
- By file times, the stored binaries `quad4`, `rank2comp` and `arcsub` were older than the stored sources `quad4.c`,
  `rank2comp.c`, `arcsub.c`; the stored sources correspond to the later builds named `quad4_cert`, `rank2comp_v2`,
  `arcsub_nf` in the batch scripts. Logs written by the earlier binaries therefore have no exactly matching source.
  For `quad4` the present source prints, in addition, one certificate line per joined candidate; its count lines
  (`# step 1`, `# step 2`) are identical to the stored first-run logs at every cell re-run for this package.
- The batch scripts are kept as the record of the stored command lines (only their first comment line was reworded).
  They contain no absolute path, call the binaries as `./name` and write to `../out` relative to themselves;
  `make further-inplace` copies the binaries next to them (`make clean` removes them again). They were launched
  through an external job launcher that is not part of the package.
- Some stored logs are from stopped runs (empty or truncated files, e.g. `gfcheck_3_1_4.log`,
  `quad4_13_1_5_skip0.log`, `quad4_2_4_5_skip1b.log`): no information.
