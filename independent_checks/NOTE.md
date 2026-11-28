# Independent programs

The programs of this directory form an independent re-implementation: they use their own field layer (`code/ff.h`;
`thmF.py` builds its own tables with numpy) and share no code with the rest of the package. They work from the
definitions only. They are the **only source** for the cell (q,m,k) = (5,3,3) of the companion theorem and for the
q = 2 cells (m,k) = (5,5), (5,6), (6,4), (6,5), so those five cells are **single implementation**; the cells
(3,4,3) and (2,6,3) are also computed by `supplementary_checks/code/thmA_k3.c`.

Sources are verbatim copies; no binary is included. Build: `gcc -O2 -o X X.c` (`make build`, binaries in
`build/independent/`). Field arguments are always `p n e`: Q = p^n, q = p^e, m = n/e.

| program | what it does | usage |
|---|---|---|
| `ff.h` | finite-field layer F_Q ⊇ F_q (log/antilog tables, primitive polynomial found by search), q-polynomial evaluation | included by all C programs |
| `lemmaL.c` | the lemma on partitions of the projective line, lemma-free: enumerates **all** q-polynomials over F_Q, keeps those with θ distinct values f(x)/x not containing 0, finds all exact covers of F^* by q − 1 of the value sets, reports whether every member is a monomial δx^{q^s}, gcd(s,m) = 1, and whether the sets are the norm classes | `lemmaL p n e` |
| `thmA3.c` | the companion theorem / Problem 6.16 in dimension 3 from the definition: a block E of rank 2 plus nb blocks {(f(x),g(x),x)} of rank m; pencil conditions, then all hyperplanes | `thmA3 p n e nb norm` (norm = 1: first block normalised by translations) |
| `thmA3b.c`, `thmA3c.c`, `thmA3d.c`, `thmA3e.c` | successive restructurings of the same search for larger (q,m) (clique pruning on value sets; `thmA3e` adds the exact scan of a single block); `thmA3e` is the version that produced the stored results | `thmA3e p n e nb` |
| `thmAq2.c` | the companion theorem at q = 2 in dimension k: a block of rank k − 1 plus one block of rank m, definition only | `thmAq2 m k` |
| `thmD.c` | Theorem D(i): `exh` = all systems with profile (m^{q−1},1,1,1) in dimension 3 with the points e_1, e_2, e_3 (definition only); `lrs` = the triply extended LRS system on all hyperplanes | `thmD exh p n e`, `thmD lrs p n e` |
| `thmE.c` | Theorem E from the definition: G_k = ({(x, x^q, …, x^{q^{k−1}})}, ⟨e_1⟩, …, ⟨e_k⟩) on all hyperplanes; with `wd` the sum-rank weight distribution | `thmE p n e k [wd]` |
| `thmF.py` | Theorem F(b),(c): equivalence classes of dimension-2 systems with profile (m^{q−1},1,1), counted on value tables; `full` = lemma-free candidates, `mono` = monomial candidates, `fast` = one representative per (norm, exponent) | `thmF.py p n e full\|mono\|fast` |

## Stored logs (`logs/`) and the command lines that produce them

The logs do not record their command lines; the lines below are read off the usage comments of the sources and the
first line of each log, and were confirmed by re-running (identical output apart from the timing lines) for every
entry marked "re-run".

| log | command | result | status |
|---|---|---|---|
| `thmA3e_more.log`, first block | `build/independent/thmA3e 3 4 1 2` | (q,m) = (3,4): 5 715 360 scattered q-polynomials, 12 480 normalised first blocks, **0 MSRD systems** (13.1 s, 0.9 GB) | re-run in `make quick` (12 s), identical |
| `thmA3e_more.log`, second block | `build/independent/thmA3e 5 3 1 4` | (q,m) = (5,3): 29 760 normalised first blocks, **0 MSRD systems** (35.8 s) | re-run in `make quick` (35 s), identical |
| `thmA3e_more.log`, last line | (a third run, stopped by hand after 570 s; `thmA3e` at (7,2) or (8,2)) | no information | not re-run |
| `thmA3c_4_3.log` | `thmA3c 2 6 2 3` (stopped after 390 s) | no information; the cell (4,3,3) was then completed with `thmA3e 2 6 2 3` (no stored log; 1.2 s here: 177 408 scattered q-polynomials, 7 560 normalised first blocks, 0 systems) | `thmA3e 2 6 2 3` re-run in `make quick` |
| `thmAq2_m6.log` | `build/independent/thmAq2 6 3`, `… 6 4`, `… 6 5` | q = 2, m = 6, k = 3, 4, 5: 3 906 / 78 120 / 1 093 680 tuples pass the pencil conditions, **0 MSRD** (25 / 27 / 43 s) | re-run in `make thmA-cells-full`, identical |
| `lemmaL_2_6.log` | `build/independent/lemmaL 2 6 1` | (q,m) = (2,6): all 2^36 q-polynomials, 126 admissible, all unit monomials, one cover (1738 s) | not re-run (`make lemma-full`) |

## Results without a stored log

They are re-run by `make quick` (targets `ind-lemma`, `ind-thmA`, `ind-thmD`, `ind-thmE`, `ind-thmF`; outputs in
`out/independent_checks/`) and compared by `check_outputs.py` with the numbers below:

- `lemmaL` at (2,2), (2,3), (2,4), (2,5), (3,2), (3,3), (3,4), (4,2), (4,3), (5,2), (5,3), (7,2), (8,2), (9,2): one
  cover, only unit monomials ("LEMMA L HOLDS").
- `thmA3e` at (3,2): 192 normalised systems (`thmA3 3 2 1 2 0`: 7 776 unordered = 15 552 ordered pairs next to a fixed
  E); none at (4,2), (5,2), (2,3), (2,4), (2,5), (3,3), (4,3).
- `thmAq2` at (m,k) = (2,2), (2,3), (3,2): systems exist (sanity); none at (3,3), (3,4), (4,3), (4,4), (4,5), (5,3),
  (5,4), (5,5), (5,6).
- `thmD exh`: 98 systems at (2,3), 11 532 at (2,5); none at (2,2), (2,4), (3,2), (3,3), (3,4), (4,2), (5,2), (7,2),
  (8,2). `thmD lrs`: MSRD at (2,3), (4,3), (8,3), (2,5), (2,7), (4,5); not at (3,3), (2,4), (4,4), (5,3).
  The exhaustive run at (5,3) did not finish within its time limit (no information; not in the Makefile).
- `thmE`: G_k over F_32 is MSRD for k = 2, …, 5; weight distribution 6: 29 915, 7: 163 370, 8: 586 210, 9: 269 080;
  the k = 4 analogue over F_16, F_64, F_128 is not MSRD.
- `thmF.py`: number of classes = formula at (3,2), (3,3), (4,2), (2,3) (`full`), (3,4), (5,3), (4,3), (3,5), (7,3)
  (`mono`), (4,5), (5,5), (8,3), (4,7), (9,5) (`fast`): 1, 2, 1, 1, 2, 4, 2, 6, 9, 12, 39, 10, 38, 4179.
