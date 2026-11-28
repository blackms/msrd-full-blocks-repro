# FORMULATION — Problem 6.16 (m = 2) of arXiv:2610.23633v1, implementation B

Source read: `dl/src/main.tex` (§2.3, §3, §4, §6.2–6.4: Cor. 6.14, Problem 6.16, Prop. 6.17, Thm 6.18, Rem. 6.19).
Notation: Q = q², F_Q ⊃ F_q, k = 3, t = q blocks, n_i = 2, N = 2q, PG(2,Q) = points of F_Q³.

## 0. What must be checked (definition)

A code C = rowspace_{F_Q}(G), G = (G_1|…|G_q), G_i ∈ F_Q^{3×2}, rank G = 3.
wt(c) = Σ_i rk_q(c_i), rk_q(c_i) = dim_{F_q}⟨c_{i,1}, c_{i,2}⟩_{F_q}. Singleton: d ≤ N − k + 1 = 2q − 2.

> **(D)** C is MSRD ⇔ every x ∈ F_Q³∖{0} has Σ_i rk_q(xG_i) ≥ 2q − 2.

`code/checker.py` tests (D) literally (all q⁶ codewords, rank = log_q |F_q-span of the entries|).

## 1. From codewords to hyperplane weights

U_i := F_q-span of the two columns of G_i (⊂ F_Q³). For a line h = PG(H), H = x^⊥: wt_i(h) := dim_{F_q}(U_i ∩ H).

**L1.** rk_q(xG_i) = dim_{F_q}U_i − dim_{F_q}(U_i ∩ x^⊥).
*Proof.* φ_x : U_i → F_Q, u ↦ x·u is F_q-linear; im φ_x = F_q-span of the entries of xG_i (images of a spanning set); ker φ_x = U_i ∩ x^⊥. ∎

**L2 (no degenerate / non-scattered block).** If C is MSRD then dim_{F_q}U_i = 2 ∀i and no U_i lies in a point ⟨v⟩_{F_Q}.
*Proof.* rank G = 3 ⇒ the U_i span F_Q³. Take u ∈ U_i∖{0} and u′ ∈ U_j∖⟨u⟩_{F_Q}; H = ⟨u,u′⟩_{F_Q} has Σ_i wt_i ≥ 2 (u,u′ are F_q-independent if i = j). By L1, d ≤ Σ dim U_i − 2 ≤ N − 2, with equality only if all dim U_i = 2. If U_i ⊂ ⟨v⟩_{F_Q} (F_q-dim 2), take u′ ∈ U_j∖⟨v⟩_{F_Q}: H = ⟨v,u′⟩ has weight ≥ 3 ⇒ d ≤ N − 3. ∎

Hence (Thm 2.20 of the paper, here with a direct proof): **C MSRD ⇔ all U_i are 2-dim, and (W) Σ_i wt_i(h) ≤ 2 for every line h.**

## 2. From subspaces to Baer sublines

For U = ⟨u,v⟩_{F_q}, u,v F_Q-independent: ℓ_U := PG(⟨U⟩_{F_Q}) (a line), B_U := L_U = {⟨λu+μv⟩ : (λ:μ) ∈ PG(1,q)} (q+1 points of ℓ_U, a Baer subline).

**L3.** wt_U(h) = 2 if h = ℓ_U; 1 if h ≠ ℓ_U and h ∩ ℓ_U ∈ B_U; 0 otherwise.
*Proof.* U ∩ H = U ⇔ H ⊇ ⟨U⟩_{F_Q}. Otherwise H ∩ ⟨U⟩_{F_Q} = F_Q w and U ∩ H = U ∩ F_Q w. If w_1, w_2 = c w_1 ∈ U∖{0}, then, in coordinates w.r.t. (u,v), (λ′,μ′) = c(λ,μ) with all four in F_q ⇒ c ∈ F_q; so dim ≤ 1, and it is 1 ⇔ ⟨w⟩ ∈ L_U. ∎

**L4.** L_U = L_{U′} ⇔ U′ = cU for some c ∈ F_Q^*.
*Proof.* (⇐) clear. (⇒) au, bv, c(u+v) ∈ U′ for some a,b,c ∈ F_Q^*; au, bv are an F_q-basis of U′, so c(u+v) = λau + μbv with λ,μ ∈ F_q^*, i.e. a = c/λ, b = c/μ and U′ = ⟨cu,cv⟩_{F_q}. ∎
So blocks up to the block scalars F_Q^* (and GL(2,q) on the columns) ⇔ Baer sublines of lines of PG(2,Q): (Q²+Q+1)·q(q²+1) objects.

**P5 (subline criterion).** Sublines B_1,…,B_t (B_i ⊂ ℓ_i, t ≥ 2) come from an MSRD system ⇔
 (C1) ℓ_i ∩ B_j = ∅ for all i ≠ j;  (C2) no line meets three distinct B_i.
*Proof.* By L3, w(h) := Σ_i wt_i(h) = Σ_i (2[h = ℓ_i] + [h ≠ ℓ_i, h ∩ B_i ≠ ∅]). (⇒) ℓ_i ∩ B_j ≠ ∅ gives w(ℓ_i) ≥ 3; a line meeting three blocks has w ≥ 3. (⇐) If h = ℓ_i, by (C1) no other block meets h (in particular ℓ_j ≠ h), w(h) = 2. Otherwise every block contributes ≤ 1 and at most two meet h by (C2). Spanning: (C1) ⇒ ℓ_1 ≠ ℓ_2. ∎
Call a set S of sublines **valid** if (C1), (C2) hold; validity is hereditary (subsets of valid sets are valid).

> **Problem 6.16, m = 2 ⇔ does a valid set of q Baer sublines exist in PG(2,q²)?**

**Equivalence.** Codes are (semi)linearly equivalent if they differ by G ↦ MG (M ∈ GL(3,Q)), block permutations, G_i ↦ c_i G_i A_i (c_i ∈ F_Q^*, A_i ∈ GL(2,q)) (and a field automorphism). By L4 the classes of MSRD codes with this profile are the orbits of PGL(3,Q) (resp. PΓL(3,Q)) on valid q-sets of sublines.

## 3. Two search formulations

**Run A (forbidden points; `code/msrdA.c`).** For valid S put
F(S) = ⋃_{B∈S} ℓ_B ∪ ⋃_{B≠B′∈S, P∈B, P′∈B′} PP′,  Λ(S) = {lines through a point of ⋃S}.
**Claim A.** For a subline B on ℓ: S ∪ {B} valid, B ∉ S ⇔ ℓ ∉ Λ(S) and B ∩ F(S) = ∅.
*Proof.* (C1) for (B,B′), B′ ∈ S: ℓ ∩ B′ = ∅ ∀B′ ⇔ ℓ ∉ Λ(S); ℓ_{B′} ∩ B = ∅ ∀B′ ⇔ B avoids ⋃ℓ_{B′}. (C2) for (B,B′,B″): a line meeting B′ and B″ in P′ ≠ P″ (disjoint by C1) is P′P″, so (C2) ⇔ B avoids all PP′. B ∈ S is excluded since B ⊂ ℓ_B ⊂ F(S). ∎

**Run B (line weights; `code/searchB.py`).** State w_S(h) = Σ_{B∈S} wt_B(h) (L3). S valid ⇔ max_h w_S ≤ 2 (this is (W) itself).
**Claim B.** S ∪ {B} valid ⇔ w_S(ℓ_B) = 0 and no point of B lies on a line h with w_S(h) = 2.
*Proof.* w_{S∪B}(h) = w_S(h) + 2[h = ℓ_B] + [h ≠ ℓ_B, h ∩ B ≠ ∅]; ≤ 2 ∀h ⇔ w_S(ℓ_B) = 0 and w_S(h) ≤ 1 for all h ≠ ℓ_B through B. ∎
Every accepted child is re-tested with max w ≤ 2 (assert); the filter is compared with the definition-level test over all sublines at random nodes (`selftest_filter.py`).

**Enumeration.** Fix a total order on sublines. DFS from {B_1}: children of S = admissible B beyond the last block (A: ascending ids of its own numbering; B: descending ids of a different numbering). By heredity every valid set ∋ B_1 is visited exactly once. N_j := #{valid j-sets ∋ B_1}; a node is *maximal* if no subline at all is admissible. Both programs report N_j, #maximal by size, and order-independent 64-bit multiset hashes (sum and xor of a hash of the canonical point-coordinate encoding) of all nodes and of all maximal nodes, per size.
The two programs share no code and no tables: C builds the field, PG(2,Q) and the sublines itself (sublines of PG(1,Q) as L_U over all pairs (u,v), transferred to each line by a parametrisation); python builds the sublines as the orbit of B_1 under generators of PGL(3,Q) (count checked = (Q²+Q+1)q(q²+1)). Only the convention "first irreducible polynomial, point code xQ²+yQ+z" is shared, so that hashes are comparable.

## 4. Symmetry reductions (and why nothing is lost)

**S1 (fix B_1).** B_1 := {(x:y:0) : (x:y) ∈ PG(1,q)}. For B = L_{⟨u,v⟩} pick M ∈ GL(3,Q) with Mu = e_1, Mv = e_2: M(B) = B_1. Collineations preserve (C1), (C2). ⇒ a valid q-set exists ⇔ one containing B_1 exists; #(all valid j-sets) = N_j·(Q²+Q+1)q(q²+1)/j.
*This is the only reduction used in the unreduced runs ("full").*

**S2 (orbit representatives for B_2).** Let H ≤ Stab_{PΓL(3,Q)}(B_1) (generators in `geom.py: stab_generators`; the program verifies that each is a collineation and fixes B_1). H permutes the valid sets ∋ B_1. If S ∋ B_1 is valid, |S| = j ≥ 2, B ∈ S∖{B_1}, h ∈ H with hB = r_O (representative of the H-orbit O of B), then hS is a valid j-set ⊇ {B_1, r_O}. With c_j(O) := #{valid j-sets ⊇ {B_1, r_O}}:
 valid j-set exists ⇔ ∃O: c_j(O) > 0, and (double counting (S,B)) **(j−1)·N_j = Σ_O |O|·c_j(O)**.
The identity ties the reduced runs to the unreduced ones exactly. Only H ≤ Stab(B_1) is needed for soundness (not H = Stab(B_1)).

**S3 (one orbit).** Admissible B_2 w.r.t. B_1: lines ℓ_2 missing B_1 (Q(Q−q) = q³(q−1) of them), and sublines of ℓ_2 not through X = ℓ_1∩ℓ_2 (q²(q−1) per line): **N_2 = q⁵(q−1)²**. Stab(B_1) is transitive on them: PGL(2,q) is transitive on ℓ_1∖B_1 (stabiliser of X: order q+1); elations with axis ℓ_1 are transitive on the lines ≠ ℓ_1 through X; perspectivities with axis ℓ_1 fixing ℓ_2 induce AGL(1,Q) on ℓ_2∖{X}, of order q²(q²−1), in which a subline not through X has stabiliser of order q+1 ⇒ orbit length q²(q−1) = all. The programs do not rely on S3: the orbits are computed (single orbit for q = 3,4,5,7,8,9).

## 5. Exhaustiveness

"No valid q-set" is claimed for a given q iff (i) the unreduced Run A and Run B agree on all N_j, maximal counts and hashes, or (ii) the orbit-reduced runs of both programs agree on all c_j(O) and, where an unreduced run exists, the identity S2 holds; in both cases N_q = 0 resp. c_q(O) = 0 ∀O. Which of (i)/(ii) holds for which q is stated in `RESULTS.md`.
