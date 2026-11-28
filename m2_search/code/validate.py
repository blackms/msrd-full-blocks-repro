"""Step 1: validation of the brute-force checker and of the formulation.

(a) field self-checks;
(b) Theorem 6.18 example, (q,m) = (3,2): must be MSRD for each a with a^4 = -1; weight distribution vs Cor. 4.4;
(c) perturbations of the example: a with a^4 != -1, and all single-entry perturbations of the generator matrix;
    every verdict of the codeword checker is compared with the hyperplane-weight criterion (Thm 2.20, computed
    from the definition wt_U(H) = sum_i dim_{F_q}(U_i ∩ H)) and with the subline criterion (C1),(C2);
(d) random triples of blocks (q = 3) and random block sets (q = 4): three criteria must agree;
(e) Remark 6.19 family (three blocks) for q = 4, 5, 7.
Exit code 0 iff everything agrees and the example passes.
"""
import sys, json, random, itertools
from gf import field_for_q
from checker import code_stats, is_msrd
from geom import Geom

out = {}


def hyperplane_criterion(F, q, blocks):
    """max over hyperplanes H = x^perp of sum_i dim_{F_q}(U_i ∩ H), U_i = F_q-span of the block columns.
    Returns (max weight, all blocks of F_q-rank 2)."""
    Fq = F.subfield(q)
    Q, add, mul = F.Q, F.add, F.mul
    Us, nondeg = [], True
    for (u, v) in blocks:
        U = {tuple(add[mul[l][u[i]]][mul[m][v[i]]] for i in range(3)) for l in Fq for m in Fq}
        nondeg &= len(U) == q * q
        Us.append(U)
    logq = {q ** i: i for i in range(3)}
    best = 0
    for x in itertools.product(range(Q), repeat=3):
        if x == (0, 0, 0):
            continue
        # one representative per hyperplane
        lead = next(c for c in x if c)
        if lead != 1:
            continue
        w = 0
        for U in Us:
            k = sum(1 for u in U if add[add[mul[x[0]][u[0]]][mul[x[1]][u[1]]]][mul[x[2]][u[2]]] == 0)
            w += logq[k]
        best = max(best, w)
    return best, nondeg


def subline_criterion(G, blocks):
    """(C0) every block defines a subline (scattered, rank 2); (C1) l_i ∩ B_j empty; (C2) no line meets 3 blocks."""
    ids = [G.subline_of_block(u, v) for (u, v) in blocks]
    if any(i is None for i in ids):
        return False
    lines = [int(G.sub_line[i]) for i in ids]
    sets = [set(int(x) for x in G.sub_pts[i]) for i in ids]
    for i in range(len(ids)):
        on_line = set(int(x) for x in G.line_pts[lines[i]])
        for j in range(len(ids)):
            if i != j and on_line & sets[j]:
                return False
    for L in range(G.NL):
        on_line = set(int(x) for x in G.line_pts[L])
        if sum(1 for s in sets if on_line & s) >= 3:
            return False
    return True


def three_verdicts(F, q, G, blocks):
    ok_code, k, d, wd = is_msrd(F, q, blocks)
    mw, nondeg = hyperplane_criterion(F, q, blocks)
    ok_hyp = nondeg and mw <= 2
    ok_sub = subline_criterion(G, blocks)
    return ok_code, ok_hyp, ok_sub, d, wd


def family_blocks(F, q, a, betas):
    """U_0 = {(0,y,a y^q)}, U_1 = {(a y^q,0,y)}, U_2 = {(y,a y^q,0)}; columns for y in betas."""
    f = lambda y: F.mul[a][F.pow(y, q)]
    return [tuple((0, y, f(y)) for y in betas), tuple((f(y), 0, y) for y in betas), tuple((y, f(y), 0) for y in betas)]


def main():
    ok_all = True
    random.seed(20261127)
    # (a)
    for q in (3, 4, 5, 7, 8):
        field_for_q(q).selfcheck()
    out["field_selfcheck"] = "ok (q = 3,4,5,7,8)"

    # (b) paper example
    q = 3
    F = field_for_q(q)
    G = Geom(q)
    minus1 = F.neg[1]
    betas = (1, F.prim)
    assert F.prim not in F.subfield(q)
    good_a = [a for a in range(1, F.Q) if F.pow(a, 4) == minus1]
    assert len(good_a) == 4
    ex = []
    for a in good_a:
        blocks = family_blocks(F, q, a, betas)
        c, h, s, d, wd = three_verdicts(F, q, G, blocks)
        ex.append({"a": a, "checker_MSRD": c, "hyperplane": h, "subline": s, "d": d, "weight_distribution": wd})
        ok_all &= c and h and s and d == 4 and wd == {0: 1, 4: 408, 5: 96, 6: 224}
    out["thm_6_18_example_q3"] = ex
    # (c) perturbations
    bad = []
    for a in range(1, F.Q):
        if a in good_a:
            continue
        c, h, s, d, wd = three_verdicts(F, q, G, family_blocks(F, q, a, betas))
        bad.append({"a": a, "a^4": F.pow(a, 4), "checker_MSRD": c, "hyperplane": h, "subline": s, "d": d})
        ok_all &= (c == h == s) and not c
    out["perturb_a_with_a4_ne_minus1"] = bad
    base = family_blocks(F, q, good_a[0], betas)
    npass = nfail = ndis = 0
    for bi in range(3):
        for ci in range(2):
            for co in range(3):
                for delta in range(1, F.Q):
                    blocks = [list(map(list, b)) for b in base]
                    blocks[bi][ci][co] = F.add[blocks[bi][ci][co]][delta]
                    blocks = [tuple(tuple(c) for c in b) for b in blocks]
                    c, h, s, d, wd = three_verdicts(F, q, G, blocks)
                    if not (c == h == s):
                        ndis += 1
                    if c:
                        npass += 1
                    else:
                        nfail += 1
    out["single_entry_perturbations_q3"] = {"total": npass + nfail, "still_MSRD": npass, "fail": nfail,
                                            "criteria_disagreements": ndis}
    ok_all &= ndis == 0 and nfail > 0
    # (d) random block sets: agreement of the three criteria
    for qq, t, ntr in ((3, 3, 1500), (3, 2, 300), (4, 3, 150), (4, 4, 60)):
        Fq_, Gq_ = field_for_q(qq), Geom(qq)
        stats = {"n": 0, "msrd": 0, "disagree": 0}
        rv = lambda: tuple(random.randrange(Fq_.Q) for _ in range(3))
        for _ in range(ntr):
            blocks = [(rv(), rv()) for _ in range(t)]
            c, h, s, d, wd = three_verdicts(Fq_, qq, Gq_, blocks)
            stats["n"] += 1
            stats["msrd"] += int(c)
            stats["disagree"] += int(not (c == h == s))
        out[f"random_q{qq}_t{t}"] = stats
        ok_all &= stats["disagree"] == 0
    # (e) Remark 6.19 family
    rem = {}
    for qq in (4, 5, 7):
        Fq_ = field_for_q(qq)
        sub = Fq_.subfield(qq)
        beta = (1, Fq_.prim)
        seen = {}
        for a in range(1, Fq_.Q):
            nu = Fq_.pow(a, qq + 1)
            nu3 = Fq_.pow(nu, 3)
            if (nu,) in seen:
                continue
            ok_code, k, d, wd = is_msrd(Fq_, qq, family_blocks(Fq_, qq, a, beta))
            seen[(nu,)] = {"a": a, "norm": nu, "norm^3==1": nu3 == 1, "checker_MSRD": ok_code, "d": d}
            ok_all &= ok_code == (nu3 != 1)
        rem[str(qq)] = list(seen.values())
    out["remark_6_19_family"] = rem
    out["ALL_OK"] = bool(ok_all)
    json.dump(out, open(sys.argv[1], "w"), indent=1)
    print(json.dumps(out, indent=1))
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main())
