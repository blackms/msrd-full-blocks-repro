/* mono5.c (primitives shared with pairs3.c; see the comment before main)
 * pairs3.c -- exhaustive classification of TWO-block monomial systems in dimension 3
 *   U  = {(x^(q^s1), x^(q^t1), x)},  U' = {(a x^(q^s2), b x^(q^t2), x)},  points <e_1>, <e_2>
 * (ghost coordinate 3 carries no point), over F_{q^m}.
 * Search space: s1 != t1, s2 != t2 units mod m; a = w^nu, nu = 1..q-2 (fixed representative of each
 * norm class != 1; legitimate because U' -> c U' moves a inside its norm class and fixes U, the points
 * and the monomial shape); b in F^* with N(b) != 1.
 * MSRD (weights of all hyperplanes <= 2)  <=>
 *   (A) S={i,3}: N(a) != 1, N(b) != 1                         [imposed by the enumeration]
 *   (B) S={1,2}: dimker(l1 x^S1 + l2 x^T1) + dimker(l1 a x^S2 + l2 b x^T2) <= 2 for all l
 *   (C) S={1,2,3}: dimker(L_lambda) + dimker(L'_lambda) <= 2 for all lambda in (F^*)^2
 * Rejection of a candidate is always by an explicit violating hyperplane (exact).
 * Survivors of the sample test get a complete test:
 *   'sub' : all 2-dim F_q-subspaces V of F for each block -> unique lambda(V) (needs s-t unit),
 *           then own kernel == 2 and other kernel == 0;  plus all binomials for (B)
 *   'sweep': all lambda in F^2 (used when some exponent difference is not a unit, or with -sweep)
 * Option -three: additionally require the third point <e_3>  (weights with all three points:
 *   S={1,2}: sum <= 1,  S={i,3}: sum <= 1, S full: sum <= 2), i.e. profile (m,m,1,1,1) in dimension 3.
 * usage: pairs3 p e m skip [-three] [-sweep] [-samples K] [-part i n]
 */
#include "ff.h"
static int m, q;
static int units[64], nun;
static int64_t theta;
static int three = 0, force_sweep = 0, K = 96;

typedef struct { int s, t; fe a, b; } blk;

static inline int ker3(const blk *B, fe l1, fe l2) {     /* dim ker(l1 a x^S + l2 b x^T + x) */
    fe c[16]; for (int i = 0; i < m; i++) c[i] = Z0;
    c[0] = 0; c[B->s] = fadd(c[B->s], fmul(l1, B->a)); c[B->t] = fadd(c[B->t], fmul(l2, B->b));
    return qker(c);
}
static inline int ker2(const blk *B, fe l1, fe l2) {     /* dim ker(l1 a x^S + l2 b x^T) */
    fe c[16]; for (int i = 0; i < m; i++) c[i] = Z0;
    c[B->s] = fadd(c[B->s], fmul(l1, B->a)); c[B->t] = fadd(c[B->t], fmul(l2, B->b));
    return qker(c);
}
/* lambda(V) for V = <x,y>: returns 0 if the 2x2 system is singular */
static inline int lam(const blk *B, fe x, fe y, fe *l1, fe *l2) {
    fe xs = ffrob(x, B->s), ys = ffrob(y, B->s), xt = ffrob(x, B->t), yt = ffrob(y, B->t);
    fe det = fsub(fmul(xs, yt), fmul(ys, xt));
    if (det == Z0) return 0;
    fe n1 = fsub(fmul(y, xt), fmul(x, yt));              /* l1 * a * det */
    fe n2 = fsub(fmul(ys, x), fmul(xs, y));              /* l2 * b * det */
    *l1 = fdiv(n1, fmul(det, B->a)); *l2 = fdiv(n2, fmul(det, B->b));
    return 1;
}
static int gcd(int a, int b) { while (b) { int t = a % b; a = b; b = t; } return a < 0 ? -a : a; }

/* complete test of the pair (A,B).  returns 1 if MSRD. */
static int full_sub(const blk *A, const blk *B) {
    const blk *P[2] = { A, B };
    for (int side = 0; side < 2; side++) {
        const blk *X = P[side], *Y = P[1 - side];
        /* equal exponents in both blocks: L_lambda(mu x) = mu L_lambda'(x), lambda' = (l1 mu^(S-1), l2 mu^(T-1)),
           for BOTH blocks, so the set of violating lambda is invariant and it suffices to take V containing 1 */
        int same = (A->s == B->s && A->t == B->t);
        for (int64_t i = 0; i < (same ? 1 : theta); i++) for (int64_t j = i + 1; j < theta; j++) {
            /* canonical: i and j are the two smallest projective indices of V = <w^i, w^j> */
            fe x = (fe)i, y = (fe)j; int ok = 1;
            for (int c = 0; c < q - 1 && ok && !same; c++) {      /* points x + f y, f in F_q^* */
                fe z = fadd(x, fmul((fe)((int64_t)c * theta % FQ1), y));
                if ((int64_t)(z % theta) < j) ok = 0;
            }
            if (!ok) continue;
            fe l1, l2;
            if (!lam(X, x, y, &l1, &l2)) continue;       /* singular 2x2 system: y/x lies in the fixed field of q^(s-t);
                                                             then y = c x with c^(q^s) = c^(q^t) =: c', and the two equations give c' = c,
                                                             i.e. c in F_q (s is a unit): impossible, so no lambda has V in its kernel */
            if (l1 == Z0 || l2 == Z0) return 0;          /* 2-dim kernel of a binomial through the ghost */
            if (ker3(X, l1, l2) != 2) return 0;
            if (ker3(Y, l1, l2) != 0) return 0;
        }
    }
    /* (B): binomials, l1 = 1, l2 in F^* (done last: it never rejects quickly) */
    for (fe l2 = 0; l2 < FQ1; l2++) {
        int s = ker2(A, 0, l2) + ker2(B, 0, l2);
        if (s > (three ? 1 : 2)) return 0;
    }
    return 1;
}
static int full_sweep(const blk *A, const blk *B) {
    for (fe l2 = 0; l2 < FQ1; l2++) {
        int s = ker2(A, 0, l2) + ker2(B, 0, l2);
        if (s > (three ? 1 : 2)) return 0;
    }
    for (fe l1 = 0; l1 < FQ1; l1++) for (fe l2 = 0; l2 < FQ1; l2++)
        if (ker3(A, l1, l2) + ker3(B, l1, l2) > 2) return 0;
    return 1;
}

/* ---------------------------------------------------------------------------------------------
 * mono5: TWO monomial blocks in dimension 5 over F_{q^5} with THREE points (two ghost coordinates).
 *   coordinates: 0 = ghost g2, 1 = ghost g1, 2,3,4 = points.
 *   U  = {(x, x^(q^h1), x^(q^h2), x^(q^h3), x^(q^h4))},   U' = {(x, a1 x^(q^g1), ..., a4 x^(q^g4))}
 * Normalisations (within the monomial family; see results.md): Frobenius twist + substitution make the
 * coordinate-0 entry x in both blocks; coordinate scalings make all coefficients of U equal 1; U' -> cU' puts
 * a1 = w^nu (nu = norm class).  Exponents: in dimension 5 = m every block spans F^5, so (h_i), (g_i) are
 * permutations of {1,2,3,4}; permuting the three points: h2 < h3 < h4.
 * Conditions: for every support S: sum of the two kernel dimensions <= |S cap P| + 1.
 *   step 1: S = {0,1,p}: sum <= 2 -> candidate lists for a_p (complete two-block test, as in pairs3)
 *   step 2: join the three lists; S = {0,1,p,p'} : sum <= 3 (sweep over (F^*)^3, early exit)
 *   step 3: everything (all 5-tuples lambda up to scalars) by a definition-free sweep -- only if needed.
 * usage: mono5 p e skip
 * --------------------------------------------------------------------------------------------- */
static int kerS(const int *ex, const fe *co, const fe *lam, int k) {
    fe c[16]; for (int i = 0; i < m; i++) c[i] = Z0;
    for (int i = 0; i < k; i++) if (lam[i] != Z0) c[ex[i] % m] = fadd(c[ex[i] % m], fmul(lam[i], co[i]));
    return qker(c);
}
int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: mono5 p e skip\n"); return 1; }
    int p = atoi(argv[1]), e = atoi(argv[2]); m = 5; int skip = atoi(argv[3]);
    ff_init(p, e, m, skip); q = (int)Fq; theta = THETA;
    ff_describe(stdout);
    printf("# mono5: two monomial blocks, dimension 5, points on coordinates 2,3,4; ghosts 0,1\n");
    long long nlist = 0, njoin = 0, nquad = 0, nsurv_sample = 0; int nofull = argc > 4;
    int perm[24][4], np = 0;
    for (int a = 1; a < 5; a++) for (int b = 1; b < 5; b++) for (int c = 1; c < 5; c++) for (int d = 1; d < 5; d++)
        if (a != b && a != c && a != d && b != c && b != d && c != d) { perm[np][0] = a; perm[np][1] = b; perm[np][2] = c; perm[np][3] = d; np++; }
    for (int ih = 0; ih < np; ih++) {
        int *h = perm[ih];
        if (!(h[1] < h[2] && h[2] < h[3])) continue;
        for (int ig = 0; ig < np; ig++) for (int nu = 1; nu < q - 1; nu++) {
            int *g = perm[ig];
            fe *lst[3]; int ln[3];
            for (int pi = 0; pi < 3; pi++) {
                /* dimension-3 system on coordinates (p, g1, g2): blocks (x^h_p, x^h_1, x), (a_p x^g_p, w^nu x^g_1, x) */
                blk A = { h[pi + 1], h[0], 0, 0 }, B = { g[pi + 1], g[0], 0, (fe)nu };
                lst[pi] = (fe*)malloc(sizeof(fe) * FQ1); ln[pi] = 0;
                fe L1[64], L2[64]; int ns = 0; uint64_t rng = 0x243F6A8885A308D3ULL;
                while (ns < 64) {
                    rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17;
                    fe x = (fe)(rng % FQ1), y = (fe)((rng >> 24) % FQ1);
                    if (x % theta == y % theta) continue;
                    fe l1, l2; if (!lam(&A, x, y, &l1, &l2)) continue;
                    if (l1 == Z0 || l2 == Z0) continue;
                    L1[ns] = l1; L2[ns] = l2; ns++;
                }
                for (fe a = 0; a < FQ1; a++) {
                    B.a = a; int rej = 0;
                    for (int u = 0; u < 64; u++) if (ker3(&B, L1[u], L2[u]) != 0) { rej = 1; break; }
                    if (rej) continue;
                    if (full_sub(&A, &B) == 1) lst[pi][ln[pi]++] = a;
                }
                nlist += ln[pi];
            }
            int ex1[5] = { 0, h[0], h[1], h[2], h[3] }, ex2[5] = { 0, g[0], g[1], g[2], g[3] };
            fe co1[5] = { 0, 0, 0, 0, 0 };
            for (int u = 0; u < ln[0]; u++) for (int v = 0; v < ln[1]; v++) for (int z = 0; z < ln[2]; z++) {
                fe co2[5] = { 0, (fe)nu, lst[0][u], lst[1][v], lst[2][z] };
                njoin++;
                /* supports {0,1,p,p'}: sum <= 3 */
                int bad = 0; static const int pp[3][2] = { {2, 3}, {2, 4}, {3, 4} };
                for (int s = 0; s < 3 && !bad; s++) {
                    fe lamv[5];
                    uint64_t r2 = 0x13198A2E03707344ULL;          /* certified quick rejection: random lambda first */
                    for (long it = 0; it < 4000000 && !bad; it++) {
                        r2 ^= r2 << 13; r2 ^= r2 >> 7; r2 ^= r2 << 17;
                        for (int i = 0; i < 5; i++) lamv[i] = Z0;
                        lamv[0] = 0; lamv[1] = (fe)(r2 % FQ1); lamv[pp[s][0]] = (fe)((r2 >> 20) % FQ1); lamv[pp[s][1]] = (fe)((r2 >> 40) % FQ1);
                        if (kerS(ex1, co1, lamv, 5) + kerS(ex2, co2, lamv, 5) > 3) bad = 1;
                    }
                    if (bad) break;
                    nsurv_sample++;
                    if (nofull) continue;
                    for (fe l1 = 0; l1 < FQ1 && !bad; l1++) for (fe l2 = 0; l2 < FQ1 && !bad; l2++) for (fe l3 = 0; l3 < FQ1; l3++) {
                        for (int i = 0; i < 5; i++) lamv[i] = Z0;
                        lamv[0] = 0; lamv[1] = l1; lamv[pp[s][0]] = l2; lamv[pp[s][1]] = l3;
                        if (kerS(ex1, co1, lamv, 5) + kerS(ex2, co2, lamv, 5) > 3) { bad = 1; break; }
                    }
                }
                if (bad) continue;
                nquad++;
                printf("QUAD-OK h=(%d,%d,%d,%d) g=(%d,%d,%d,%d) nu=%d loga=(%d,%d,%d)\n", h[0], h[1], h[2], h[3], g[0], g[1], g[2], g[3], nu, (int)co2[2], (int)co2[3], (int)co2[4]);
                fflush(stdout);
            }
            for (int pi = 0; pi < 3; pi++) free(lst[pi]);
        }
    }
    printf("# list entries %lld, joined %lld, (candidate,support) pairs surviving 4e6 random hyperplanes: %lld, passing all supports {0,1,p,p'}%s: %lld\n", nlist, njoin, nsurv_sample, nofull ? " (sampling only!)" : "", nquad);
    return 0;
}
