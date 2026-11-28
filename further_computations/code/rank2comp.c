/* rank2comp.c -- Q4: two full blocks of rank 3 and one block E of rank 2 in dimension 4 over F_{q^3}
 * (for q = 3 this is the whole profile (3,3,2), M = Q + q > Q + 1, kappa = 4; for q >= 4 it is a
 * necessary sub-configuration of (3^{q-1},2)).
 * Normal form (results.md, Q4): E = <e_1,e_2>_{F_q}; in V/<E>_F the q-1 full blocks leave exactly two
 * uncovered points, taken as X_3 = 0 and X_4 = 0, and by the partition lemma
 *      U_n = {(f_n(x), g_n(x), delta_n x^(q^{s_n}), x)},  s_n in {1,2},  N(delta_n) pairwise distinct.
 * Translations X_i -> X_i + alpha X_3 + beta X_4 (i = 1,2) make f_1, g_1 multiples of x^(q^t), t = 3 - s_1;
 * F^*GL(2,q) on (X_1,X_2) (regular on PG(1,q^3) minus PG(1,q)) and a scaling of X_3 give
 *      U_1 = {(x^(q^t), w x^(q^t), x^(q^{s_1}), x)}
 * (the class of (1,0) is impossible: the hyperplane (0,1,0,0) would have weight 3 + 1); U_2 -> cU_2 puts
 * delta_2 = w^nu.  Unknown: f_2, g_2 (all q-polynomials, Q^3 each).
 * Hyperplanes lambda with rank_{F_q}(lambda_1,lambda_2) = 1, lambda_(1,2) = mu (c_1,c_2), c in F_q^2:
 *      weight = 1 + sum_n dimker(mu (c_1 f_n + c_2 g_n) + lambda_3 delta_n x^(s_n) + lambda_4 x) <= 3,
 * i.e. F_c := (c_1 f_2 + c_2 g_2)/(c_1 + c_2 w) lies in
 *      L := { F : sum_n dimker <= 2 for the blocks (x^(q^t), x^(q^{s_1}), x), (F(x), w^nu x^(q^{s_2}), x), all lambda with lambda_1 = 1 }.
 * Step 1: L by brute force (all Q^3 polynomials F, all Q^2 hyperplanes, early exit).
 * Step 2: all (f_2, g_2) in L x wL with every F_c in L.
 * Step 3: survivors: all hyperplanes of PG(3,Q) (weights via Dickson kernels + E-weight); systems are printed
 *         in the format of validate.c for a definition-level check.
 * usage: rank2comp p e skip
 */
#include "ff.h"
static int q;
static inline int kerpoly(fe c0, fe c1, fe c2) { fe c[3] = { c0, c1, c2 }; return qker(c); }
typedef struct { fe c[3]; } poly;
typedef struct { int s; fe delta; poly f, g; } fblock;
static fblock *SOLS[3][64]; static long NS[3][64];
/* complete check of E + the given full blocks: all hyperplanes of PG(3,Q) */
static int fullcheck(const fblock *B, int nb, fe *viol) {
    for (int lead = 0; lead < 4; lead++) {
        long cnt = 1; for (int u = lead + 1; u < 4; u++) cnt *= FQ;
        for (long idx = 0; idx < cnt; idx++) {
            long z = idx; fe lam[4];
            for (int u = 0; u < lead; u++) lam[u] = Z0;
            lam[lead] = 0;
            for (int u = lead + 1; u < 4; u++) { long dd = z % FQ; z /= FQ; lam[u] = dd == 0 ? Z0 : (fe)(dd - 1); }
            int w;
            if (lam[0] == Z0 && lam[1] == Z0) w = 2;
            else if (lam[0] == Z0 || lam[1] == Z0) w = 1;
            else w = (fdiv(lam[0], lam[1]) % THETA == 0) ? 1 : 0;
            for (int b = 0; b < nb && w <= 3; b++) {
                fe d[3];
                for (int u = 0; u < 3; u++) d[u] = fadd(fmul(lam[0], B[b].f.c[u]), fmul(lam[1], B[b].g.c[u]));
                d[0] = fadd(d[0], lam[3]); d[B[b].s] = fadd(d[B[b].s], fmul(lam[2], B[b].delta));
                w += qker(d);
            }
            if (w > 3) { if (viol) memcpy(viol, lam, sizeof lam); return 0; }
        }
    }
    return 1;
}

static inline long pidx(const poly *P) { return ((long)P->c[0] * (FQ) + P->c[1]) * FQ + P->c[2]; }   /* Z0 = Q-1 fits base Q */
int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: rank2comp p e skip\n"); return 1; }
    ff_init(atoi(argv[1]), atoi(argv[2]), 3, atoi(argv[3])); q = (int)Fq;
    ff_describe(stdout);
    long total_sys = 0;
    char *inL = (char*)malloc((size_t)FQ * FQ * FQ);
    poly *L = (poly*)malloc(sizeof(poly) * (size_t)FQ * FQ * FQ);
    for (int s1 = 1; s1 <= 2; s1++) for (int s2 = 1; s2 <= 2; s2++) for (int nu = 1; nu < q - 1; nu++) {
        int t = 3 - s1; long nL = 0;
        memset(inL, 0, (size_t)FQ * FQ * FQ);
        /* step 1 */
        for (long idx = 0; idx < FQ * FQ * FQ; idx++) {
            poly F; F.c[0] = (fe)(idx / (FQ * FQ)); F.c[1] = (fe)((idx / FQ) % FQ); F.c[2] = (fe)(idx % FQ);   /* value Q-1 = Z0 */
            int bad = 0;
            for (fe l3 = 0; l3 <= FQ1 && !bad; l3++) for (fe l4 = 0; l4 <= FQ1; l4++) {       /* Z0 = FQ1 included */
                /* block 1: x^(q^t) + l3 x^(q^s1) + l4 x */
                fe c[3] = { l4, Z0, Z0 }; c[t] = 0; c[s1] = l3;
                int k1 = qker(c);
                fe d[3] = { fadd(F.c[0], l4), F.c[1], F.c[2] };
                d[s2] = fadd(d[s2], fmul(l3, (fe)nu));
                int k2 = qker(d);
                if (k1 + k2 > 2) { bad = 1; break; }
            }
            if (!bad) { inL[idx] = 1; L[nL++] = F; }
            if (!bad && getenv("PRINT_L")) printf("L s1=%d s2=%d nu=%d F=(%d,%d,%d) nonzero_coeffs=%d\n", s1, s2, nu, (int)F.c[0], (int)F.c[1], (int)F.c[2], (F.c[0] != Z0) + (F.c[1] != Z0) + (F.c[2] != Z0));
        }
        /* step 2 */
        long npairs = 0, nsurv = 0;
        fe fq_el[64]; for (int j = 0; j < q - 1; j++) fq_el[j] = (fe)((int64_t)j * THETA % FQ1);
        for (long i = 0; i < nL; i++) for (long j = 0; j < nL; j++) {
            poly f = L[i], g; for (int u = 0; u < 3; u++) g.c[u] = fmul(L[j].c[u], 1);     /* g = w * G */
            int ok = 1;
            for (int cj = 0; cj < q - 1 && ok; cj++) {
                fe c2 = fq_el[cj], kap = fadd(0, fmul(c2, 1));                            /* 1 + c2 w */
                poly Fc; for (int u = 0; u < 3; u++) Fc.c[u] = fdiv(fadd(f.c[u], fmul(c2, g.c[u])), kap);
                if (!inL[pidx(&Fc)]) ok = 0;
            }
            npairs++;
            if (!ok) continue;
            nsurv++;
            /* step 3: all hyperplanes */
            int bad = 0;
            for (int lead = 0; lead < 4 && !bad; lead++) {
                long cnt = 1; for (int u = lead + 1; u < 4; u++) cnt *= FQ;
                for (long idx = 0; idx < cnt; idx++) {
                    long z = idx; fe lam[4];
                    for (int u = 0; u < lead; u++) lam[u] = Z0;
                    lam[lead] = 0;
                    for (int u = lead + 1; u < 4; u++) { long dd = z % FQ; z /= FQ; lam[u] = dd == 0 ? Z0 : (fe)(dd - 1); }
                    int wE;
                    if (lam[0] == Z0 && lam[1] == Z0) wE = 2;
                    else if (lam[0] == Z0 || lam[1] == Z0) wE = 1;
                    else wE = (fdiv(lam[0], lam[1]) % THETA == 0) ? 1 : 0;
                    fe c[3] = { lam[3], Z0, Z0 };
                    c[t] = fadd(c[t], fadd(lam[0], fmul(lam[1], 1))); c[s1] = fadd(c[s1], lam[2]);
                    int k1 = qker(c);
                    fe d[3];
                    for (int u = 0; u < 3; u++) d[u] = fadd(fmul(lam[0], f.c[u]), fmul(lam[1], g.c[u]));
                    d[0] = fadd(d[0], lam[3]); d[s2] = fadd(d[s2], fmul(lam[2], (fe)nu));
                    int k2 = qker(d);
                    if (wE + k1 + k2 > 3) { bad = 1; break; }
                }
            }
            if (bad) continue;
            total_sys++;
            if (total_sys == 1) {                       /* dump the first two-block system for validate.c */
                char fn[256]; snprintf(fn, sizeof fn, "../out/sys_rank2comp_q%d.txt", q);
                FILE *o = fopen(fn, "w");
                if (o) {
                    fprintf(o, "%d %d 3 %d 4 3\n2\n0 -1 -1 -1\n-1 0 -1 -1\n", FP, FE_, atoi(argv[3]));
                    for (int b = 0; b < 2; b++) {
                        fprintf(o, "3\n");
                        for (int i = 0; i < 3; i++) {
                            fe x = (fe)i, v[4];
                            if (b == 0) { v[0] = ffrob(x, t); v[1] = fmul(1, ffrob(x, t)); v[2] = ffrob(x, s1); v[3] = x; }
                            else {
                                v[0] = Z0; v[1] = Z0;
                                for (int u = 0; u < 3; u++) { v[0] = fadd(v[0], fmul(f.c[u], ffrob(x, u))); v[1] = fadd(v[1], fmul(g.c[u], ffrob(x, u))); }
                                v[2] = fmul((fe)nu, ffrob(x, s2)); v[3] = x;
                            }
                            for (int u = 0; u < 4; u++) fprintf(o, "%d ", v[u] == Z0 ? -1 : (int)v[u]);
                            fprintf(o, "\n");
                        }
                    }
                    fclose(o);
                }
            }
            { long *n_ = &NS[s1][nu]; SOLS[s1][nu] = (fblock*)realloc(SOLS[s1][nu], sizeof(fblock) * (*n_ + 1));
              fblock nb_ = { s2, (fe)nu, f, g }; SOLS[s1][nu][(*n_)++] = nb_; }
            printf("SYSTEM s1=%d s2=%d nu=%d f2=(%d,%d,%d) g2=(%d,%d,%d)  [coefficients of x, x^q, x^(q^2) as logs, %d = zero]\n", s1, s2, nu,
                   (int)f.c[0], (int)f.c[1], (int)f.c[2], (int)g.c[0], (int)g.c[1], (int)g.c[2], (int)Z0);
            fflush(stdout);
        }
        printf("# s1=%d s2=%d nu=%d: |L| = %ld, pairs tested %ld, pairs with all F_c in L: %ld\n", s1, s2, nu, nL, npairs, nsurv);
        fflush(stdout);
    }
    printf("# two full blocks + rank-2 block in dimension 4 over F_%lld: %ld systems in normal form\n", (long long)FQ, total_sys);
    /* step 4 (v2): q-1 full blocks: one block from each list nu = 1..q-2 (same s1).
       First all pairs (X from list a, Y from list b) are tested together with U_1 and E (complete check of the
       three-block system); then cliques; then the complete check of the whole system. */
    if (q >= 4 && q <= 7) {
        long ncomb = 0, nfull = 0, npairs = 0, npairs_ok = 0;
        int nlists = q - 2;
        for (int s1 = 1; s1 <= 2; s1++) {
            int t = 3 - s1;
            fblock B[8]; B[0].s = s1; B[0].delta = 0;
            for (int u = 0; u < 3; u++) { B[0].f.c[u] = Z0; B[0].g.c[u] = Z0; }
            B[0].f.c[t] = 0; B[0].g.c[t] = 1;
            int okl = 1; for (int j = 1; j <= nlists; j++) if (NS[s1][j] == 0) okl = 0;
            if (!okl) continue;
            char *comp[8][8];
            for (int a_ = 1; a_ <= nlists; a_++) for (int b_ = a_ + 1; b_ <= nlists; b_++) {
                comp[a_][b_] = (char*)calloc((size_t)NS[s1][a_] * NS[s1][b_], 1);
                for (long i = 0; i < NS[s1][a_]; i++) for (long j = 0; j < NS[s1][b_]; j++) {
                    B[1] = SOLS[s1][a_][i]; B[2] = SOLS[s1][b_][j]; npairs++;
                    if (fullcheck(B, 3, NULL)) { comp[a_][b_][i * NS[s1][b_] + j] = 1; npairs_ok++; }
                }
            }
            long idx[8] = {0}; int depth = 1;                   /* DFS over lists 1..nlists */
            idx[1] = -1;
            while (depth >= 1) {
                idx[depth]++;
                if (idx[depth] >= NS[s1][depth]) { depth--; continue; }
                int ok = 1;
                for (int a_ = 1; a_ < depth && ok; a_++) if (!comp[a_][depth][idx[a_] * NS[s1][depth] + idx[depth]]) ok = 0;
                if (!ok) continue;
                if (depth < nlists) { depth++; idx[depth] = -1; continue; }
                for (int j = 1; j <= nlists; j++) B[j] = SOLS[s1][j][idx[j]];
                ncomb++;
                if (fullcheck(B, nlists + 1, NULL)) {
                    nfull++;
                    printf("FULLSYSTEM s1=%d:", s1);
                    for (int j = 1; j <= nlists; j++) printf("  [nu=%d s=%d f=(%d,%d,%d) g=(%d,%d,%d)]", j, B[j].s, (int)B[j].f.c[0], (int)B[j].f.c[1], (int)B[j].f.c[2], (int)B[j].g.c[0], (int)B[j].g.c[1], (int)B[j].g.c[2]);
                    printf("\n"); fflush(stdout);
                }
            }
        }
        printf("# q-1 = %d full blocks + rank-2 block (profile (3^%d,2), k = 4, M = Q + q = %lld > Q + 1): pairs of further blocks tested %ld, compatible %ld, pairwise compatible (q-2)-tuples %ld, MSRD systems: %ld\n", q - 1, q - 1, (long long)(FQ + Fq), npairs, npairs_ok, ncomb, nfull);
    }
    return 0;
}
