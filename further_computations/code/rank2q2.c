/* rank2q2.c -- q = 2: one full block and one block E of rank 2 in dimension 4 over F_{2^m}
 * (profile (m,2), k = 4; M = Q + 2 > Q + 1; kappa = 4 iff m >= 6: the case (6,2) over F_64).
 * Normal form (as in rank2comp.c, with a single full block): E = <e_1,e_2>_{F_2};
 *      U = {(f(x), g(x), x^(2^s), x)},  s a unit mod m  (delta = 1 after scaling X_3),
 * f, g q-polynomials modulo <x, x^(2^s)> (translations X_i -> X_i + alpha X_3 + beta X_4): coefficients c_0 = c_s = 0.
 * Conditions (wt_E(lambda) = 2 - rank_{F_2}(lambda_1, lambda_2)):
 *   rank 0: dimker(l3 x^(2^s) + l4 x) <= 1                                   (automatic)
 *   rank 1: (l1,l2) = mu c, c in F_2^2 \ 0:  F_c := c_1 f + c_2 g  lies in
 *           L := { F : dimker(F + l3 x^(2^s) + l4 x) <= 2 for all (l3,l4) in F^2 }   (L is closed under F^*-scaling)
 *   rank 2: dimker(f + l2 g + l3 x^(2^s) + l4 x) <= 3 for all l2 not in F_2, (l3,l4) in F^2.
 * Step 1: L up to scaling: all F with c_0 = c_s = 0 and first non-zero coefficient 1 (Q^(m-2) / (Q-1) classes + scalings).
 * Step 2: (X_1,X_2) -> c(X_1,X_2): f = F_i (representative); g = beta F_j, beta in F^*; test f + g in L (direct test).
 * Step 3: rank-2 hyperplanes.
 * usage: rank2q2 m skip
 */
#include "ff.h"
static int m, sexp;
static int inL(const fe *F) {               /* F: m coefficients */
    fe c[16];
    uint64_t r = 0x9E3779B97F4A7C15ULL;
    /* a few pseudo-random hyperplanes first, then all */
    for (int it = 0; it < 64; it++) {
        r ^= r << 13; r ^= r >> 7; r ^= r << 17;
        fe l3 = (fe)(r % FQ), l4 = (fe)((r >> 24) % FQ);
        for (int i = 0; i < m; i++) c[i] = F[i];
        c[sexp] = fadd(c[sexp], l3); c[0] = fadd(c[0], l4);
        if (qker(c) > 2) return 0;
    }
    for (fe l3 = 0; l3 <= FQ1; l3++) for (fe l4 = 0; l4 <= FQ1; l4++) {
        for (int i = 0; i < m; i++) c[i] = F[i];
        c[sexp] = fadd(c[sexp], l3); c[0] = fadd(c[0], l4);
        if (qker(c) > 2) return 0;
    }
    return 1;
}
int main(int argc, char **argv) {
    m = atoi(argv[1]); ff_init(2, 1, m, argc > 2 ? atoi(argv[2]) : 0);
    ff_describe(stdout);
    long total = 0;
    for (sexp = 1; sexp < m; sexp++) {
        int g = sexp, b = m; while (b) { int t = g % b; g = b; b = t; }
        if (g != 1) continue;
        /* free coefficient positions */
        int pos[16], np = 0; for (int i = 1; i < m; i++) if (i != sexp) pos[np++] = i;
        fe (*L)[16] = NULL; long nL = 0, capL = 0, ncl = 0;
        fe F[16];
        /* representatives: first non-zero free coefficient (in the order of pos) equal to 1 */
        for (int lead = 0; lead < np; lead++) {
            long cnt = 1; for (int i = lead + 1; i < np; i++) cnt *= FQ;
            for (long idx = 0; idx < cnt; idx++) {
                for (int i = 0; i < m; i++) F[i] = Z0;
                F[pos[lead]] = 0; long z = idx;
                for (int i = lead + 1; i < np; i++) { long d = z % FQ; z /= FQ; F[pos[i]] = d == 0 ? Z0 : (fe)(d - 1); }
                ncl++;
                if (inL(F)) { if (nL == capL) { capL = capL ? 2 * capL : 1024; L = realloc(L, sizeof(*L) * capL); } memcpy(L[nL++], F, sizeof F); }
            }
        }
        printf("# s=%d: classes of F tested %ld, classes in L: %ld\n", sexp, ncl, nL); fflush(stdout);
        long npairs = 0, nrank1 = 0, nsys = 0;
        for (long i = 0; i < nL; i++) for (long j = 0; j < nL; j++) for (fe beta = 0; beta < FQ1; beta++) {
            fe f[16], gg[16], h[16];
            for (int u = 0; u < m; u++) { f[u] = L[i][u]; gg[u] = fmul(beta, L[j][u]); h[u] = fadd(f[u], gg[u]); }
            npairs++;
            if (!inL(h)) continue;
            nrank1++;
            int bad = 0; fe c[16];
            for (fe l2 = 1; l2 < FQ1 && !bad; l2++)            /* l2 not in F_2 = {0, 1}: logs 1..Q-2 */
                for (fe l3 = 0; l3 <= FQ1 && !bad; l3++) for (fe l4 = 0; l4 <= FQ1; l4++) {
                    for (int u = 0; u < m; u++) c[u] = fadd(f[u], fmul(l2, gg[u]));
                    c[sexp] = fadd(c[sexp], l3); c[0] = fadd(c[0], l4);
                    if (qker(c) > 3) { bad = 1; break; }
                }
            if (bad) continue;
            nsys++; total++;
            if (nsys <= 5) {
                printf("SYSTEM s=%d f=("); for (int u = 0; u < m; u++) printf("%d%s", (int)f[u], u + 1 < m ? "," : ")");
                printf(" g=("); for (int u = 0; u < m; u++) printf("%d%s", (int)gg[u], u + 1 < m ? "," : ")");
                printf("   [coefficients of x^(2^i) as logs, %d = zero]\n", (int)Z0); fflush(stdout);
            }
            if (total == 1) {
                char fn[256]; snprintf(fn, sizeof fn, "../out/sys_rank2q2_m%d.txt", m);
                FILE *o = fopen(fn, "w");
                if (o) {
                    fprintf(o, "2 1 %d %d 4 2\n2\n0 -1 -1 -1\n-1 0 -1 -1\n%d\n", m, argc > 2 ? atoi(argv[2]) : 0, m);
                    for (int x = 0; x < m; x++) {
                        fe v[4] = { Z0, Z0, ffrob((fe)x, sexp), (fe)x };
                        for (int u = 0; u < m; u++) { v[0] = fadd(v[0], fmul(f[u], ffrob((fe)x, u))); v[1] = fadd(v[1], fmul(gg[u], ffrob((fe)x, u))); }
                        for (int u = 0; u < 4; u++) fprintf(o, "%d ", v[u] == Z0 ? -1 : (int)v[u]);
                        fprintf(o, "\n");
                    }
                    fclose(o);
                }
            }
        }
        printf("# s=%d: pairs (F_i, beta F_j) %ld, with f+g in L %ld, systems (f,g) %ld\n", sexp, npairs, nrank1, nsys); fflush(stdout);
        free(L);
    }
    printf("# profile (%d,2), k = 4 over F_%lld (q = 2): %ld normal forms (f,g)\n", m, (long long)FQ, total);
    return 0;
}
