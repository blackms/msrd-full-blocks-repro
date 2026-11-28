/* bf332.c: see the comment before main */
#include "ff.h"
static int q, m;
static uint8_t *coord;          /* coord[dig*m + i] in 0..q-1 (0 = zero, j+1 = w^(j*theta)) */
static uint8_t fqadd[64][64], fqmul[64][64], fqinv[64], fqneg[64];

static void build_fq(void) {
    q = (int)Fq; m = FM;
    /* F_q elements: index 0 = 0, j+1 = w^(j*THETA) */
    fe el[64]; el[0] = Z0; for (int j = 0; j < q - 1; j++) el[j + 1] = (fe)((int64_t)j * THETA % FQ1);
    for (int a = 0; a < q; a++) for (int b = 0; b < q; b++) {
        fe s = fadd(el[a], el[b]), pr = fmul(el[a], el[b]);
        int si = -1, pi = -1;
        for (int c = 0; c < q; c++) { if (el[c] == s) si = c; if (el[c] == pr) pi = c; }
        if (si < 0 || pi < 0) { fprintf(stderr, "F_q not closed?!\n"); exit(1); }
        fqadd[a][b] = (uint8_t)si; fqmul[a][b] = (uint8_t)pi;
    }
    for (int a = 1; a < q; a++) for (int b = 1; b < q; b++) if (fqmul[a][b] == 1) fqinv[a] = (uint8_t)b;
    for (int a = 0; a < q; a++) for (int b = 0; b < q; b++) if (fqadd[a][b] == 0) fqneg[a] = (uint8_t)b;
    coord = (uint8_t*)malloc((size_t)FQ * m);
    char *seen = (char*)calloc(FQ, 1);
    /* enumerate all c in F_q^m */
    int c[32]; memset(c, 0, sizeof c);
    for (int64_t cnt = 0; cnt < FQ; cnt++) {
        int32_t dig = 0;
        for (int i = 0; i < m; i++) if (c[i]) dig = dadd(dig, dexp[fmul(el[c[i]], (fe)i)]);
        if (seen[dig]) { fprintf(stderr, "basis not independent?!\n"); exit(1); }
        seen[dig] = 1;
        for (int i = 0; i < m; i++) coord[(size_t)dig * m + i] = (uint8_t)c[i];
        for (int i = 0; i < m; i++) { if (++c[i] < q) break; c[i] = 0; }
    }
    free(seen);
}
/* F_q-rank of n elements of F (log form) */
static int fqrank(const fe *v, int n) {
    uint8_t M[40][32];
    for (int j = 0; j < n; j++) memcpy(M[j], coord + (size_t)dexp[v[j]] * m, m);
    int rk = 0;
    for (int col = 0; col < m && rk < n; col++) {
        int piv = -1;
        for (int r = rk; r < n; r++) if (M[r][col]) { piv = r; break; }
        if (piv < 0) continue;
        if (piv != rk) { uint8_t t[32]; memcpy(t, M[rk], m); memcpy(M[rk], M[piv], m); memcpy(M[piv], t, m); }
        uint8_t pinv = fqinv[M[rk][col]];
        for (int r = rk + 1; r < n; r++) if (M[r][col]) {
            uint8_t f = fqneg[fqmul[M[r][col]][pinv]];
            for (int j = col; j < m; j++) M[r][j] = fqadd[M[r][j]][fqmul[f][M[rk][j]]];
        }
        rk++;
    }
    return rk;
}

/* bf332.c -- INDEPENDENT second program for §7.2 (profile (3^{q-1},2), k = 4 over F_{q^3}).
 * Differences from rank2comp.c: weights from the definition (wt_U(lambda) = dim U - rank_{F_q}{lambda.u_j},
 * ranks from explicit F_q-coordinates, also for the block E); the maps f, g are parametrised by their VALUES on the
 * basis 1, w, w^2 (not by coefficients); the lists are built per block and per coordinate with the hyperplanes
 * (1,0,l3,l4) resp. (0,1,l3,l4), and no pencil condition is used: every pair (f,g) from the two lists is swept on
 * all hyperplanes of PG(3,Q).
 * Normal form as in rank2comp.c:  E = <e1,e2>_{F_q};  U_1 = {(x^(q^t), w x^(q^t), x^(q^s1), x)};
 *                                 U_n = {(f(x), g(x), w^nu x^(q^s2), x)}, nu = 1..q-2.
 * usage: bf332 p e skip
 */
typedef struct { fe v[3], gval[3]; int s; } fb;
static fe UE[2][4], U1[3][4];
static int wt4(fe (*U)[4], int n, const fe *lam) {
    fe v[8];
    for (int j = 0; j < n; j++) { fe s = Z0; for (int i = 0; i < 4; i++) s = fadd(s, fmul(lam[i], U[j][i])); v[j] = s; }
    return n - fqrank(v, n);
}
static void mk(fe (*U)[4], const fe *fv, const fe *gv, int nu, int s2) {
    for (int j = 0; j < 3; j++) { U[j][0] = fv[j]; U[j][1] = gv[j]; U[j][2] = fmul((fe)nu, ffrob((fe)j, s2)); U[j][3] = (fe)j; }
}
static int sweep(fe (**blocks)[4], int nb) {            /* all hyperplanes; 1 if all weights <= 3 */
    for (int lead = 0; lead < 4; lead++) {
        long cnt = 1; for (int u = lead + 1; u < 4; u++) cnt *= FQ;
        for (long idx = 0; idx < cnt; idx++) {
            long z = idx; fe lam[4];
            for (int u = 0; u < lead; u++) lam[u] = Z0;
            lam[lead] = 0;
            for (int u = lead + 1; u < 4; u++) { long dd = z % FQ; z /= FQ; lam[u] = dd == 0 ? Z0 : (fe)(dd - 1); }
            int w = wt4(UE, 2, lam);
            for (int b = 0; b < nb && w <= 3; b++) w += wt4(blocks[b], 3, lam);
            if (w > 3) return 0;
        }
    }
    return 1;
}
int main(int argc, char **argv) {
    ff_init(atoi(argv[1]), atoi(argv[2]), 3, atoi(argv[3])); build_fq();
    ff_describe(stdout);
    for (int j = 0; j < 2; j++) for (int i = 0; i < 4; i++) UE[j][i] = (i == j) ? 0 : Z0;
    long total2 = 0, totalfull = 0;
    for (int s1 = 1; s1 <= 2; s1++) {
        int t = 3 - s1;
        for (int j = 0; j < 3; j++) { U1[j][0] = ffrob((fe)j, t); U1[j][1] = fmul(1, ffrob((fe)j, t)); U1[j][2] = ffrob((fe)j, s1); U1[j][3] = (fe)j; }
        typedef struct { fe f[3], g[3]; int nu, s2; } sys_t;
        sys_t *S[64]; long nS[64]; for (int i = 0; i < 64; i++) { S[i] = NULL; nS[i] = 0; }
        for (int s2 = 1; s2 <= 2; s2++) for (int nu = 1; nu < q - 1; nu++) {
            /* lists: coordinate 0 with hyperplanes (1,0,l3,l4); coordinate 1 with (0,1,l3,l4) */
            fe (*lst[2])[3]; long nl[2];
            for (int co = 0; co < 2; co++) {
                lst[co] = malloc(sizeof(fe[3]) * 4096); nl[co] = 0; long cap = 4096;
                for (long idx = 0; idx < FQ * FQ * FQ; idx++) {
                    fe val[3] = { (fe)(idx % FQ), (fe)((idx / FQ) % FQ), (fe)(idx / (FQ * FQ)) };   /* values at 1, w, w^2; Q-1 = zero */
                    fe zero3[3] = { Z0, Z0, Z0 };
                    fe U2[3][4]; mk(U2, co == 0 ? val : zero3, co == 1 ? val : zero3, nu, s2);
                    int bad = 0; fe lam[4];
                    for (fe l3 = 0; l3 <= FQ1 && !bad; l3++) for (fe l4 = 0; l4 <= FQ1; l4++) {
                        lam[0] = co == 0 ? 0 : Z0; lam[1] = co == 1 ? 0 : Z0; lam[2] = l3; lam[3] = l4;
                        if (1 + wt4(U1, 3, lam) + wt4(U2, 3, lam) > 3) { bad = 1; break; }
                    }
                    if (!bad) { if (nl[co] == cap) { cap *= 2; lst[co] = realloc(lst[co], sizeof(fe[3]) * cap); } memcpy(lst[co][nl[co]++], val, sizeof val); }
                }
            }
            long n2 = 0;
            for (long i = 0; i < nl[0]; i++) for (long j = 0; j < nl[1]; j++) {
                fe U2[3][4]; mk(U2, lst[0][i], lst[1][j], nu, s2);
                fe (*bl[2])[4] = { U1, U2 };
                if (sweep(bl, 2)) {
                    n2++;
                    S[nu] = realloc(S[nu], sizeof(sys_t) * (nS[nu] + 1));
                    memcpy(S[nu][nS[nu]].f, lst[0][i], sizeof(fe[3])); memcpy(S[nu][nS[nu]].g, lst[1][j], sizeof(fe[3]));
                    S[nu][nS[nu]].nu = nu; S[nu][nS[nu]].s2 = s2; nS[nu]++;
                }
            }
            printf("# s1=%d s2=%d nu=%d: list sizes %ld x %ld, two-block systems %ld\n", s1, s2, nu, nl[0], nl[1], n2); fflush(stdout);
            total2 += n2; free(lst[0]); free(lst[1]);
        }
        if (q == 4) {
            long comb = 0, full = 0;
            for (long i = 0; i < nS[1]; i++) for (long j = 0; j < nS[2]; j++) {
                fe U2[3][4], U3[3][4]; mk(U2, S[1][i].f, S[1][i].g, 1, S[1][i].s2); mk(U3, S[2][j].f, S[2][j].g, 2, S[2][j].s2);
                fe (*bl[3])[4] = { U1, U2, U3 }; comb++;
                if (sweep(bl, 3)) full++;
            }
            printf("# s1=%d: three full blocks + E: combinations %ld, MSRD %ld\n", s1, comb, full); totalfull += full;
        }
    }
    printf("# total: two full blocks + E: %ld normal forms;  q-1 full blocks + E: %ld\n", total2, q == 3 ? total2 : totalfull);
    return 0;
}
