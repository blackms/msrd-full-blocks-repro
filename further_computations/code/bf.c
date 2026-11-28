/* bf.c: see the comment before main */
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

/* bf.c -- INDEPENDENT brute force over the monomial normal form (second run; no Dickson matrices,
 * no subspace/lambda(V) trick, no sampling, different normalisation and loop order than pairs3/quad4).
 * Weights from the definition: wt_U(lambda) = m - rank_{F_q}{ lambda . u_j : j = 0..m-1 }, u_j the block
 * vector at x = w^j, rank from explicit F_q-coordinates.
 * mode 3: two blocks in dimension 3, points e1,e2 (ghost e3):
 *    U = {(x^S1, x^T1, x)}, U' = {(a x^S2, b x^T2, x)};  here b = w^nu is the fixed representative and
 *    a runs over F^* (the opposite normalisation to pairs3); every hyperplane is swept, early exit.
 * mode 4: two blocks in dimension 4, points e1,e2,e3 (ghost e4):
 *    U = {(x^H1,x^H2,x^H3,x)}, U' = {(a1 x^G1, a2 x^G2, a3 x^G3, x)}; a3 = w^nu fixed representative,
 *    a1, a2 run over F^* with N != 1; hyperplanes swept support by support, early exit at weight >= 4.
 * usage: bf 3|4 p e m skip
 */
static int k;
static inline int wt(const fe *U, const fe *lam) {          /* U: m vectors of k entries */
    fe v[40];
    for (int j = 0; j < m; j++) {
        fe s = Z0;
        for (int i = 0; i < k; i++) s = fadd(s, fmul(lam[i], U[j * k + i]));
        v[j] = s;
    }
    return m - fqrank(v, m);
}
static void mkblock(fe *U, const fe *a, const int *h) {
    for (int j = 0; j < m; j++) for (int i = 0; i < k; i++) U[j * k + i] = fmul(a[i], ffrob((fe)j, h[i]));
}
static int gcd_(int a, int b) { while (b) { int t = a % b; a = b; b = t; } return a < 0 ? -a : a; }
int main(int argc, char **argv) {
    if (argc < 6) { fprintf(stderr, "usage: bf 3|4 p e m skip\n"); return 1; }
    int mode = atoi(argv[1]); int allowrep = argc > 6;   /* 7th argument: allow repeated exponents (mode 4) */
    ff_init(atoi(argv[2]), atoi(argv[3]), atoi(argv[4]), atoi(argv[5])); build_fq();
    ff_describe(stdout);
    int units[64], nun = 0;
    for (int h = 1; h < m; h++) if (gcd_(h, m) == 1) units[nun++] = h;
    long long ncand = 0, nsol = 0;
    fe U1[40 * 4], U2[40 * 4];
    if (mode == 3) {
        k = 3;
        printf("# bf mode 3: b = w^nu fixed, a over F^*, all hyperplanes, definition-level weights\n");
        for (int nu = 1; nu < q - 1; nu++)
        #pragma omp parallel for schedule(dynamic,8) reduction(+:ncand,nsol) private(U1,U2)
        for (fe a = 0; a < FQ1; a++) {
            if (fnormclass(a) == 0) continue;
            for (int i1 = 0; i1 < nun; i1++) for (int j1 = 0; j1 < nun; j1++) { if (i1 == j1) continue;
            for (int i2 = 0; i2 < nun; i2++) for (int j2 = 0; j2 < nun; j2++) { if (i2 == j2) continue;
                int h1[3] = { units[i1], units[j1], 0 }, h2[3] = { units[i2], units[j2], 0 };
                fe c1[3] = { 0, 0, 0 }, c2[3] = { a, (fe)nu, 0 };
                mkblock(U1, c1, h1); mkblock(U2, c2, h2); ncand++;
                int bad = 0; fe lam[3];
                /* lambda = (l1, l2, 1), l1,l2 in F (0 allowed: supports {1,3},{2,3},{3}); points contribute [l1=0]+[l2=0] */
                for (int64_t t1 = 0; t1 <= FQ1 && !bad; t1++) for (int64_t t2 = 0; t2 <= FQ1; t2++) {
                    lam[0] = (fe)((t1 * 7 + 3) % (FQ1 + 1)); lam[1] = (fe)((t2 * 5 + 1) % (FQ1 + 1)); lam[2] = 0;   /* Z0 = FQ1 is zero */
                    int w = wt(U1, lam) + wt(U2, lam) + (lam[0] == Z0) + (lam[1] == Z0);
                    if (w > 2) { bad = 1; break; }
                }
                /* lambda = (1, l2, 0) and (0,1,0) */
                for (int64_t t2 = 0; t2 <= FQ1 && !bad; t2++) {
                    lam[0] = 0; lam[1] = (fe)t2; lam[2] = Z0;
                    int w = wt(U1, lam) + wt(U2, lam) + (lam[1] == Z0);
                    if (w > 2) bad = 1;
                }
                if (!bad) { lam[0] = Z0; lam[1] = 0; lam[2] = Z0; if (wt(U1, lam) + wt(U2, lam) + 1 > 2) bad = 1; }
                if (!bad) { nsol++;
                    #pragma omp critical
                    printf("BFSOL s1=%d t1=%d s2=%d t2=%d loga=%d nu_b=%d\n", h1[0], h1[1], h2[0], h2[1], (int)a, nu); fflush(stdout); }
            } }
        }
    } else {
        k = 4;
        printf("# bf mode 4: a3 = w^nu fixed, a1,a2 over F^*, definition-level weights, supports {1,2,4},{1,3,4},{2,3,4},{1,2,3},{1,2,3,4}, then the rest\n");
        long long pass3 = 0;
        #pragma omp parallel for schedule(dynamic,1) reduction(+:ncand,nsol,pass3) private(U1,U2)
        for (fe a1 = 0; a1 < FQ1; a1++) {
            if (fnormclass(a1) == 0) continue;
            for (int nu = 1; nu < q - 1; nu++)
            for (fe a2 = 0; a2 < FQ1; a2++) {
                if (fnormclass(a2) == 0) continue;
                for (int i1 = 0; i1 < nun; i1++) for (int i2 = 0; i2 < nun; i2++) for (int i3 = 0; i3 < nun; i3++) {
                    if (!allowrep && (i1 == i2 || i1 == i3 || i2 == i3)) continue;
                    for (int g1 = 0; g1 < nun; g1++) for (int g2 = 0; g2 < nun; g2++) for (int g3 = 0; g3 < nun; g3++) {
                        if (!allowrep && (g1 == g2 || g1 == g3 || g2 == g3)) continue;
                        int h1[4] = { units[i1], units[i2], units[i3], 0 }, h2[4] = { units[g1], units[g2], units[g3], 0 };
                        fe c1[4] = { 0, 0, 0, 0 }, c2[4] = { a1, a2, (fe)nu, 0 };
                        mkblock(U1, c1, h1); mkblock(U2, c2, h2); ncand++;
                        int bad = 0; fe lam[4];
                        static const int sup[3][2] = { {0, 1}, {0, 2}, {1, 2} };
                        for (int s = 0; s < 3 && !bad; s++) {
                            for (int64_t t1 = 0; t1 < FQ1 && !bad; t1++) for (int64_t t2 = 0; t2 < FQ1; t2++) {
                                lam[0] = lam[1] = lam[2] = Z0; lam[3] = 0;
                                lam[sup[s][0]] = (fe)((t1 * 11 + 5) % FQ1); lam[sup[s][1]] = (fe)((t2 * 13 + 2) % FQ1);
                                if (wt(U1, lam) + wt(U2, lam) + 1 > 3) { bad = 1; break; }
                            }
                        }
                        if (bad) continue;
                        pass3++;
                        /* everything else: all lambda in F^4 up to scalars */
                        for (int lead = 3; lead >= 0 && !bad; lead--) {
                            int64_t cnt = 1; for (int i = 0; i < lead; i++) cnt *= FQ;
                            for (int64_t idx = 0; idx < cnt; idx++) {
                                int64_t z = idx;
                                for (int i = 0; i < 4; i++) lam[i] = Z0;
                                lam[lead] = 0;
                                for (int i = 0; i < lead; i++) { int64_t d = z % FQ; z /= FQ; lam[i] = d == 0 ? Z0 : (fe)(d - 1); }
                                int w = wt(U1, lam) + wt(U2, lam) + (lam[0] == Z0) + (lam[1] == Z0) + (lam[2] == Z0);
                                if (w > 3) { bad = 1; break; }
                            }
                        }
                        if (!bad) {
                            nsol++;
                            #pragma omp critical
                            { printf("BFSOL4 h=(%d,%d,%d) g=(%d,%d,%d) loga1=%d loga2=%d nu_a3=%d\n", h1[0], h1[1], h1[2], h2[0], h2[1], h2[2], (int)a1, (int)a2, nu); fflush(stdout); }
                        }
                    }
                }
            }
        }
        printf("# candidates passing the three projections: %lld\n", pass3);
    }
    printf("# candidates %lld, solutions %lld\n", ncand, nsol);
    return 0;
}
