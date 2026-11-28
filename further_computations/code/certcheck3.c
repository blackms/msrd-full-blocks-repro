/* certcheck3.c: see the comment before main */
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

/* certcheck3.c -- definition-level check of the certificates printed by quad4 (step 2):
 * "CERT st=(s,t) st'=(s',t') a=A b=B zero=Z lambda=(l1,l2,l3)" claims that the hyperplane lambda has weight >= 3 in the
 * dimension-3 system  <e1>, <e2>, U = {(x^(q^s), x^(q^t), x)}, U' = {(w^A x^(q^s'), w^B x^(q^t'), x)}.
 * Weights are recomputed as m - rank_{F_q}{lambda . u(w^j)} from explicit F_q-coordinates, plus [l1 = 0] + [l2 = 0].
 * usage: certcheck3 p e m skip < log
 */
int main(int argc, char **argv) {
    ff_init(atoi(argv[1]), atoi(argv[2]), atoi(argv[3]), atoi(argv[4])); build_fq();
    char line[1024]; long n = 0, ok = 0;
    while (fgets(line, sizeof line, stdin)) {
        int s, t, sp, tp, A, B, Z, l[3];
        if (sscanf(line, "CERT st=(%d,%d) st'=(%d,%d) a=%d b=%d zero=%d lambda=(%d,%d,%d)", &s, &t, &sp, &tp, &A, &B, &Z, &l[0], &l[1], &l[2]) != 10) continue;
        n++;
        int ex[2][3] = { { s, t, 0 }, { sp, tp, 0 } }; fe co[2][3] = { { 0, 0, 0 }, { (fe)A, (fe)B, 0 } };
        int tot = 0;
        for (int b = 0; b < 2; b++) {
            fe v[40];
            for (int j = 0; j < m; j++) {
                fe sum = Z0;
                for (int i = 0; i < 3; i++) if (l[i] != Z) sum = fadd(sum, fmul((fe)l[i], fmul(co[b][i], ffrob((fe)j, ex[b][i]))));
                v[j] = sum;
            }
            tot += m - fqrank(v, m);
        }
        tot += (l[0] == Z) + (l[1] == Z);
        if (tot >= 3) ok++; else printf("NOT CONFIRMED: %s", line);
    }
    printf("# certificates %ld, confirmed from the definition (weight >= 3 > k-1 = 2): %ld\n", n, ok);
    return 0;
}
