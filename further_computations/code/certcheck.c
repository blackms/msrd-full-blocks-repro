/* certcheck.c: see the comment before main */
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

/* certcheck.c -- definition-level check of violation certificates printed by mono5c.
 * Reads lines "REJECT h=(a,b,c,d) nu=N loga=(x,y,z): support {...} bound B, hyperplane (logs, Z = zero) (l0,l1,l2,l3,l4) kernels i + j"
 * and recomputes, for the two blocks U = {(x, x^(q^h1),..)}, U' = {(x, w^nu x^(q^h1), w^x x^(q^h2), ...)} over F_{q^5},
 * wt_U(lambda) = 5 - rank_{F_q}{lambda . u(w^j) : j = 0..4} from explicit F_q-coordinates (no Dickson matrix),
 * plus the number of points e_2,e_3,e_4 on the hyperplane; reports whether the total weight exceeds k - 1 = 4.
 * usage: certcheck p e skip < rejects
 */
int main(int argc, char **argv) {
    ff_init(atoi(argv[1]), atoi(argv[2]), 5, atoi(argv[3])); build_fq();
    char line[1024]; int n = 0, ok = 0;
    while (fgets(line, sizeof line, stdin)) {
        int h[4], nu, la[3], l[5], zero, B, k1, k2; char sup[64];
        if (sscanf(line, "REJECT h=(%d,%d,%d,%d) nu=%d loga=(%d,%d,%d): support {%63[^}]} bound %d, hyperplane (logs, %d = zero) (%d,%d,%d,%d,%d) kernels %d + %d",
                   &h[0], &h[1], &h[2], &h[3], &nu, &la[0], &la[1], &la[2], sup, &B, &zero, &l[0], &l[1], &l[2], &l[3], &l[4], &k1, &k2) != 18) continue;
        n++;
        int ex[5] = { 0, h[0], h[1], h[2], h[3] };
        fe co[2][5] = { { 0, 0, 0, 0, 0 }, { 0, (fe)nu, (fe)la[0], (fe)la[1], (fe)la[2] } };
        int tot = 0, wb[2];
        for (int b = 0; b < 2; b++) {
            fe v[5];
            for (int j = 0; j < 5; j++) {
                fe s = Z0;
                for (int i = 0; i < 5; i++) if (l[i] != zero) s = fadd(s, fmul((fe)l[i], fmul(co[b][i], ffrob((fe)j, ex[i]))));
                v[j] = s;
            }
            wb[b] = 5 - fqrank(v, 5); tot += wb[b];
        }
        int pts = 0; for (int i = 2; i < 5; i++) if (l[i] == zero) pts++;
        tot += pts;
        int good = tot > 4 && wb[0] == k1 && wb[1] == k2;
        ok += good;
        printf("certificate %d: block weights %d + %d, points on the hyperplane %d, total %d > 4: %s\n", n, wb[0], wb[1], pts, tot, good ? "CONFIRMED" : "NOT CONFIRMED");
    }
    printf("# certificates %d, confirmed from the definition %d\n", n, ok);
    return 0;
}
