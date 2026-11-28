/* validate.c -- definition-level validation of a sum-rank metric code given by a system.
 * Input (text): p e m skip k t, then for each block: n_i followed by n_i vectors of k entries
 * (logs w.r.t. the primitive element of ff.h with the given 'skip'; -1 = zero).
 * The generator matrix is G = (G_1 | ... | G_t), columns of G_i = the given vectors.
 * For every x in F^k \ {0} (up to F^*-scalars) the codeword is c = xG; its sum-rank weight is
 * sum_i rank_{F_q}(c^(i)), where rank_{F_q} of a tuple of elements of F is the F_q-dimension of
 * their span, computed here from explicit F_q-coordinates (Gaussian elimination over F_q).
 * No Dickson matrices, no normal form, no kernel computations.
 * Output: N, k, minimum distance, weight distribution, MSRD yes/no (d == N-k+1).
 */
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
int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: validate file\n"); return 1; }
    FILE *f = fopen(argv[1], "r"); if (!f) { perror("open"); return 1; }
    int p, e, mm, skip, k, t;
    if (fscanf(f, "%d %d %d %d %d %d", &p, &e, &mm, &skip, &k, &t) != 6) return 1;
    ff_init(p, e, mm, skip); build_fq();
    int n[64], N = 0; fe *vec[64];
    for (int i = 0; i < t; i++) {
        if (fscanf(f, "%d", &n[i]) != 1) return 1;
        vec[i] = (fe*)malloc(sizeof(fe) * n[i] * k);
        for (int j = 0; j < n[i] * k; j++) { int x; if (fscanf(f, "%d", &x) != 1) return 1; vec[i][j] = x < 0 ? Z0 : (fe)x; }
        N += n[i];
    }
    fclose(f);
    ff_describe(stdout);
    printf("# file %s: k = %d, t = %d, profile (", argv[1], k, t);
    for (int i = 0; i < t; i++) printf("%d%s", n[i], i + 1 < t ? "," : ")");
    printf(", N = %d\n", N);
    /* block ranks: each block must have F_q-independent columns: check via x = unit vectors is not enough; skipped (weights below certify d) */
    int64_t *hist = (int64_t*)calloc(N + 1, sizeof(int64_t));
    fe x[16];
    /* projective points: first non-zero coordinate = 1 */
    int64_t total = 0;
    for (int lead = 0; lead < k; lead++) {
        int free_ = k - lead - 1;
        int64_t cnt = 1; for (int i = 0; i < free_; i++) cnt *= FQ;
        for (int64_t idx = 0; idx < cnt; idx++) {
            int64_t z = idx;
            for (int i = 0; i < lead; i++) x[i] = Z0;
            x[lead] = 0;
            for (int i = lead + 1; i < k; i++) { int64_t d = z % FQ; z /= FQ; x[i] = d == 0 ? Z0 : (fe)(d - 1); }
            int w = 0;
            for (int b = 0; b < t; b++) {
                fe cw[40];
                for (int j = 0; j < n[b]; j++) {
                    fe s = Z0;
                    for (int i = 0; i < k; i++) s = fadd(s, fmul(x[i], vec[b][j * k + i]));
                    cw[j] = s;
                }
                w += fqrank(cw, n[b]);
            }
            hist[w]++; total++;
        }
    }
    int d = -1;
    for (int w = 0; w <= N; w++) if (hist[w] && d < 0) d = w;
    printf("projective points swept: %lld\n", (long long)total);
    printf("weight distribution (number of non-zero codewords):");
    for (int w = 0; w <= N; w++) if (hist[w]) printf(" %d: %lld", w, (long long)(hist[w] * FQ1));
    printf("\nminimum sum-rank distance d = %d, Singleton N-k+1 = %d, MSRD: %s\n", d, N - k + 1, d == N - k + 1 ? "YES" : "NO");
    return 0;
}
