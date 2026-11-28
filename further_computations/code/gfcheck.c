/* gfcheck.c -- brute-force verification of the partition lemma ("Lemma GF", covering form) for small (q,m):
 *   if f_1..f_{q-1} are F_q-linear maps F -> F (F = F_{q^m}) such that the sets V(f_i) = {f_i(x)/x : x != 0}
 *   partition F^*, then every f_i is a monomial delta x^(q^s) with gcd(s,m) = 1.
 * (Equivalent to the lemma: U_i = {(f_i(x),x)} are the m-dimensional F_q-subspaces of F^2 whose linear sets
 *  avoid <(1,0)> and partition PG(1,Q) minus the two points <(1,0)>, <(0,1)>.)
 * Method: enumerate ALL q-polynomials f = sum c_j x^(q^j) (Q^m of them); keep those with |V(f)| = theta and
 * 0 not in V(f) ("admissible"); then find all exact covers of F^* by q-1 admissible value sets (DFS on the
 * smallest uncovered element) and check that every member of every cover is a monomial with gcd(s,m)=1.
 * usage: gfcheck p e m
 */
#include "ff.h"
typedef struct { uint64_t mask[8]; int mono; } adm_t;   /* Q <= 512 */
static adm_t *A; static long nA, capA;
static int *lst[512]; static int nl[512], cl[512];
static long covers = 0, bad_covers = 0; static int q, m;
static char *used_in_cover;
static int stack_[64];
static void dfs(uint64_t *cov, int depth) {
    int e = -1;
    for (int i = 0; i < FQ1; i++) if (!(cov[i >> 6] >> (i & 63) & 1)) { e = i; break; }
    if (e < 0) {
        covers++;
        int allmono = 1;
        for (int d = 0; d < depth; d++) { used_in_cover[stack_[d]] = 1; if (!A[stack_[d]].mono) allmono = 0; }
        if (!allmono || depth != q - 1) bad_covers++;
        return;
    }
    for (int u = 0; u < nl[e]; u++) {
        adm_t *f = &A[lst[e][u]];
        int ok = 1;
        for (int w = 0; w < 8; w++) if (f->mask[w] & cov[w]) { ok = 0; break; }
        if (!ok) continue;
        uint64_t nc[8]; for (int w = 0; w < 8; w++) nc[w] = cov[w] | f->mask[w];
        stack_[depth] = lst[e][u];
        dfs(nc, depth + 1);
    }
}
static int gcd(int a, int b) { while (b) { int t = a % b; a = b; b = t; } return a; }
int main(int argc, char **argv) {
    int p = atoi(argv[1]), e = atoi(argv[2]); m = atoi(argv[3]);
    ff_init(p, e, m, 0); q = (int)Fq;
    if (FQ > 512) { fprintf(stderr, "Q too large\n"); return 1; }
    ff_describe(stdout);
    long theta = THETA; long total = 0, nmono = 0;
    fe c[16]; for (int j = 0; j < m; j++) c[j] = Z0;
    /* precompute x^(q^j - 1) for projective representatives x = w^i */
    fe *xp = (fe*)malloc(sizeof(fe) * theta * m);
    for (long i = 0; i < theta; i++) for (int j = 0; j < m; j++) xp[i * m + j] = fdiv(ffrob((fe)i, j), (fe)i);
    int *stamp = (int*)calloc(FQ + 1, sizeof(int)); int st = 0;
    while (1) {
        /* evaluate */
        total++; st++;
        int ok = 1; uint64_t mask[8] = {0};
        for (long i = 0; i < theta && ok; i++) {
            fe v = Z0;
            for (int j = 0; j < m; j++) if (c[j] != Z0) v = fadd(v, fmul(c[j], xp[i * m + j]));
            if (v == Z0 || stamp[v] == st) ok = 0; else { stamp[v] = st; mask[v >> 6] |= 1ULL << (v & 63); }
        }
        if (ok) {
            if (nA == capA) { capA = capA ? 2 * capA : 1024; A = (adm_t*)realloc(A, sizeof(adm_t) * capA); }
            memcpy(A[nA].mask, mask, sizeof mask);
            int nz = 0, jj = -1; for (int j = 0; j < m; j++) if (c[j] != Z0) { nz++; jj = j; }
            A[nA].mono = (nz == 1 && gcd(jj, m) == 1);
            nmono += A[nA].mono; nA++;
        }
        int j = 0;
        for (; j < m; j++) { if (c[j] == Z0) { c[j] = 0; break; } else if (c[j] + 1 < FQ1) { c[j]++; break; } else c[j] = Z0; }
        if (j == m) break;
    }
    printf("q-polynomials enumerated: %ld (= Q^m), admissible (|V| = theta, 0 not in V): %ld, of which monomials with unit exponent: %ld\n", total, nA, nmono);
    for (long u = 0; u < nA; u++) for (int i = 0; i < FQ1; i++) if (A[u].mask[i >> 6] >> (i & 63) & 1) {
        if (nl[i] == cl[i]) { cl[i] = cl[i] ? 2 * cl[i] : 64; lst[i] = (int*)realloc(lst[i], sizeof(int) * cl[i]); }
        lst[i][nl[i]++] = (int)u;
    }
    used_in_cover = (char*)calloc(nA + 1, 1);
    uint64_t cov[8] = {0};
    dfs(cov, 0);
    long nused = 0, nused_nonmono = 0;
    for (long u = 0; u < nA; u++) if (used_in_cover[u]) { nused++; if (!A[u].mono) nused_nonmono++; }
    printf("exact covers of F^* by admissible value sets (ordered by smallest element): %ld; covers with a non-monomial member or != q-1 members: %ld\n", covers, bad_covers);
    printf("admissible f occurring in some cover: %ld, non-monomial among them: %ld  => lemma %s for (q,m) = (%d,%d)\n", nused, nused_nonmono, (bad_covers == 0 && covers > 0) ? "VERIFIED" : "FAILS", q, m);
    return 0;
}
