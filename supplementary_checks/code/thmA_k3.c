/* thmA_k3.c -- self-contained program (uses no other file of the package).
 *
 * Exhaustive search, from the definition, for MSRD systems of dimension 3 over F = F_{p^m}
 * (q = p prime, p in {2,3}) consisting of p-1 blocks of rank m and one block E of rank 2.
 * Theorem A (k = 3) says: none for m >= 3.  Controls at m = 2 must find systems.
 *
 * Reductions used (all are consequences of the definition, none uses Lemma L):
 *  (i)   <E>_F has F-dimension 2 (otherwise a hyperplane through E and a vector of U_1 has weight >= 3),
 *        so up to GL(3,Q): E = F_p e1 + F_p e2, H_E = {z3 = 0}, wt(H_E) = 2, hence U_n meets H_E in 0 and
 *        U_n = {(f_n(x), g_n(x), x)} with q-polynomials f_n, g_n.
 *  (ii)  hyperplane l = (l1,l2,l3): wt = sum_n dim ker(l1 f_n + l2 g_n + l3 x) + dim{(a,b) in F_p^2 : l1 a + l2 b = 0}.
 *        For (l1:l2) = c in PG(1,p) the last term is 1, so for h_{n,c} = c1 f_n + c2 g_n the value multisets
 *        {h_{n,c}(x)/x} must be "scattered" (every value from one F_p^*-class of x only) and pairwise
 *        disjoint in n.  This is the pruning.  Survivors get the complete test on all hyperplanes.
 *  (iii) normalisation (flag norm=1): e3 -> e3 + a e1 + b e2 kills the x-coefficients of f_1, g_1;
 *        diag(c,c,1) followed by the block scalar 1/c on E makes the first non-zero coefficient of f_1 one.
 *        With norm=0 nothing is normalised: the count is the number of ordered (U_1,..,U_{p-1}) for the fixed E.
 *
 * usage: thmA_k3 p m norm
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

static int p, m, Q, NR;            /* NR = number of classes of F-star modulo F_p-star */
static int *addt, *negt, *expt, *logt, *frob; /* frob[i*Q+a] = a^(p^i) */
static int *rep;                   /* representatives of F-star modulo F_p-star */
static int *pwq;                   /* pwq[i*NR+j] = rep[j]^(p^i - 1) */

static inline int ADD(int a, int b) { return addt[a * Q + b]; }
static inline int MUL(int a, int b) { return (a && b) ? expt[logt[a] + logt[b]] : 0; }

static int dig_add(int a, int b) { int r = 0, w = 1; for (int i = 0; i < m; i++) { r += ((a % p + b % p) % p) * w; a /= p; b /= p; w *= p; } return r; }
static int dig_neg(int a) { int r = 0, w = 1; for (int i = 0; i < m; i++) { r += ((p - a % p) % p) * w; a /= p; w *= p; } return r; }

static int mulx(int a, const int *low) {
    int d[16], nd[16], top;
    for (int i = 0; i < m; i++) { d[i] = a % p; a /= p; }
    top = d[m - 1];
    nd[0] = 0; for (int i = 1; i < m; i++) nd[i] = d[i - 1];
    int r = 0, w = 1;
    for (int i = 0; i < m; i++) { int v = ((nd[i] - top * low[i]) % p + p) % p; r += v * w; w *= p; }
    return r;
}

static void build_field(void) {
    Q = 1; for (int i = 0; i < m; i++) Q *= p;
    addt = malloc(sizeof(int) * Q * Q); negt = malloc(sizeof(int) * Q);
    expt = malloc(sizeof(int) * 2 * Q); logt = malloc(sizeof(int) * Q);
    for (int a = 0; a < Q; a++) { negt[a] = dig_neg(a); for (int b = 0; b < Q; b++) addt[a * Q + b] = dig_add(a, b); }
    int low[16], found = 0;
    for (int code = 0; code < Q && !found; code++) {
        int c = code; for (int i = 0; i < m; i++) { low[i] = c % p; c /= p; }
        if (low[0] == 0) continue;
        int a = 1, n = 0, ok = 1;
        do { a = mulx(a, low); n++; if (a == 0 || n > Q) { ok = 0; break; } } while (a != 1);
        if (ok && n == Q - 1) found = 1;
    }
    if (!found) { fprintf(stderr, "no primitive polynomial\n"); exit(1); }
    printf("field F_%d^%d: x^%d = -(", p, m, m); for (int i = 0; i < m; i++) printf("%d%s", low[i], i + 1 < m ? "," : ""); printf(") [low coefficients c_0..c_{m-1}]\n");
    int a = 1;
    for (int i = 0; i < Q - 1; i++) { expt[i] = a; logt[a] = i; a = mulx(a, low); }
    for (int i = Q - 1; i < 2 * Q; i++) expt[i] = expt[i - (Q - 1)];
    frob = malloc(sizeof(int) * m * Q);
    for (int x = 0; x < Q; x++) { int y = x; for (int i = 0; i < m; i++) { frob[i * Q + x] = y; int z = 1; for (int t = 0; t < p; t++) z = MUL(z, y); y = z; } }
    /* representatives of F-star modulo F_p-star */
    NR = (Q - 1) / (p - 1); rep = malloc(sizeof(int) * NR);
    char *seen = calloc(Q, 1); int k = 0;
    for (int x = 1; x < Q; x++) if (!seen[x]) { rep[k++] = x; int y = x; for (int c = 1; c < p; c++) { seen[y] = 1; y = ADD(y, x); } }
    if (k != NR) { fprintf(stderr, "rep count\n"); exit(1); }
    free(seen);
    pwq = malloc(sizeof(int) * m * NR);
    for (int i = 0; i < m; i++) for (int j = 0; j < NR; j++) pwq[i * NR + j] = MUL(frob[i * Q + rep[j]], expt[(Q - 1 - logt[rep[j]]) % (Q - 1)]);
}

typedef struct { uint64_t lo, hi; } mask_t;
static inline void mset(mask_t *M, int b) { if (b < 64) M->lo |= 1ULL << b; else M->hi |= 1ULL << (b - 64); }
static inline int mget(const mask_t *M, int b) { return b < 64 ? (M->lo >> b) & 1 : (M->hi >> (b - 64)) & 1; }
static inline int mdisj(const mask_t *A, const mask_t *B) { return !(A->lo & B->lo) && !(A->hi & B->hi); }
static inline int mcmp(const mask_t *A, const mask_t *B) { if (A->hi != B->hi) return A->hi < B->hi ? -1 : 1; if (A->lo != B->lo) return A->lo < B->lo ? -1 : 1; return 0; }

/* a q-polynomial is coef[0..m-1]; code = sum coef[i] Q^i */
static inline uint64_t enc(const int *c) { uint64_t r = 0; for (int i = m - 1; i >= 0; i--) r = r * Q + c[i]; return r; }
static inline void dec(uint64_t code, int *c) { for (int i = 0; i < m; i++) { c[i] = code % Q; code /= Q; } }

/* value mask of h(x)/x on the classes; returns 0 if some value repeats (not scattered) */
static int valmask(const int *c, mask_t *M) {
    M->lo = M->hi = 0;
    for (int j = 0; j < NR; j++) {
        int v = 0;
        for (int i = 0; i < m; i++) if (c[i]) v = ADD(v, MUL(c[i], pwq[i * NR + j]));
        if (mget(M, v)) return 0;
        mset(M, v);
    }
    return 1;
}

/* S: scattered q-polynomials with zero x-coefficient */
static uint64_t *Scode; static mask_t *Smask; static long nS = 0, capS = 0;
static void S_push(uint64_t code, mask_t M) {
    if (nS == capS) { capS = capS ? 2 * capS : 1024; Scode = realloc(Scode, capS * sizeof(uint64_t)); Smask = realloc(Smask, capS * sizeof(mask_t)); }
    Scode[nS] = code; Smask[nS] = M; nS++;
}
static long S_find(uint64_t code0) { long lo = 0, hi = nS - 1; while (lo <= hi) { long mid = (lo + hi) / 2; if (Scode[mid] == code0) return mid; if (Scode[mid] < code0) lo = mid + 1; else hi = mid - 1; } return -1; }

/* S~ = S + F x: entry index = sidx*Q + alpha, mask = translate */
static mask_t *Tmask; static long *Tord; static long nT;
static int cmpT(const void *a, const void *b) { long i = *(const long *)a, j = *(const long *)b; int c = mcmp(&Tmask[i], &Tmask[j]); if (c) return c; return i < j ? -1 : (i > j); }
static long T_lower(const mask_t *M) { long lo = 0, hi = nT; while (lo < hi) { long mid = (lo + hi) / 2; if (mcmp(&Tmask[Tord[mid]], M) < 0) lo = mid + 1; else hi = mid; } return lo; }

/* membership of a general polynomial code in S~: returns entry index or -1 */
static long T_index(uint64_t code) { int a0 = code % Q; long s = S_find(code - a0); if (s < 0) return -1; return s * (long)Q + a0; }
static uint64_t T_code(long idx) { return Scode[idx / Q] + (uint64_t)(idx % Q); }

static uint64_t padd(uint64_t a, uint64_t b, int sign) { /* a + sign*b coefficientwise */
    int ca[16], cb[16]; dec(a, ca); dec(b, cb);
    for (int i = 0; i < m; i++) ca[i] = ADD(ca[i], sign > 0 ? cb[i] : negt[cb[i]]);
    return enc(ca);
}

static int kerdim(const int *c) { /* dim_{F_p} ker of the q-polynomial c */
    int z = 0;
    for (int x = 0; x < Q; x++) { int v = 0; for (int i = 0; i < m; i++) if (c[i]) v = ADD(v, MUL(c[i], frob[i * Q + x])); if (v == 0) z++; }
    int d = 0; while (z > 1) { z /= p; d++; } return d;
}

/* complete test from the definition: all hyperplanes of F^3 */
static int full_check(int nb, const uint64_t *fc, const uint64_t *gc) {
    int f[4][16], g[4][16];
    for (int n = 0; n < nb; n++) { dec(fc[n], f[n]); dec(gc[n], g[n]); }
    for (int type = 0; type < 3; type++) {
        long cnt = type == 0 ? (long)Q * Q : (type == 1 ? Q : 1);
        for (long t = 0; t < cnt; t++) {
            int l1, l2, l3;
            if (type == 0) { l1 = 1; l2 = t / Q; l3 = t % Q; } else if (type == 1) { l1 = 0; l2 = 1; l3 = t; } else { l1 = 0; l2 = 0; l3 = 1; }
            int w = 0, ez = 0;
            for (int a = 0; a < p; a++) for (int b = 0; b < p; b++) if (ADD(MUL(l1, a), MUL(l2, b)) == 0) ez++; /* F_p embedded as 0..p-1 */
            { int d = 0; while (ez > 1) { ez /= p; d++; } w += d; }
            for (int n = 0; n < nb; n++) {
                int c[16];
                for (int i = 0; i < m; i++) c[i] = ADD(MUL(l1, f[n][i]), MUL(l2, g[n][i]));
                c[0] = ADD(c[0], l3);
                w += kerdim(c);
            }
            if (w > 2) return 0;
        }
    }
    return 1;
}

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: %s p m norm\n", argv[0]); return 1; }
    p = atoi(argv[1]); m = atoi(argv[2]); int norm = atoi(argv[3]);
    if (!(p == 2 || p == 3) || m < 2) { fprintf(stderr, "p in {2,3}, m >= 2\n"); return 1; }
    build_field();
    if (Q > 128) { fprintf(stderr, "Q too large for the masks\n"); return 1; }
    printf("(q,m,k) = (%d,%d,3), Q = %d, classes of F^*/F_q^* = %d, normalisation = %d\n", p, m, Q, NR, norm);

    /* 1. S: all q-polynomials with zero x-coefficient that are scattered */
    uint64_t total = 1; for (int i = 0; i < m - 1; i++) total *= Q;
    long nthreads_chunks = Q;                      /* chunk on the top coefficient */
    uint64_t per = total / Q;
    #pragma omp parallel for schedule(dynamic, 1)
    for (long top = 0; top < nthreads_chunks; top++) {
        uint64_t *lc = NULL; mask_t *lm = NULL; long ln = 0, lcap = 0;
        int c[16];
        for (uint64_t r = 0; r < per; r++) {
            uint64_t code = ((uint64_t)top * per + r) * Q; /* shift: coefficient 0 is zero */
            if (code == 0) continue;
            dec(code, c);
            mask_t M;
            if (valmask(c, &M)) { if (ln == lcap) { lcap = lcap ? 2 * lcap : 256; lc = realloc(lc, lcap * sizeof(uint64_t)); lm = realloc(lm, lcap * sizeof(mask_t)); } lc[ln] = code; lm[ln] = M; ln++; }
        }
        #pragma omp critical
        { for (long i = 0; i < ln; i++) S_push(lc[i], lm[i]); }
        free(lc); free(lm);
    }
    /* sort S by code */
    { long *ord = malloc(nS * sizeof(long)); for (long i = 0; i < nS; i++) ord[i] = i;
      /* simple insertion into sorted arrays via qsort on pairs */
      typedef struct { uint64_t c; mask_t M; } pr_t; pr_t *tmp = malloc(nS * sizeof(pr_t));
      for (long i = 0; i < nS; i++) { tmp[i].c = Scode[i]; tmp[i].M = Smask[i]; }
      int cmpc(const void *a, const void *b) { uint64_t x = ((const pr_t *)a)->c, y = ((const pr_t *)b)->c; return x < y ? -1 : (x > y); }
      qsort(tmp, nS, sizeof(pr_t), cmpc);
      for (long i = 0; i < nS; i++) { Scode[i] = tmp[i].c; Smask[i] = tmp[i].M; }
      free(tmp); free(ord); }
    printf("candidates with zero x-coefficient: %llu; scattered (set S): %ld\n", (unsigned long long)(total - 1), nS);

    /* 2. S~ with translated masks, and the order by mask */
    nT = nS * (long)Q; Tmask = malloc(nT * sizeof(mask_t)); Tord = malloc(nT * sizeof(long));
    for (long s = 0; s < nS; s++) for (int al = 0; al < Q; al++) {
        mask_t M = {0, 0};
        for (int v = 0; v < Q; v++) if (mget(&Smask[s], v)) mset(&M, ADD(v, al));
        Tmask[s * Q + al] = M; Tord[s * Q + al] = s * Q + al;
    }
    qsort(Tord, nT, sizeof(long), cmpT);
    printf("scattered q-polynomials in all (set S~ = S + F x): %ld\n", nT);
    mask_t ALL = {0, 0}; for (int v = 0; v < Q; v++) mset(&ALL, v);

    long n_f1 = 0, n_b1 = 0, n_cand = 0, n_pass_prune = 0, n_msrd = 0;
    long lim1 = norm ? nS : nT;
    for (long i1 = 0; i1 < lim1; i1++) {
        long fi = norm ? i1 * Q : i1;              /* index in S~ */
        uint64_t f1 = T_code(fi);
        if (norm) { int c[16]; dec(f1, c); int first = 0; for (int i = 0; i < m; i++) if (c[i]) { first = c[i]; break; } if (first != 1) continue; }
        n_f1++;
        /* completions of f1 for the second block (p = 3) */
        long *F2 = NULL; long nF2 = 0;
        if (p == 3) {
            mask_t C = {ALL.lo & ~Tmask[fi].lo, ALL.hi & ~Tmask[fi].hi};
            for (int v = 0; v < Q; v++) if (mget(&C, v)) {
                mask_t Tg = C; if (v < 64) Tg.lo &= ~(1ULL << v); else Tg.hi &= ~(1ULL << (v - 64));
                for (long pos = T_lower(&Tg); pos < nT && mcmp(&Tmask[Tord[pos]], &Tg) == 0; pos++) { F2 = realloc(F2, (nF2 + 1) * sizeof(long)); F2[nF2++] = Tord[pos]; }
            }
        }
        for (long j1 = 0; j1 < lim1; j1++) {
            long gi = norm ? j1 * Q : j1;
            uint64_t g1 = T_code(gi);
            long si = T_index(padd(f1, g1, +1)); if (si < 0) continue;
            long di = -1;
            if (p == 3) { di = T_index(padd(f1, g1, -1)); if (di < 0) continue; }
            n_b1++;
            if (p == 2) {
                n_cand++; n_pass_prune++;
                uint64_t fc[1] = {f1}, gc[1] = {g1};
                if (full_check(1, fc, gc)) n_msrd++;
                continue;
            }
            /* p == 3: second block */
            mask_t C = {ALL.lo & ~Tmask[gi].lo, ALL.hi & ~Tmask[gi].hi};
            for (int v = 0; v < Q; v++) if (mget(&C, v)) {
                mask_t Tg = C; if (v < 64) Tg.lo &= ~(1ULL << v); else Tg.hi &= ~(1ULL << (v - 64));
                for (long pos = T_lower(&Tg); pos < nT && mcmp(&Tmask[Tord[pos]], &Tg) == 0; pos++) {
                    long g2i = Tord[pos]; uint64_t g2 = T_code(g2i);
                    for (long a = 0; a < nF2; a++) {
                        uint64_t f2 = T_code(F2[a]);
                        n_cand++;
                        long s2 = T_index(padd(f2, g2, +1)); if (s2 < 0 || !mdisj(&Tmask[s2], &Tmask[si])) continue;
                        long d2 = T_index(padd(f2, g2, -1)); if (d2 < 0 || !mdisj(&Tmask[d2], &Tmask[di])) continue;
                        n_pass_prune++;
                        uint64_t fc[2] = {f1, f2}, gc[2] = {g1, g2};
                        if (full_check(2, fc, gc)) n_msrd++;
                    }
                }
            }
        }
        free(F2);
    }
    printf("first-block polynomials f_1 examined: %ld\n", n_f1);
    printf("pairs (f_1,g_1) with all F_q-combinations scattered: %ld\n", n_b1);
    printf("candidate systems after the value-set conditions on f, g: %ld\n", n_cand);
    printf("candidates passing the pruning on all F_q-directions (given the complete test): %ld\n", n_pass_prune);
    printf("MSRD systems (complete test on all hyperplanes): %ld\n", n_msrd);
    return 0;
}
