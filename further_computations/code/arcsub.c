/* arcsub.c -- exhaustive search, dimension 4 over F = F_{q^2} (m = 2): MSRD systems with profile
 *   (2, 1^b)      [nblk = 1]:  E  = <e_1,e_2>_{F_q}
 *   (2, 2, 1^b)   [nblk = 2]:  E  = <e_1,e_2>_{F_q},  E' = <e_3,e_4>_{F_q}
 * and a set A of b points of PG(3,Q).  MSRD <=> for every plane H: wt_E(H) (+ wt_E'(H)) + |A cap H| <= 3,
 * with wt_E(lambda) = 2 - rank_{F_q}(lambda_1, lambda_2).
 * Reductions (justified in results.md, Q4):
 *   nblk = 1: GL(4,Q)-stabiliser of E (matrices [[cA0, C],[0, D]], A0 in GL(2,q)) is transitive on ordered pairs
 *             of points (P1,P2) with P1 not on l = <e_1,e_2>, P2 not in <l,P1>; such pairs are the only admissible
 *             ones, so WLOG e_3, e_4 in A (if b >= 2).
 *   nblk = 2: two blocks of rank 2 in an MSRD system of dimension 4 span skew lines; WLOG as above.  A point
 *             (u;v) of A has u, v != 0 and <u>, <v> not in the Baer sublines; (F^*GL(2,q))^2 is transitive on such
 *             pairs of classes, so WLOG P1 = (1,w,c,cw), c in F^* (all c are run).
 * The remaining points are enumerated as increasing index sets (complete DFS, no further symmetry).
 * usage: arcsub p e nblk target   (stops early when a set with 'target' points is found; target = 0: full count)
 */
#include "ff.h"
static int NP, W;                 /* number of points, words per mask */
static fe (*pt)[4];
static uint64_t *pmask;           /* pmask[h*W ..]: points on plane h */
static int *thr, nthr;            /* thr[x*nthr + i]: planes through point x */
static int8_t *cnt; static int nblk, target;
static long hist[64]; static int best = 0; static int bestset[64], cur[64];
static int q;
static int fqdep(fe a, fe b) {    /* rank_{F_q}(a,b) */
    if (a == Z0 && b == Z0) return 0;
    if (a == Z0 || b == Z0) return 1;
    return (fdiv(a, b) % THETA == 0) ? 1 : 2;
}
static int add_point(int x, uint64_t *forb) {       /* returns 0 if some plane would exceed 3 */
    for (int i = 0; i < nthr; i++) if (cnt[thr[(long)x * nthr + i]] >= 3) return 0;
    for (int i = 0; i < nthr; i++) {
        int h = thr[(long)x * nthr + i];
        if (++cnt[h] == 3) { uint64_t *mk = pmask + (long)h * W; for (int w = 0; w < W; w++) forb[w] |= mk[w]; }
    }
    return 1;
}
static void del_point(int x) { for (int i = 0; i < nthr; i++) cnt[thr[(long)x * nthr + i]]--; }
static int stopflag = 0;
static void dfs(int depth, int start, const uint64_t *forb) {
    hist[depth]++;
    if (depth > best) { best = depth; memcpy(bestset, cur, sizeof(int) * depth); }
    if (target && depth >= target) { stopflag = 1; return; }
    if (target) {                                   /* bound: not enough admissible points left */
        int rem = 0;
        for (int w = start >> 6; w < W; w++) { uint64_t a = ~forb[w]; if (w == (start >> 6)) a &= ~0ULL << (start & 63); if (w == W - 1 && (NP & 63)) a &= (1ULL << (NP & 63)) - 1; rem += __builtin_popcountll(a); }
        if (depth + rem < target) return;
    }
    uint64_t *nf = (uint64_t*)alloca(sizeof(uint64_t) * W);
    for (int x = start; x < NP && !stopflag; x++) {
        if (forb[x >> 6] >> (x & 63) & 1) continue;
        memcpy(nf, forb, sizeof(uint64_t) * W);
        if (!add_point(x, nf)) continue;            /* cannot happen (x not forbidden), kept as a guard */
        cur[depth] = x;
        dfs(depth + 1, x + 1, nf);
        del_point(x);
    }
}
static int find_pt(const fe *v) {
    fe n[4]; int lead = -1;
    for (int i = 0; i < 4; i++) if (v[i] != Z0) { lead = i; break; }
    for (int i = 0; i < 4; i++) n[i] = v[i] == Z0 ? Z0 : fdiv(v[i], v[lead]);
    for (int x = 0; x < NP; x++) if (!memcmp(pt[x], n, sizeof n)) return x;
    return -1;
}
int main(int argc, char **argv) {
    if (argc < 5) { fprintf(stderr, "usage: arcsub p e nblk target\n"); return 1; }
    int p = atoi(argv[1]), e = atoi(argv[2]); nblk = atoi(argv[3]); target = atoi(argv[4]);
    ff_init(p, e, 2, 0); q = (int)Fq;
    ff_describe(stdout);
    NP = (int)((FQ * FQ * FQ * FQ - 1) / (FQ - 1)); W = (NP + 63) / 64;
    pt = malloc(sizeof(fe[4]) * NP);
    int n = 0;
    for (int lead = 0; lead < 4; lead++) {
        long c = 1; for (int i = lead + 1; i < 4; i++) c *= FQ;
        for (long idx = 0; idx < c; idx++) {
            long z = idx;
            for (int i = 0; i < lead; i++) pt[n][i] = Z0;
            pt[n][lead] = 0;
            for (int i = lead + 1; i < 4; i++) { long d = z % FQ; z /= FQ; pt[n][i] = d == 0 ? Z0 : (fe)(d - 1); }
            n++;
        }
    }
    pmask = calloc((size_t)NP * W, sizeof(uint64_t));
    nthr = (int)((FQ * FQ * FQ - 1) / (FQ - 1));
    thr = malloc(sizeof(int) * (size_t)NP * nthr);
    int *fill = calloc(NP, sizeof(int));
    for (int h = 0; h < NP; h++) for (int x = 0; x < NP; x++) {
        fe s = Z0;
        for (int i = 0; i < 4; i++) s = fadd(s, fmul(pt[h][i], pt[x][i]));
        if (s == Z0) { pmask[(long)h * W + (x >> 6)] |= 1ULL << (x & 63); thr[(long)x * nthr + fill[x]++] = h; }
    }
    cnt = calloc(NP, 1);
    uint64_t *forb0 = calloc(W, sizeof(uint64_t));
    long w0hist[5] = {0};
    for (int h = 0; h < NP; h++) {
        int w = 2 - fqdep(pt[h][0], pt[h][1]);
        if (nblk == 2) w += 2 - fqdep(pt[h][2], pt[h][3]);
        cnt[h] = (int8_t)w; w0hist[w]++;
        if (w > 3) { printf("blocks alone not MSRD?!\n"); return 1; }
        if (w == 3) for (int ww = 0; ww < W; ww++) forb0[ww] |= pmask[(long)h * W + ww];
    }
    printf("# PG(3,%lld): %d points; block weights of planes: 0:%ld 1:%ld 2:%ld 3:%ld; nblk=%d\n", (long long)FQ, NP, w0hist[0], w0hist[1], w0hist[2], w0hist[3], nblk);
    int8_t *cnt0 = malloc(NP); memcpy(cnt0, cnt, NP);
    int nruns = nblk == 1 ? 1 : (int)FQ1;
    for (int run = 0; run < nruns && !stopflag; run++) {
        memcpy(cnt, cnt0, NP);
        uint64_t *forb = malloc(sizeof(uint64_t) * W); memcpy(forb, forb0, sizeof(uint64_t) * W);
        int nforced = 0, forced[4];
        if (nblk == 1 && getenv("NOFORCE")) { /* reduction-free run: no forced points */ }
        else if (nblk == 1) {
            fe e3[4] = {Z0, Z0, 0, Z0}, e4[4] = {Z0, Z0, Z0, 0};
            forced[nforced++] = find_pt(e3); forced[nforced++] = find_pt(e4);
        } else {
            fe v[4] = {0, 1, (fe)run, fmul((fe)run, 1)};          /* (1, w, c, c w), c = w^run */
            forced[nforced++] = find_pt(v);
        }
        int ok = 1;
        for (int i = 0; i < nforced; i++) {
            int x = forced[i];
            if ((forb[x >> 6] >> (x & 63) & 1) || !add_point(x, forb)) { ok = 0; break; }
            cur[i] = x;
        }
        if (!ok) { printf("# run %d: forced points not admissible\n", run); continue; }
        /* forced points must not be chosen again: mark them forbidden */
        for (int i = 0; i < nforced; i++) forb[forced[i] >> 6] |= 1ULL << (forced[i] & 63);
        long before[64]; memcpy(before, hist, sizeof hist);
        dfs(nforced, 0, forb);
        printf("# run %d: sets containing the forced points, by total number of points:", run);
        for (int d = nforced; d < 64; d++) if (hist[d] - before[d]) printf(" %d:%ld", d, hist[d] - before[d]);
        printf("\n"); fflush(stdout);
        free(forb);
    }
    printf("maximum number of points b = %d  (profile (%s1^%d), k = 4, M = %lld, Q+1 = %lld)%s\n", best, nblk == 1 ? "2," : "2,2,", best,
           (long long)(nblk * (Fq + 1) + best), (long long)(FQ + 1), stopflag ? "  [target reached, search stopped]" : (target ? "  [exhaustive: no set with target many points; the maximum shown is only a lower bound unless it equals target-1]" : "  [exhaustive]"));
    printf("example (points as log vectors, -1 = zero):");
    for (int i = 0; i < best; i++) { printf(" ("); for (int j = 0; j < 4; j++) printf("%d%s", pt[bestset[i]][j] == Z0 ? -1 : (int)pt[bestset[i]][j], j < 3 ? "," : ")"); }
    printf("\n");
    return 0;
}
