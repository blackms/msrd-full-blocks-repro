/* Run A: exhaustive search, FORBIDDEN-POINT formulation, own field + geometry construction.
 *
 * Objects: Baer sublines B (q+1 points on a line l_B) of PG(2,Q), Q = q^2 = p^n.
 * A set S of sublines is valid iff
 *   (C1) l_B and B' are disjoint for all B != B' in S;
 *   (C2) no line meets three distinct members of S.
 * State of a valid S:  forb  = union of the lines l_B (B in S) and of all lines PP' with P in B, P' in B', B != B';
 *                      lforb = all lines through a point of some B in S.
 * B is admissible for S  <=>  l_B not in lforb and B is disjoint from forb   (proved in FORMULATION.md).
 *
 * mode "full": B_1 fixed (the canonical subline {(x:y:0): x,y in F_q}); every valid set containing B_1 is
 *              visited exactly once (ascending subline id).  Level-2 nodes can be split:  i mod W == w.
 * mode "reps": B_1 fixed, B_2 read from a file (one subline per line: q+1 point codes); below (B_1,B_2) every
 *              valid set containing both is visited once.
 *
 * Field: F_p[x]/(f), elements e = sum d_i p^i, f = first monic polynomial (lower coefficients in integer order)
 * whose quotient ring has no zero divisors.  Point code = x*Q^2 + y*Q + z (first nonzero coordinate 1).
 *
 * build: gcc -O2 -o msrdA msrdA.c
 * usage: msrdA p n q tmax full W w out.json [collect_size]
 *        msrdA p n q tmax reps repsfile out.json [collect_size]
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

typedef unsigned __int128 u128;
typedef uint64_t u64;

#define MAXQ 128
#define MAXT 16
static int p, n, Q, q, tmax;
static int ADD[MAXQ][MAXQ], MUL[MAXQ][MAXQ], INV[MAXQ], NEG[MAXQ];
static int Fq[MAXQ], isFq[MAXQ];
static int modulus_code;

static void digits(int e, int *d) { for (int i = 0; i < n; i++) { d[i] = e % p; e /= p; } }
static int undigits(const int *d) { int e = 0; for (int i = n - 1; i >= 0; i--) e = e * p + d[i]; return e; }

static void build_field(void) {
    int d[MAXQ][8];
    for (int a = 0; a < Q; a++) digits(a, d[a]);
    for (int a = 0; a < Q; a++) {
        int t[8];
        for (int i = 0; i < n; i++) t[i] = (p - d[a][i]) % p;
        NEG[a] = undigits(t);
        for (int b = 0; b < Q; b++) {
            for (int i = 0; i < n; i++) t[i] = (d[a][i] + d[b][i]) % p;
            ADD[a][b] = undigits(t);
        }
    }
    for (int c = 0; c < Q; c++) {
        int ok = 1;
        for (int a = 0; a < Q; a++) for (int b = 0; b < Q; b++) {
            int pr[16]; memset(pr, 0, sizeof pr);
            for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) pr[i + j] = (pr[i + j] + d[a][i] * d[b][j]) % p;
            for (int k = 2 * n - 2; k >= n; k--) {
                int cc = pr[k]; if (!cc) continue; pr[k] = 0;
                for (int i = 0; i < n; i++) pr[k - n + i] = ((pr[k - n + i] - cc * d[c][i]) % p + p) % p;
            }
            MUL[a][b] = undigits(pr);
        }
        for (int a = 1; a < Q && ok; a++) for (int b = 1; b < Q; b++) if (MUL[a][b] == 0) { ok = 0; break; }
        if (ok) { modulus_code = c; break; }
        if (c == Q - 1) { fprintf(stderr, "no irreducible polynomial found\n"); exit(1); }
    }
    for (int a = 1; a < Q; a++) { INV[a] = 0; for (int b = 1; b < Q; b++) if (MUL[a][b] == 1) INV[a] = b; if (!INV[a]) exit(1); }
    int k = 0;
    for (int a = 0; a < Q; a++) {
        int x = 1; for (int i = 0; i < q; i++) x = MUL[x][a];
        isFq[a] = (x == a); if (isFq[a]) Fq[k++] = a;
    }
    if (k != q) { fprintf(stderr, "subfield size %d != q\n", k); exit(1); }
}

/* ---------- geometry ---------- */
static int NP, NPAT, NS, W64;
static int (*vec)[3];
static int *code2idx;
static int *line_pts;     /* NP x (Q+1): point index at position pos */
static int *pt_lines;     /* NP x (Q+1) */
static uint16_t *joinL;   /* NP x NP */
static u64 *linemask;     /* NP x W64 */
static u128 *pat;         /* NPAT position masks */
static int *pat_pos;      /* NPAT x (q+1) */
static u64 *subkey;       /* NS */

static int norm_code(int x, int y, int z) {
    int s = x ? x : (y ? y : z);
    s = INV[s];
    return MUL[s][x] * Q * Q + MUL[s][y] * Q + MUL[s][z];
}
static int cmp_u128(const void *a, const void *b) {
    u128 x = *(const u128 *)a, y = *(const u128 *)b; return x < y ? -1 : (x > y ? 1 : 0);
}
static int cmp_int(const void *a, const void *b) { int x = *(const int *)a, y = *(const int *)b; return (x > y) - (x < y); }
static int cmp_u64(const void *a, const void *b) { u64 x = *(const u64 *)a, y = *(const u64 *)b; return (x > y) - (x < y); }

static u64 splitmix64(u64 x) {
    x += 0x9E3779B97F4A7C15ULL; u64 z = x;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

static inline void sub_points(int id, int *out) {   /* point indices of subline id */
    int L = id / NPAT, s = id % NPAT;
    for (int i = 0; i <= q; i++) out[i] = line_pts[(size_t)L * (Q + 1) + pat_pos[s * (q + 1) + i]];
}

static void build_geometry(void) {
    NP = Q * Q + Q + 1; W64 = (NP + 63) / 64;
    vec = malloc(sizeof(int[3]) * NP);
    code2idx = malloc(sizeof(int) * Q * Q * Q);
    for (int i = 0; i < Q * Q * Q; i++) code2idx[i] = -1;
    int k = 0;
    /* ordering here: (1,y,z), (0,1,z), (0,0,1)  -- different from the python program on purpose */
    for (int y = 0; y < Q; y++) for (int z = 0; z < Q; z++) { vec[k][0] = 1; vec[k][1] = y; vec[k][2] = z; k++; }
    for (int z = 0; z < Q; z++) { vec[k][0] = 0; vec[k][1] = 1; vec[k][2] = z; k++; }
    vec[k][0] = 0; vec[k][1] = 0; vec[k][2] = 1; k++;
    if (k != NP) exit(1);
    for (int i = 0; i < NP; i++) code2idx[vec[i][0] * Q * Q + vec[i][1] * Q + vec[i][2]] = i;

    line_pts = malloc(sizeof(int) * (size_t)NP * (Q + 1));
    pt_lines = malloc(sizeof(int) * (size_t)NP * (Q + 1));
    joinL = malloc(sizeof(uint16_t) * (size_t)NP * NP);
    linemask = calloc((size_t)NP * W64, sizeof(u64));
    int *cnt = calloc(NP, sizeof(int));
    for (int L = 0; L < NP; L++) {
        int a = vec[L][0], b = vec[L][1], c = vec[L][2];
        int P0 = -1, P1 = -1, m = 0;
        for (int P = 0; P < NP; P++) {
            int dot = ADD[ADD[MUL[a][vec[P][0]]][MUL[b][vec[P][1]]]][MUL[c][vec[P][2]]];
            if (dot == 0) { if (P0 < 0) P0 = P; else if (P1 < 0) P1 = P; m++; }
        }
        if (m != Q + 1) { fprintf(stderr, "line %d has %d points\n", L, m); exit(1); }
        int *lp = line_pts + (size_t)L * (Q + 1);
        for (int t = 0; t < Q; t++) {
            int x = ADD[vec[P0][0]][MUL[t][vec[P1][0]]], y = ADD[vec[P0][1]][MUL[t][vec[P1][1]]], z = ADD[vec[P0][2]][MUL[t][vec[P1][2]]];
            lp[t] = code2idx[norm_code(x, y, z)];
        }
        lp[Q] = P1;
        for (int i = 0; i <= Q; i++) {
            int P = lp[i];
            int dot = ADD[ADD[MUL[a][vec[P][0]]][MUL[b][vec[P][1]]]][MUL[c][vec[P][2]]];
            if (dot != 0) { fprintf(stderr, "parametrisation off the line\n"); exit(1); }
            if (linemask[(size_t)L * W64 + P / 64] >> (P % 64) & 1) { fprintf(stderr, "repeated point on line\n"); exit(1); }
            linemask[(size_t)L * W64 + P / 64] |= 1ULL << (P % 64);
            pt_lines[(size_t)P * (Q + 1) + cnt[P]++] = L;
        }
        for (int i = 0; i <= Q; i++) for (int j = 0; j <= Q; j++) if (i != j) joinL[(size_t)lp[i] * NP + lp[j]] = (uint16_t)L;
    }
    for (int P = 0; P < NP; P++) if (cnt[P] != Q + 1) { fprintf(stderr, "point degree\n"); exit(1); }
    free(cnt);

    /* patterns: sublines of PG(1,Q) as position masks; position of (a:b) is b/a (a != 0) or Q (a = 0).
       L_U, U = <u,v>_{F_q}; u normalised (L_{cU} = L_U), v any vector F_Q-independent of u. */
    size_t cap = (size_t)(Q + 1) * Q * Q, cntm = 0;
    u128 *tmp = malloc(sizeof(u128) * cap);
    for (int ui = 0; ui <= Q; ui++) {
        int u0 = ui < Q ? 1 : 0, u1 = ui < Q ? ui : 1;
        for (int v0 = 0; v0 < Q; v0++) for (int v1 = 0; v1 < Q; v1++) {
            int det = ADD[MUL[u0][v1]][NEG[MUL[u1][v0]]];
            if (det == 0) continue;
            u128 m = 0; int np_ = 0;
            for (int li = 0; li < q; li++) for (int mi = 0; mi < q; mi++) {
                int l = Fq[li], mm = Fq[mi];
                if (!l && !mm) continue;
                int a = ADD[MUL[l][u0]][MUL[mm][v0]], b = ADD[MUL[l][u1]][MUL[mm][v1]];
                int pos = a ? MUL[b][INV[a]] : Q;
                m |= (u128)1 << pos;
            }
            for (u128 x = m; x; x &= x - 1) np_++;
            if (np_ != q + 1) { fprintf(stderr, "subline with %d points\n", np_); exit(1); }
            tmp[cntm++] = m;
        }
    }
    qsort(tmp, cntm, sizeof(u128), cmp_u128);
    NPAT = 0;
    for (size_t i = 0; i < cntm; i++) if (i == 0 || tmp[i] != tmp[i - 1]) tmp[NPAT++] = tmp[i];
    if (NPAT != q * (Q + 1)) { fprintf(stderr, "NPAT=%d expected %d\n", NPAT, q * (Q + 1)); exit(1); }
    pat = malloc(sizeof(u128) * NPAT);
    pat_pos = malloc(sizeof(int) * NPAT * (q + 1));
    for (int s = 0; s < NPAT; s++) {
        pat[s] = tmp[s]; int j = 0;
        for (int pos = 0; pos <= Q; pos++) if (pat[s] >> pos & 1) pat_pos[s * (q + 1) + j++] = pos;
    }
    free(tmp);
    NS = NP * NPAT;
    subkey = malloc(sizeof(u64) * (size_t)NS);
    for (int id = 0; id < NS; id++) {
        int pts[MAXQ], codes[MAXQ];
        sub_points(id, pts);
        for (int i = 0; i <= q; i++) codes[i] = vec[pts[i]][0] * Q * Q + vec[pts[i]][1] * Q + vec[pts[i]][2];
        qsort(codes, q + 1, sizeof(int), cmp_int);
        u64 kk = 0x9E3779B97F4A7C15ULL;
        for (int i = 0; i <= q; i++) kk = splitmix64(kk ^ (u64)codes[i]);
        subkey[id] = kk;
    }
}

/* ---------- search ---------- */
typedef struct { u64 *forb; unsigned char *lforb; } State;
static State st[MAXT + 2];
static int blocks[MAXT + 2];
static int bpts[MAXT + 2][MAXQ];
static u64 nodes[MAXT + 2], maximal[MAXT + 2], hsum[MAXT + 2], hxor[MAXT + 2], msum[MAXT + 2], mxor[MAXT + 2];
static u64 full_filters, list_filters;
static int collect_size;
static FILE *fcollect;
static u64 ncollected;

static void push_block(int depth, int id) {   /* blocks[0..depth-1] present; add id as blocks[depth] */
    State *s0 = &st[depth], *s1 = &st[depth + 1];
    memcpy(s1->forb, s0->forb, sizeof(u64) * W64);
    memcpy(s1->lforb, s0->lforb, NP);
    blocks[depth] = id;
    int *bp = bpts[depth];
    sub_points(id, bp);
    int L = id / NPAT;
    const u64 *lm = linemask + (size_t)L * W64;
    for (int w = 0; w < W64; w++) s1->forb[w] |= lm[w];
    for (int i = 0; i <= q; i++) {
        const int *pl = pt_lines + (size_t)bp[i] * (Q + 1);
        for (int j = 0; j <= Q; j++) s1->lforb[pl[j]] = 1;
        for (int e = 0; e < depth; e++) for (int j = 0; j <= q; j++) {
            const u64 *m2 = linemask + (size_t)joinL[(size_t)bp[i] * NP + bpts[e][j]] * W64;
            for (int w = 0; w < W64; w++) s1->forb[w] |= m2[w];
        }
    }
}

static int full_filter(const State *s, int *out) {
    int k = 0; full_filters++;
    for (int L = 0; L < NP; L++) {
        if (s->lforb[L]) continue;
        const int *lp = line_pts + (size_t)L * (Q + 1);
        u128 am = 0; int c = 0;
        for (int pos = 0; pos <= Q; pos++) { int P = lp[pos]; if (!(s->forb[P / 64] >> (P % 64) & 1)) { am |= (u128)1 << pos; c++; } }
        if (c < q + 1) continue;
        u128 nam = ~am;
        for (int t = 0; t < NPAT; t++) if (!(pat[t] & nam)) out[k++] = L * NPAT + t;
    }
    return k;
}

static int list_filter(const State *s, const int *in, int nin, int *out) {
    int k = 0; list_filters++;
    for (int i = 0; i < nin; i++) {
        int id = in[i], L = id / NPAT, t = id % NPAT;
        if (s->lforb[L]) continue;
        const int *lp = line_pts + (size_t)L * (Q + 1);
        const int *pp = pat_pos + t * (q + 1);
        int ok = 1;
        for (int j = 0; j <= q; j++) { int P = lp[pp[j]]; if (s->forb[P / 64] >> (P % 64) & 1) { ok = 0; break; } }
        if (ok) out[k++] = id;
    }
    return k;
}

static void record(int size, int ncand) {
    u64 keys[MAXT + 2];
    for (int i = 0; i < size; i++) keys[i] = subkey[blocks[i]];
    qsort(keys, size, sizeof(u64), cmp_u64);
    u64 h = 0x1234567ULL;
    for (int i = 0; i < size; i++) h = splitmix64(h ^ keys[i]);
    nodes[size]++; hsum[size] += h; hxor[size] ^= h;
    if (ncand == 0) { maximal[size]++; msum[size] += h; mxor[size] ^= h; }
    if (size >= collect_size && fcollect) {
        ncollected++;
        for (int i = 0; i < size; i++) {
            int codes[MAXQ];
            for (int j = 0; j <= q; j++) { int P = bpts[i][j]; codes[j] = vec[P][0] * Q * Q + vec[P][1] * Q + vec[P][2]; }
            qsort(codes, q + 1, sizeof(int), cmp_int);
            for (int j = 0; j <= q; j++) fprintf(fcollect, "%d%s", codes[j], j < q ? "," : (i < size - 1 ? ";" : "\n"));
        }
    }
}

/* blocks[0..size-1] valid, cand = all admissible sublines for it */
static void dfs(int size, const int *cand, int ncand, int last) {
    record(size, ncand);
    if (size >= tmax || ncand == 0) return;
    int *next = malloc(sizeof(int) * (ncand > 0 ? ncand : 1));
    for (int i = 0; i < ncand; i++) {
        int id = cand[i];
        if (id <= last) continue;
        push_block(size, id);
        int nn = list_filter(&st[size + 1], cand, ncand, next);
        dfs(size + 1, next, nn, id);
    }
    free(next);
}

int main(int argc, char **argv) {
    if (argc < 8 || (strcmp(argv[5], "reps") && argc < 9)) { fprintf(stderr, "usage: see source\n"); return 2; }
    p = atoi(argv[1]); n = atoi(argv[2]); q = atoi(argv[3]); tmax = atoi(argv[4]);
    Q = 1; for (int i = 0; i < n; i++) Q *= p;
    if (Q != q * q || Q + 1 > 127 || tmax > MAXT) { fprintf(stderr, "bad parameters\n"); return 2; }
    int reps = !strcmp(argv[5], "reps");
    int Wk = 1, wk = 0; const char *repfile = NULL, *outname;
    if (reps) { repfile = argv[6]; outname = argv[7]; collect_size = argc > 8 ? atoi(argv[8]) : q; }
    else { Wk = atoi(argv[6]); wk = atoi(argv[7]); outname = argv[8]; collect_size = argc > 9 ? atoi(argv[9]) : q; }
    clock_t t0 = clock();
    build_field();
    build_geometry();
    double tgeom = (double)(clock() - t0) / CLOCKS_PER_SEC;
    char cname[4096]; snprintf(cname, sizeof cname, "%s.configs.txt", outname);
    fcollect = fopen(cname, "w");
    for (int d = 0; d <= tmax + 1; d++) { st[d].forb = calloc(W64, sizeof(u64)); st[d].lforb = calloc(NP, 1); }

    /* B_1 = {(x:y:0)}: on the line z = 0 (dual vector (0,0,1)) */
    int L1 = code2idx[1];
    int b1 = -1;
    {
        u128 m = 0; const int *lp = line_pts + (size_t)L1 * (Q + 1);
        for (int pos = 0; pos <= Q; pos++) { int P = lp[pos]; if (isFq[vec[P][0]] && isFq[vec[P][1]] && vec[P][2] == 0) m |= (u128)1 << pos; }
        for (int t = 0; t < NPAT; t++) if (pat[t] == m) b1 = L1 * NPAT + t;
        if (b1 < 0) { fprintf(stderr, "B_1 not found among the patterns\n"); return 1; }
    }
    push_block(0, b1);
    int *cand1 = malloc(sizeof(int) * (size_t)NS);
    int n1 = full_filter(&st[1], cand1);
    int *cand2 = malloc(sizeof(int) * (size_t)NS);
    u64 lvl2 = 0;
    if (!reps) {
        if (wk == 0) record(1, n1);
        for (int i = 0; i < n1; i++) {
            if (i % Wk != wk) continue;
            push_block(1, cand1[i]);
            int n2 = full_filter(&st[2], cand2);
            lvl2++;
            dfs(2, cand2, n2, cand1[i]);
        }
    } else {
        /* repfile "-": use the first admissible subline (smallest id) as the single representative; this is
           legitimate only together with a proof that Stab(B_1) is transitive on the admissible sublines. */
        int usefirst = !strcmp(repfile, "-"), done1 = 0;
        FILE *fr = usefirst ? NULL : fopen(repfile, "r"); if (!usefirst && !fr) { perror("reps"); return 1; }
        for (;;) {
            int codes[MAXQ], ok = 1;
            if (usefirst) {
                if (done1) break;
                done1 = 1;
                int pts[MAXQ]; sub_points(cand1[0], pts);
                for (int j = 0; j <= q; j++) codes[j] = vec[pts[j]][0] * Q * Q + vec[pts[j]][1] * Q + vec[pts[j]][2];
            } else
            for (int j = 0; j <= q; j++) if (fscanf(fr, "%d", &codes[j]) != 1) { ok = 0; break; }
            if (!ok) break;
            qsort(codes, q + 1, sizeof(int), cmp_int);
            u64 kk = 0x9E3779B97F4A7C15ULL;
            for (int j = 0; j <= q; j++) kk = splitmix64(kk ^ (u64)codes[j]);
            int L = joinL[(size_t)code2idx[codes[0]] * NP + code2idx[codes[1]]], id = -1;
            for (int t = 0; t < NPAT; t++) if (subkey[L * NPAT + t] == kk) id = L * NPAT + t;
            if (id < 0) { fprintf(stderr, "rep is not a subline\n"); return 1; }
            int found = 0; for (int i = 0; i < n1; i++) if (cand1[i] == id) found = 1;
            if (!found) { fprintf(stderr, "rep not admissible\n"); return 1; }
            u64 before[MAXT + 2]; memcpy(before, nodes, sizeof before);
            push_block(1, id);
            int n2 = full_filter(&st[2], cand2);
            lvl2++;
            dfs(2, cand2, n2, -1);
            printf("rep %llu:", (unsigned long long)lvl2);
            for (int j = 2; j <= tmax; j++) printf(" c%d=%llu", j, (unsigned long long)(nodes[j] - before[j]));
            printf("\n"); fflush(stdout);
        }
        if (fr) fclose(fr);
    }
    fclose(fcollect);
    FILE *fo = fopen(outname, "w");
    fprintf(fo, "{\n \"program\": \"msrdA.c\", \"q\": %d, \"Q\": %d, \"modulus_code\": %d, \"points\": %d, \"sublines\": %d,\n", q, Q, modulus_code, NP, NS);
    fprintf(fo, " \"mode\": \"%s\", \"W\": %d, \"w\": %d, \"tmax\": %d, \"admissible_B2\": %d, \"level2_nodes\": %llu,\n", reps ? "reps" : "full", Wk, wk, tmax, n1, (unsigned long long)lvl2);
#define DUMP(name, arr, fmt) do { fprintf(fo, " \"%s\": {", name); int first = 1; \
    for (int j = 1; j <= tmax; j++) if (nodes[j]) { fprintf(fo, "%s\"%d\": " fmt, first ? "" : ", ", j, (unsigned long long)arr[j]); first = 0; } \
    fprintf(fo, "},\n"); } while (0)
    DUMP("N", nodes, "%llu");
    DUMP("maximal", maximal, "%llu");
    DUMP("hash_sum", hsum, "\"%016llx\"");
    DUMP("hash_xor", hxor, "\"%016llx\"");
    DUMP("maxhash_sum", msum, "\"%016llx\"");
    DUMP("maxhash_xor", mxor, "\"%016llx\"");
    fprintf(fo, " \"full_filters\": %llu, \"list_filters\": %llu, \"collected_size_ge\": %d, \"collected\": %llu,\n",
            (unsigned long long)full_filters, (unsigned long long)list_filters, collect_size, (unsigned long long)ncollected);
    fprintf(fo, " \"geometry_s\": %.2f, \"cpu_s\": %.2f\n}\n", tgeom, (double)(clock() - t0) / CLOCKS_PER_SEC);
    fclose(fo);
    return 0;
}
