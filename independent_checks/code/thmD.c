// Theorem D(i): profile (m^{q-1},1,1,1) in dimension 3 over F_{q^m}; the three points are e1,e2,e3 (WLOG: they are
// non-collinear and GL(3,Q) is transitive on triangles); a full block is {(f(x),g(x),x)}.
// mode "exh": exhaustive, definition-only.  Pencils through e2 / e1 / e3: the f's (resp. g's, resp. the maps
// (f(x),g(x))) of the q-1 blocks are bijective with pairwise disjoint scattered value sets in F^* (so they form an
// exact cover of F^*); then all hyperplanes with h1 h2 h3 != 0 are checked.  Counts ALL systems with these three points.
// mode "lrs": checks the triply extended LRS system U_n = {(a x^q, a^{1+q} x^{q^2}, x)}, N(a) = n, on all hyperplanes.
#include "ff.h"
#define NW 4
typedef struct { uint64_t m[NW]; uint64_t id; } rec;
static rec *R; static size_t nR = 0, capR = 0;
static int cmpm(const void *a, const void *b) { return memcmp(((const rec *)a)->m, ((const rec *)b)->m, sizeof(uint64_t) * NW); }
static uint64_t (*D)[NW]; static size_t nD; static char *used; static uint64_t FULL[NW];
static int lowbit(const uint64_t *m) { for (int w = 0; w < NW; w++) if (m[w]) return w * 64 + __builtin_ctzll(m[w]); return -1; }
static size_t *bylow_idx, *bylow_off; static size_t stack[64];
static long findmask(const uint64_t *m) { size_t lo = 0, hi = nD; while (lo < hi) { size_t mid = (lo + hi) / 2; int c = memcmp(D[mid], m, sizeof(uint64_t) * NW); if (c == 0) return (long)mid; if (c < 0) lo = mid + 1; else hi = mid; } return -1; }
static void dfs(int depth, uint64_t *cur) {
  int need = q_ - 1;
  if (depth == need - 1) { uint64_t c[NW]; for (int w = 0; w < NW; w++) c[w] = FULL[w] & ~cur[w]; long j = findmask(c); if (j >= 0) { used[j] = 1; for (int d = 0; d < depth; d++) used[stack[d]] = 1; } return; }
  uint64_t unc[NW]; for (int w = 0; w < NW; w++) unc[w] = FULL[w] & ~cur[w]; int b = lowbit(unc);
  for (size_t t = bylow_off[b]; t < bylow_off[b + 1]; t++) { size_t j = bylow_idx[t]; int ok = 1; for (int w = 0; w < NW; w++) if (D[j][w] & cur[w]) { ok = 0; break; } if (!ok) continue; uint64_t nx[NW]; for (int w = 0; w < NW; w++) nx[w] = cur[w] | D[j][w]; stack[depth] = j; dfs(depth + 1, nx); }
}
typedef struct { int f, g; uint64_t mf[NW], mg[NW], mr[NW]; } blk;
static blk *B; static size_t nB = 0; static int *Cc; static int nC = 0; static int m, Q, NB; static const blk *cur[16]; static long long npencil = 0, nfull = 0;
static int dis(const uint64_t *a, const uint64_t *b) { for (int w = 0; w < NW; w++) if (a[w] & b[w]) return 0; return 1; }
static int compat(const blk *a, const blk *b) { return dis(a->mf, b->mf) && dis(a->mg, b->mg) && dis(a->mr, b->mr); }
static int fullcheck(void) {
  static int *vf = NULL, *vg = NULL; if (!vf) { vf = malloc(sizeof(int) * 16 * QQ); vg = malloc(sizeof(int) * 16 * QQ); }
  for (int b = 0; b < NB; b++) for (int x = 0; x < Q; x++) { vf[b * Q + x] = QP(Cc + (size_t)cur[b]->f * m, x); vg[b * Q + x] = QP(Cc + (size_t)cur[b]->g * m, x); }
  for (int h2 = 1; h2 < Q; h2++) for (int h3 = 1; h3 < Q; h3++) { int tot = 0; for (int b = 0; b < NB; b++) { int z = 0; for (int x = 0; x < Q; x++) if (ADD(ADD(vf[b * Q + x], MUL(h2, vg[b * Q + x])), MUL(h3, x)) == 0) z++; tot += DIMT[z]; } if (tot > 2) return 0; }
  return 1;
}
static void extend(int depth, const blk **cand, size_t nc) {
  if (depth == NB) { npencil++; if (fullcheck()) { nfull++; if (nfull <= 2) { printf("  system: "); for (int b = 0; b < NB; b++) { printf("[f=("); for (int i = 0; i < m; i++) printf("%d ", Cc[(size_t)cur[b]->f * m + i]); printf(") g=("); for (int i = 0; i < m; i++) printf("%d ", Cc[(size_t)cur[b]->g * m + i]); printf(")] "); } printf("\n"); } } return; }
  const blk **nx = malloc(sizeof(blk *) * (nc + 1));
  for (size_t i = 0; i < nc; i++) { cur[depth] = cand[i]; size_t k = 0; for (size_t j = i + 1; j < nc; j++) if (compat(cand[i], cand[j])) nx[k++] = cand[j]; if (k + depth + 1 >= (size_t)NB) extend(depth + 1, nx, k); }
  free(nx);
}
int main(int argc, char **argv) {
  ff_init(atoi(argv[2]), atoi(argv[3]), atoi(argv[4])); m = M_; Q = QQ; int th = TH; NB = q_ - 1;
  if (!strcmp(argv[1], "lrs")) {
    if (m < 3) { printf("m<3: construction undefined\n"); return 0; }
    int *vf = malloc(sizeof(int) * NB * Q), *vg = malloc(sizeof(int) * NB * Q); int g0 = EXP_[1];
    for (int n = 0; n < NB; n++) { int a = EXP_[n]; // N(g^n) = N(g)^n runs over F_q^* for n = 0..q-2
      for (int x = 0; x < Q; x++) { vf[n * Q + x] = MUL(a, FR[1][x]); vg[n * Q + x] = MUL(MUL(a, FR[1][a]), FR[2][x]); } }
    (void)g0; int maxw = 0; long long nh = 0, bad = 0;
    for (int h1 = 0; h1 < Q; h1++) for (int h2 = 0; h2 < Q; h2++) for (int h3 = 0; h3 < Q; h3++) {
      // projective normalisation: first non-zero coordinate = 1
      if (h1 > 1) continue; if (h1 == 0 && h2 > 1) continue; if (h1 == 0 && h2 == 0 && h3 != 1) continue;
      nh++; int w = (h1 == 0) + (h2 == 0) + (h3 == 0);
      for (int n = 0; n < NB; n++) { int z = 0; for (int x = 0; x < Q; x++) if (ADD(ADD(MUL(h1, vf[n * Q + x]), MUL(h2, vg[n * Q + x])), MUL(h3, x)) == 0) z++; w += DIMT[z]; }
      if (w > maxw) maxw = w; if (w > 2) bad++; }
    printf("(q,m)=(%d,%d): triply extended LRS, %lld hyperplanes, max weight %d, hyperplanes of weight >2: %lld => %s\n", q_, m, nh, maxw, bad, bad ? "NOT MSRD" : "MSRD");
    return 0;
  }
  int nw = (Q - 1 + 63) / 64; if (nw > NW) { fprintf(stderr, "Q too large\n"); return 1; }
  int **Rt = malloc(sizeof(int *) * m); for (int i = 0; i < m; i++) { Rt[i] = malloc(sizeof(int) * th); for (int j = 0; j < th; j++) { int x = EXP_[j]; Rt[i][j] = DIVV(FR[i][x], x); } }
  uint64_t total = 1; for (int i = 0; i < m; i++) total *= Q; int c[16]; int *part = calloc(th, sizeof(int)); uint64_t nouter = total / Q;
  for (uint64_t o = 0; o < nouter; o++) { uint64_t t = o; for (int i = 0; i < m - 1; i++) { c[i] = (int)(t % Q); t /= Q; }
    for (int j = 0; j < th; j++) { int v = 0; for (int i = 0; i < m - 1; i++) if (c[i]) v = ADD(v, MUL(c[i], Rt[i][j])); part[j] = v; }
    for (int cl = 0; cl < Q; cl++) { uint64_t mk[NW] = {0}; int ok = 1; for (int j = 0; j < th; j++) { int u = ADD(part[j], MUL(cl, Rt[m - 1][j])); if (!u) { ok = 0; break; } int l = LOG_[u]; uint64_t bit = 1ULL << (l & 63); if (mk[l >> 6] & bit) { ok = 0; break; } mk[l >> 6] |= bit; }
      if (!ok) continue; if (nR == capR) { capR = capR ? capR * 2 : 1 << 16; R = realloc(R, capR * sizeof(rec)); } memcpy(R[nR].m, mk, sizeof(mk)); R[nR].id = o + (uint64_t)cl * nouter; nR++; } }
  qsort(R, nR, sizeof(rec), cmpm);
  D = malloc(sizeof(*D) * (nR + 1)); size_t *first = malloc(sizeof(size_t) * (nR + 1)); nD = 0;
  for (size_t i = 0; i < nR; i++) if (i == 0 || memcmp(R[i].m, R[i - 1].m, sizeof(uint64_t) * NW)) { memcpy(D[nD], R[i].m, sizeof(uint64_t) * NW); first[nD++] = i; }
  first[nD] = nR; used = calloc(nD, 1); for (int b = 0; b < Q - 1; b++) FULL[b >> 6] |= 1ULL << (b & 63);
  bylow_off = calloc(Q + 1, sizeof(size_t)); bylow_idx = malloc(sizeof(size_t) * nD);
  { size_t *cnt = calloc(Q + 1, sizeof(size_t)); for (size_t j = 0; j < nD; j++) cnt[lowbit(D[j])]++; for (int b = 0; b < Q; b++) bylow_off[b + 1] = bylow_off[b] + cnt[b]; size_t *pos = malloc(sizeof(size_t) * (Q + 1)); memcpy(pos, bylow_off, sizeof(size_t) * (Q + 1)); for (size_t j = 0; j < nD; j++) bylow_idx[pos[lowbit(D[j])]++] = j; }
  uint64_t z[NW] = {0}; dfs(0, z);
  // candidates
  uint64_t (*Cm)[NW] = malloc(sizeof(*Cm) * nR); Cc = malloc(sizeof(int) * nR * m);
  for (size_t j = 0; j < nD; j++) if (used[j]) for (size_t i = first[j]; i < first[j + 1]; i++) { uint64_t t = R[i].id; for (int k = 0; k < m; k++) { Cc[(size_t)nC * m + k] = (int)(t % Q); t /= Q; } memcpy(Cm[nC], R[i].m, sizeof(uint64_t) * NW); nC++; }
  printf("(q,m)=(%d,%d): q-polys occurring in an exact cover of F^* by %d scattered value sets: %d\n", q_, m, NB, nC);
  B = malloc(sizeof(blk) * (size_t)nC * nC);
  for (int a = 0; a < nC; a++) for (int b = 0; b < nC; b++) { blk bl; bl.f = a; bl.g = b; memcpy(bl.mf, Cm[a], sizeof(bl.mf)); memcpy(bl.mg, Cm[b], sizeof(bl.mg)); memset(bl.mr, 0, sizeof(bl.mr)); int ok = 1;
    for (int j = 0; j < th && ok; j++) { int x = EXP_[j]; int u = DIVV(QP(Cc + (size_t)a * m, x), QP(Cc + (size_t)b * m, x)); int l = LOG_[u]; uint64_t bit = 1ULL << (l & 63); if (bl.mr[l >> 6] & bit) ok = 0; bl.mr[l >> 6] |= bit; }
    if (ok) B[nB++] = bl; }
  printf("blocks (f,g) passing the three pencil conditions individually: %zu\n", nB);
  const blk **cand = malloc(sizeof(blk *) * (nB + 1)); for (size_t i = 0; i < nB; i++) cand[i] = &B[i]; extend(0, cand, nB);
  printf("unordered (q-1)-tuples passing pencils: %lld; MSRD systems with points e1,e2,e3 (all hyperplanes): %lld\nVERDICT: %s\n", npencil, nfull, nfull ? "EXISTS" : "NONE");
  return 0;
}
