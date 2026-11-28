// Lemma-free exhaustive test of Lemma L at (q,m): enumerate ALL q-polynomials f over F_Q, keep those with
// |{f(x)/x}| = theta and 0 not a value; find all exact covers of F^* by q-1 such point sets; report whether every
// f occurring in a cover is a monomial delta*x^(q^s) with gcd(s,m)=1, and whether the sets are the norm classes.
#include "ff.h"
#define NW 4
typedef struct { uint64_t m[NW]; uint64_t id; } rec;
static rec *R; static size_t nR = 0, capR = 0;
static int nw;
static int cmpm(const void *a, const void *b) { return memcmp(((const rec *)a)->m, ((const rec *)b)->m, sizeof(uint64_t) * NW); }
static int gcd(int a, int b) { return b ? gcd(b, a % b) : a; }
static uint64_t (*D)[NW]; static size_t nD; static char *used; static size_t *lowstart; // distinct masks sorted by lowest bit
static uint64_t FULL[NW];
static int lowbit(const uint64_t *m) { for (int w = 0; w < NW; w++) if (m[w]) return w * 64 + __builtin_ctzll(m[w]); return -1; }
static size_t *bylow_idx, *bylow_off; // lists of mask indices by lowest bit
static long long ncovers = 0;
static size_t stack[64];
static long findmask(const uint64_t *m) { size_t lo = 0, hi = nD; while (lo < hi) { size_t mid = (lo + hi) / 2; int c = memcmp(D[mid], m, sizeof(uint64_t) * NW); if (c == 0) return (long)mid; if (c < 0) lo = mid + 1; else hi = mid; } return -1; }
static void dfs(int depth, uint64_t *cur) {
  int need = q_ - 1;
  if (depth == need - 1) { uint64_t c[NW]; for (int w = 0; w < NW; w++) c[w] = FULL[w] & ~cur[w]; long j = findmask(c); if (j >= 0) { ncovers++; used[j] = 1; for (int d = 0; d < depth; d++) used[stack[d]] = 1; } return; }
  uint64_t unc[NW]; for (int w = 0; w < NW; w++) unc[w] = FULL[w] & ~cur[w];
  int b = lowbit(unc);
  for (size_t t = bylow_off[b]; t < bylow_off[b + 1]; t++) { size_t j = bylow_idx[t]; int ok = 1; for (int w = 0; w < NW; w++) if (D[j][w] & cur[w]) { ok = 0; break; } if (!ok) continue; uint64_t nx[NW]; for (int w = 0; w < NW; w++) nx[w] = cur[w] | D[j][w]; stack[depth] = j; dfs(depth + 1, nx); }
}
int main(int argc, char **argv) {
  ff_init(atoi(argv[1]), atoi(argv[2]), atoi(argv[3]));
  int m = M_, Q = QQ, th = TH; nw = (Q - 1 + 63) / 64; if (nw > NW) { fprintf(stderr, "Q too large\n"); return 1; }
  // ratio tables on representatives x_j = g^j, j < theta: Rt[i][j] = x_j^(q^i - 1)
  int **Rt = malloc(sizeof(int *) * m);
  for (int i = 0; i < m; i++) { Rt[i] = malloc(sizeof(int) * th); for (int j = 0; j < th; j++) { int x = EXP_[j]; Rt[i][j] = DIVV(FR[i][x], x); } }
  // enumerate all coefficient vectors
  uint64_t total = 1; for (int i = 0; i < m; i++) total *= Q;
  int *c = calloc(m, sizeof(int)); int **part = malloc(sizeof(int *) * (m + 1)); for (int i = 0; i <= m; i++) part[i] = calloc(th, sizeof(int));
  // iterative odometer over c[0..m-2], inner loop over c[m-1]
  uint64_t nouter = total / Q;
  for (uint64_t o = 0; o < nouter; o++) {
    uint64_t t = o; for (int i = 0; i < m - 1; i++) { c[i] = (int)(t % Q); t /= Q; }
    for (int j = 0; j < th; j++) { int v = 0; for (int i = 0; i < m - 1; i++) if (c[i]) v = ADD(v, MUL(c[i], Rt[i][j])); part[0][j] = v; }
    for (int cl = 0; cl < Q; cl++) {
      uint64_t mk[NW] = {0, 0, 0, 0}; int ok = 1;
      for (int j = 0; j < th; j++) { int u = ADD(part[0][j], MUL(cl, Rt[m - 1][j])); if (!u) { ok = 0; break; } int l = LOG_[u]; uint64_t bit = 1ULL << (l & 63); if (mk[l >> 6] & bit) { ok = 0; break; } mk[l >> 6] |= bit; }
      if (!ok) continue;
      if (nR == capR) { capR = capR ? capR * 2 : 1 << 16; R = realloc(R, capR * sizeof(rec)); }
      memcpy(R[nR].m, mk, sizeof(mk)); R[nR].id = o + (uint64_t)cl * nouter; nR++;
    }
  }
  printf("(q,m)=(%d,%d) Q=%d theta=%d: q-polynomials enumerated %llu; bijective with theta distinct values f(x)/x: %zu\n", q_, m, Q, th, (unsigned long long)total, nR);
  qsort(R, nR, sizeof(rec), cmpm);
  D = malloc(sizeof(*D) * (nR + 1)); size_t *first = malloc(sizeof(size_t) * (nR + 1)); nD = 0;
  for (size_t i = 0; i < nR; i++) if (i == 0 || memcmp(R[i].m, R[i - 1].m, sizeof(uint64_t) * NW)) { memcpy(D[nD], R[i].m, sizeof(uint64_t) * NW); first[nD++] = i; }
  first[nD] = nR; used = calloc(nD, 1);
  for (int w = 0; w < NW; w++) FULL[w] = 0; for (int b = 0; b < Q - 1; b++) FULL[b >> 6] |= 1ULL << (b & 63);
  bylow_off = calloc(Q + 1, sizeof(size_t)); bylow_idx = malloc(sizeof(size_t) * nD);
  { size_t *cnt = calloc(Q + 1, sizeof(size_t)); for (size_t j = 0; j < nD; j++) cnt[lowbit(D[j])]++; for (int b = 0; b < Q; b++) bylow_off[b + 1] = bylow_off[b] + cnt[b]; size_t *pos = malloc(sizeof(size_t) * (Q + 1)); memcpy(pos, bylow_off, sizeof(size_t) * (Q + 1)); for (size_t j = 0; j < nD; j++) bylow_idx[pos[lowbit(D[j])]++] = j; }
  printf("distinct point sets: %zu\n", nD);
  uint64_t z[NW] = {0, 0, 0, 0}; dfs(0, z);
  // analyse used masks
  size_t nused = 0, nf = 0, nmono = 0, nnorm = 0;
  for (size_t j = 0; j < nD; j++) if (used[j]) {
    nused++;
    // is the point set a norm class? logs l with l mod (q-1) constant
    int cls = -1, isn = 1; for (int b = 0; b < Q - 1; b++) if (D[j][b >> 6] >> (b & 63) & 1) { if (cls < 0) cls = b % (q_ - 1); else if (b % (q_ - 1) != cls) isn = 0; }
    nnorm += isn;
    for (size_t i = first[j]; i < first[j + 1]; i++) { nf++; uint64_t t = R[i].id; int nz = 0, s = -1; for (int k = 0; k < m; k++) { if (t % Q) { nz++; s = k; } t /= Q; } if (nz == 1 && gcd(s, m) == 1) nmono++; }
  }
  printf("exact covers of F^* by %d sets (unordered): %lld; point sets used: %zu (norm classes among them: %zu); f in covers: %zu; monomials delta*x^(q^s), gcd(s,m)=1 among them: %zu; expected (Q-1)*phi(m)\n", q_ - 1, ncovers, nused, nnorm, nf, nmono);
  printf("VERDICT: %s\n", (nf == nmono && nused == nnorm && nused == (size_t)(q_ - 1)) ? "LEMMA L HOLDS at this (q,m)" : "*** DEVIATION ***");
  return 0;
}
