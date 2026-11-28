// q = 2, any dimension k: E = <e_1..e_{k-1}>_{F_2} (block of rank k-1) plus ONE block of rank m,
// necessarily {(f_1(x),...,f_{k-1}(x),x)}; first normalised by translations (zero x-coefficients).
// Definition-only: (P) every non-zero F_2-combination of the f_i has f(x)/x injective on F^* (hyperplanes through a
// hyperplane of E); (G) all hyperplanes h: (k-1) - rank_{F_2}(h_1..h_{k-1}) + dim ker(sum h_i f_i + h_k x) <= k-1.
// Usage: thmAq2 m k
#include "ff.h"
static int m, Q, K; static uint64_t *F1; static size_t nF1 = 0, capF1 = 0; static int *F1c;
static int cmpu(const void *a, const void *b) { uint64_t x = *(const uint64_t *)a, y = *(const uint64_t *)b; return x < y ? -1 : x > y; }
static int inF1(uint64_t id) { return bsearch(&id, F1, nF1, sizeof(uint64_t), cmpu) != NULL; }
static int rank2(const int *h, int n) { int v[16], r = 0; for (int i = 0; i < n; i++) v[i] = h[i]; for (int bit = NN - 1; bit >= 0; bit--) { int piv = -1; for (int i = r; i < n; i++) if (v[i] >> bit & 1) { piv = i; break; } if (piv < 0) continue; int t = v[piv]; v[piv] = v[r]; v[r] = t; for (int i = 0; i < n; i++) if (i != r && (v[i] >> bit & 1)) v[i] ^= v[r]; r++; } return r; }
static uint64_t tup[16]; static int *val[16]; static long long ntup = 0, nmsrd = 0;
static void dec(uint64_t id, int *c) { for (int i = 0; i < m; i++) { c[i] = (int)(id % Q); id /= Q; } }
static int fullcheck(void) {
  int c[16]; for (int i = 0; i < K - 1; i++) { dec(tup[i], c); for (int x = 0; x < Q; x++) val[i][x] = QP(c, x); }
  int h[16]; uint64_t tot = 1; for (int i = 0; i < K; i++) tot *= Q;
  static int *acc = NULL; if (!acc) acc = malloc(sizeof(int) * Q);
  for (uint64_t t = 1; t < tot; t++) { uint64_t u = t; for (int i = 0; i < K; i++) { h[i] = (int)(u % Q); u /= Q; }
    int wE = (K - 1) - rank2(h, K - 1); int z = 0;
    for (int x = 0; x < Q; x++) { int s = MUL(h[K - 1], x); for (int i = 0; i < K - 1; i++) if (h[i]) s ^= MUL(h[i], val[i][x]); if (!s) z++; }
    if (wE + DIMT[z] > K - 1) return 0; }
  return 1;
}
static void dfs(int depth, size_t start) {
  if (depth == K - 1) { ntup++; if (fullcheck()) { nmsrd++; if (nmsrd <= 3) { printf("  MSRD: "); for (int i = 0; i < K - 1; i++) printf("%llu ", (unsigned long long)tup[i]); printf("\n"); } } return; }
  for (size_t i = start; i < nF1; i++) { // all combos of new with the span of previous must be in F1 (ids are XOR-linear for p=2)
    int ok = 1; for (int s = 1; s < (1 << depth) && ok; s++) { uint64_t id = F1[i]; for (int j = 0; j < depth; j++) if (s >> j & 1) id ^= tup[j]; if (!inF1(id)) ok = 0; }
    if (!ok) continue; tup[depth] = F1[i]; dfs(depth + 1, i + 1); }
}
int main(int argc, char **argv) {
  m = atoi(argv[1]); K = atoi(argv[2]); ff_init(2, m, 1); Q = QQ; int th = Q - 1;
  int **Rt = malloc(sizeof(int *) * m); for (int i = 0; i < m; i++) { Rt[i] = malloc(sizeof(int) * th); for (int j = 0; j < th; j++) { int x = EXP_[j]; Rt[i][j] = DIVV(FR[i][x], x); } }
  uint64_t nouter = 1; for (int i = 1; i < m - 1; i++) nouter *= Q; int c[16]; int *part = malloc(sizeof(int) * th); uint64_t seen[2];
  uint64_t Qpow[16]; Qpow[0] = 1; for (int i = 1; i < 16; i++) Qpow[i] = Qpow[i - 1] * Q;
  for (uint64_t o = 0; o < nouter; o++) { uint64_t t = o; c[0] = 0; for (int i = 1; i < m - 1; i++) { c[i] = (int)(t % Q); t /= Q; }
    for (int j = 0; j < th; j++) { int v = 0; for (int i = 1; i < m - 1; i++) if (c[i]) v ^= MUL(c[i], Rt[i][j]); part[j] = v; }
    for (int cl = 0; cl < Q; cl++) { seen[0] = seen[1] = 0; int ok = 1; for (int j = 0; j < th; j++) { int u = part[j] ^ MUL(cl, Rt[m - 1][j]); uint64_t bit = 1ULL << (u & 63); if (seen[u >> 6] & bit) { ok = 0; break; } seen[u >> 6] |= bit; }
      if (!ok) continue; if (nF1 == capF1) { capF1 = capF1 ? 2 * capF1 : 1024; F1 = realloc(F1, sizeof(uint64_t) * capF1); } uint64_t id = 0; c[m - 1] = cl; for (int i = m - 1; i >= 0; i--) id = id * Q + c[i]; F1[nF1++] = id; } }
  qsort(F1, nF1, sizeof(uint64_t), cmpu);
  // ids are base-Q digit strings with Q a power of 2 => XOR of ids = coefficientwise sum. 
  int nmono = 0; for (size_t i = 0; i < nF1; i++) { dec(F1[i], c); int nz = 0; for (int j = 0; j < m; j++) nz += c[j] != 0; nmono += nz == 1; }
  printf("q=2 m=%d k=%d: normalised q-polys with f(x)/x injective on F^*: %zu (monomials: %d)\n", m, K, nF1, nmono);
  for (int i = 0; i < K; i++) val[i] = malloc(sizeof(int) * Q);
  dfs(0, 0);
  printf("tuples (f_1<...<f_%d) passing (P): %lld; MSRD after checking all hyperplanes: %lld\nVERDICT: %s\n", K - 1, ntup, nmsrd, nmsrd ? "SYSTEMS EXIST" : "NO SYSTEM");
  return 0;
}
