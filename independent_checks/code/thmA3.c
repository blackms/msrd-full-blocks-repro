// Exhaustive search in dimension k = 3 over F_Q, Q = q^m: E = <e1,e2>_{F_q} (a block of rank 2 = k-1) together with
// nb blocks of rank m of the form {(f(x), g(x), x)} (forced: a rank-m block meets the weight-2 line <E> trivially).
// MSRD <=> every hyperplane has weight <= 2.  Uses only the definition:
//  (P) hyperplanes through a point of E (q+1 pencils): the q-polys f, g - c f (c in F_q) of the blocks have
//      pairwise disjoint scattered value sets {phi(x)/x};
//  (G) the other hyperplanes h = (1, h2, h3), h2 not in F_q: sum of dim ker (f + h2 g + h3 x) <= 2.
// Usage: thmA3 p n e nb norm   (norm=1: first block normalised to zero x-coefficients in f and g; this is the
// quotient by the Q^2 translations e3 -> e3 + a e1 + b e2, which fix E and act freely).
#include "ff.h"
#define NW 4
typedef struct { uint64_t w[NW]; } mask_t;
static int m, Q; static uint64_t NID;
static int *Sc; static mask_t *Sm; static int nS = 0, capS = 0; static int32_t *idx_of;
static int *RT; // RT[i*TH + j] = x_j^(q^i-1)
static int scattered(const int *c, mask_t *mk) {
  memset(mk, 0, sizeof(*mk));
  for (int j = 0; j < TH; j++) { int u = 0; for (int i = 0; i < m; i++) if (c[i]) u = ADD(u, MUL(c[i], RT[i * TH + j])); uint64_t bit = 1ULL << (u & 63); if (mk->w[u >> 6] & bit) return 0; mk->w[u >> 6] |= bit; }
  return 1;
}
static inline int disj(const mask_t *a, const mask_t *b) { for (int w = 0; w < NW; w++) if (a->w[w] & b->w[w]) return 0; return 1; }
static uint64_t idof(const int *c) { uint64_t r = 0; for (int i = m - 1; i >= 0; i--) r = r * Q + c[i]; return r; }
typedef struct { int32_t f, g; int32_t pm[10]; } blk;
static blk *B; static size_t nB = 0, capB = 0; static size_t *fstart;
static blk *B1; static size_t nB1 = 0, capB1 = 0;
static int NB; static long long npencil = 0, nfull = 0;
static const blk *cur[16];
static int fullcheck(void) {
  static int *vf = NULL, *vg = NULL; if (!vf) { vf = malloc(sizeof(int) * 16 * QQ); vg = malloc(sizeof(int) * 16 * QQ); }
  for (int b = 0; b < NB; b++) for (int x = 0; x < Q; x++) { vf[b * Q + x] = QP(Sc + (size_t)cur[b]->f * m, x); vg[b * Q + x] = QP(Sc + (size_t)cur[b]->g * m, x); }
  for (int h2 = 1; h2 < Q; h2++) { if (FR[1 % m][h2] == h2 && m > 1) continue; // h2 in F_q: pencil hyperplane
    for (int h3 = 0; h3 < Q; h3++) { int tot = 0; for (int b = 0; b < NB; b++) { int z = 0; for (int x = 0; x < Q; x++) if (ADD(ADD(vf[b * Q + x], MUL(h2, vg[b * Q + x])), MUL(h3, x)) == 0) z++; tot += DIMT[z]; } if (tot > 2) return 0; } }
  return 1;
}
static void report(void) {
  nfull++; if (nfull <= 5) { printf("  MSRD system found: "); for (int b = 0; b < NB; b++) { printf("[f=("); for (int i = 0; i < m; i++) printf("%d ", Sc[(size_t)cur[b]->f * m + i]); printf(") g=("); for (int i = 0; i < m; i++) printf("%d ", Sc[(size_t)cur[b]->g * m + i]); printf(")] "); } printf("\n"); }
}
static int compat(const blk *a, const blk *b) { for (int t = 0; t <= q_; t++) if (!disj(&Sm[a->pm[t]], &Sm[b->pm[t]])) return 0; return 1; }
static void extend(int depth, const blk **cand, size_t nc) {
  if (depth == NB) { npencil++; if (fullcheck()) report(); return; }
  const blk **nx = malloc(sizeof(blk *) * (nc + 1));
  for (size_t i = 0; i < nc; i++) { cur[depth] = cand[i]; size_t k = 0; for (size_t j = i + 1; j < nc; j++) if (compat(cand[i], cand[j])) nx[k++] = cand[j]; if (k + depth + 1 >= (size_t)NB) extend(depth + 1, nx, k); }
  free(nx);
}
int main(int argc, char **argv) {
  ff_init(atoi(argv[1]), atoi(argv[2]), atoi(argv[3])); NB = atoi(argv[4]); int norm = atoi(argv[5]);
  m = M_; Q = QQ; if (Q > 64 * NW || q_ + 1 > 10) { fprintf(stderr, "too large\n"); return 1; }
  NID = 1; for (int i = 0; i < m; i++) NID *= Q; if (NID > (1ULL << 26)) { fprintf(stderr, "Q^m too large\n"); return 1; }
  RT = malloc(sizeof(int) * m * TH); for (int i = 0; i < m; i++) for (int j = 0; j < TH; j++) { int x = EXP_[j]; RT[i * TH + j] = DIVV(FR[i][x], x); }
  idx_of = malloc(sizeof(int32_t) * NID); int *c = malloc(sizeof(int) * m);
  for (uint64_t id = 0; id < NID; id++) { uint64_t t = id; for (int i = 0; i < m; i++) { c[i] = (int)(t % Q); t /= Q; } mask_t mk; idx_of[id] = -1; if (!scattered(c, &mk)) continue; if (nS == capS) { capS = capS ? 2 * capS : 4096; Sc = realloc(Sc, sizeof(int) * (size_t)capS * m); Sm = realloc(Sm, sizeof(mask_t) * capS); } memcpy(Sc + (size_t)nS * m, c, sizeof(int) * m); Sm[nS] = mk; idx_of[id] = nS++; }
  printf("(q,m)=(%d,%d) Q=%d, nb=%d full blocks next to a block of rank 2 in dimension 3; scattered q-polys: %d of %llu\n", q_, m, Q, NB, nS, (unsigned long long)NID);
  int Fq[16], nq = 0; for (int x = 0; x < Q; x++) if (FR[1 % m][x] == x || m == 1) Fq[nq++] = x; if (nq != q_) { fprintf(stderr, "subfield error\n"); return 1; }
  // blocks
  fstart = calloc(nS + 1, sizeof(size_t)); int *d = malloc(sizeof(int) * m);
  for (int a = 0; a < nS; a++) { fstart[a] = nB; const int *cf = Sc + (size_t)a * m;
    for (int b = 0; b < nS; b++) { const int *cg = Sc + (size_t)b * m; blk bl; bl.f = a; bl.g = b; bl.pm[0] = a; int ok = 1;
      for (int t = 0; t < q_ && ok; t++) { int cc = NEG_[Fq[t]]; for (int i = 0; i < m; i++) d[i] = ADD(cg[i], MUL(cc, cf[i])); int32_t ix = idx_of[idof(d)]; if (ix < 0) ok = 0; else bl.pm[t + 1] = ix; }
      if (!ok) continue;
      int isnorm = (cf[0] == 0 && cg[0] == 0);
      if (NB >= 2 || !norm) { if (nB == capB) { capB = capB ? 2 * capB : 1 << 16; B = realloc(B, sizeof(blk) * capB); } B[nB++] = bl; }
      if (isnorm) { if (nB1 == capB1) { capB1 = capB1 ? 2 * capB1 : 1 << 12; B1 = realloc(B1, sizeof(blk) * capB1); } B1[nB1++] = bl; }
    } }
  fstart[nS] = nB;
  printf("single blocks passing the pencil conditions: %zu (normalised: %zu)\n", nB, nB1);
  const blk **cand = malloc(sizeof(blk *) * (nB + 1));
  if (norm) {
    for (size_t i = 0; i < nB1; i++) { cur[0] = &B1[i]; size_t k = 0;
      if (NB >= 2) for (int a = 0; a < nS; a++) { if (!disj(&Sm[a], &Sm[B1[i].f])) continue; for (size_t j = fstart[a]; j < fstart[a + 1]; j++) if (compat(&B1[i], &B[j])) cand[k++] = &B[j]; }
      extend(1, cand, k); }
  } else { for (size_t j = 0; j < nB; j++) cand[j] = &B[j]; extend(0, cand, nB); }
  printf("tuples passing all pencil conditions: %lld; MSRD systems (all hyperplanes checked): %lld  [%s first block; other blocks unordered]\n", npencil, nfull, norm ? "normalised" : "unnormalised");
  return 0;
}
