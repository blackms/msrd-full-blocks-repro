// Same search as thmA3.c (dimension 3, E = <e1,e2>_{F_q} plus nb blocks {(f(x),g(x),x)} of rank m), restructured
// so that larger (q,m) are reachable.  Still definition-only pruning:
//  - every pencil polynomial (f, g - c f) of every block is scattered and, when nb >= 2, its value set lies in an
//    nb-clique of pairwise disjoint value sets of scattered q-polys (necessary for the hyperplanes through a point of E);
//  - first block normalised by the Q^2 translations (zero x-coefficient in f and g);
//  - final test: all hyperplanes.
#include "ff.h"
#define NW 6
typedef struct { uint64_t w[NW]; } mask_t;
static int m, Q; static uint64_t NID;
static int *Sc; static mask_t *Sm; static int nS = 0, capS = 0; static int32_t *idx_of; static int32_t *cls; // class (distinct mask) of S element
static int *RT;
static int scattered(const int *c, mask_t *mk) {
  memset(mk, 0, sizeof(*mk));
  for (int j = 0; j < TH; j++) { int u = 0; for (int i = 0; i < m; i++) if (c[i]) u = ADD(u, MUL(c[i], RT[i * TH + j])); uint64_t bit = 1ULL << (u & 63); if (mk->w[u >> 6] & bit) return 0; mk->w[u >> 6] |= bit; }
  return 1;
}
static inline int disj(const mask_t *a, const mask_t *b) { for (int w = 0; w < NW; w++) if (a->w[w] & b->w[w]) return 0; return 1; }
static uint64_t idof(const int *c) { uint64_t r = 0; for (int i = m - 1; i >= 0; i--) r = r * Q + c[i]; return r; }
typedef struct { int32_t f, g; int32_t pm[10]; } blk;
static int NB; static long long npencil = 0, nfull = 0, nB1 = 0, nquick = 0;
static const blk *cur[16];
static int fullcheck(void) {
  static int *vf = NULL, *vg = NULL; if (!vf) { vf = malloc(sizeof(int) * 16 * QQ); vg = malloc(sizeof(int) * 16 * QQ); }
  for (int b = 0; b < NB; b++) for (int x = 0; x < Q; x++) { vf[b * Q + x] = QP(Sc + (size_t)cur[b]->f * m, x); vg[b * Q + x] = QP(Sc + (size_t)cur[b]->g * m, x); }
  // accelerator (does not affect exhaustiveness: it only rejects when an explicit hyperplane of weight > 2 is exhibited):
  // look for (h2,h3) with f + h2 g + h3 x vanishing at x=1 and x=g0, then count its zeros.
  for (int b = 0; b < NB; b++) { int x1 = 1, x2 = EXP_[1]; int f1 = vf[b * Q + x1], g1 = vg[b * Q + x1], f2 = vf[b * Q + x2], g2 = vg[b * Q + x2];
    int det = ADD(MUL(g1, x2), NEG_[MUL(g2, x1)]); if (!det) continue;
    int h2 = DIVV(ADD(NEG_[MUL(f1, x2)], MUL(f2, x1)), det), h3 = DIVV(ADD(NEG_[MUL(g1, f2)], MUL(g2, f1)), det);
    if (!h2 || FR[1 % m][h2] == h2) continue; int tot = 0; for (int bb = 0; bb < NB; bb++) { int z = 0; for (int x = 0; x < Q; x++) if (ADD(ADD(vf[bb * Q + x], MUL(h2, vg[bb * Q + x])), MUL(h3, x)) == 0) z++; tot += DIMT[z]; } if (tot > 2) { nquick++; return 0; } }
  for (int h2 = 1; h2 < Q; h2++) { if (FR[1 % m][h2] == h2 && m > 1) continue;
    for (int h3 = 0; h3 < Q; h3++) { int tot = 0; for (int b = 0; b < NB; b++) { int z = 0; for (int x = 0; x < Q; x++) if (ADD(ADD(vf[b * Q + x], MUL(h2, vg[b * Q + x])), MUL(h3, x)) == 0) z++; tot += DIMT[z]; } if (tot > 2) return 0; } }
  return 1;
}
static void report(void) { nfull++; if (nfull <= 3) { printf("  MSRD system found: "); for (int b = 0; b < NB; b++) { printf("[f=("); for (int i = 0; i < m; i++) printf("%d ", Sc[(size_t)cur[b]->f * m + i]); printf(") g=("); for (int i = 0; i < m; i++) printf("%d ", Sc[(size_t)cur[b]->g * m + i]); printf(")] "); } printf("\n"); } }
static long long nB1rej = 0;
// exact test on ONE block: is there a hyperplane h = (1,h2,h3), h2 not in F_q, with dim ker(f + h2 g + h3 x) > 2 ?
static int single_violation(const blk *b) {
  static int *vf = NULL, *vg = NULL; if (!vf) { vf = malloc(sizeof(int) * QQ); vg = malloc(sizeof(int) * QQ); }
  for (int x = 0; x < Q; x++) { vf[x] = QP(Sc + (size_t)b->f * m, x); vg[x] = QP(Sc + (size_t)b->g * m, x); }
  for (int h2 = 1; h2 < Q; h2++) { if (FR[1 % m][h2] == h2) continue; for (int h3 = 0; h3 < Q; h3++) { int z = 0; for (int x = 0; x < Q; x++) if (ADD(ADD(vf[x], MUL(h2, vg[x])), MUL(h3, x)) == 0) z++; if (DIMT[z] > 2) return 1; } }
  return 0;
}
static int compat(const blk *a, const blk *b) { for (int t = 0; t <= q_; t++) if (!disj(&Sm[a->pm[t]], &Sm[b->pm[t]])) return 0; return 1; }
static void extend(int depth, const blk **cand, size_t nc) {
  if (depth == NB) { npencil++; if (fullcheck()) report(); return; }
  const blk **nx = malloc(sizeof(blk *) * (nc + 1));
  for (size_t i = 0; i < nc; i++) { cur[depth] = cand[i]; size_t k = 0; for (size_t j = i + 1; j < nc; j++) if (compat(cand[i], cand[j])) nx[k++] = cand[j]; if (k + depth + 1 >= (size_t)NB) extend(depth + 1, nx, k); }
  free(nx);
}
// distinct masks
static mask_t *D; static int nD; static int **adj, *nadj; static char *keep;
static int cmpmask(const void *a, const void *b) { return memcmp(a, b, sizeof(mask_t)); }
static int clique(int depth, int *cand, int nc) { // is there a clique of size NB - depth inside cand (pairwise disjoint)?
  if (depth == NB) return 1; if (nc < NB - depth) return 0;
  int *nx = malloc(sizeof(int) * (nc + 1)); int res = 0;
  for (int i = 0; i < nc && !res; i++) { int k = 0; for (int j = i + 1; j < nc; j++) if (disj(&D[cand[i]], &D[cand[j]])) nx[k++] = cand[j]; res = clique(depth + 1, nx, k); }
  free(nx); return res;
}
static int Fq[16];
static int mkblk(int a, int b, blk *bl) { const int *cf = Sc + (size_t)a * m, *cg = Sc + (size_t)b * m; int d[16]; bl->f = a; bl->g = b; bl->pm[0] = a;
  for (int t = 0; t < q_; t++) { int cc = NEG_[Fq[t]]; for (int i = 0; i < m; i++) d[i] = ADD(cg[i], MUL(cc, cf[i])); int32_t ix = idx_of[idof(d)]; if (ix < 0) return 0; bl->pm[t + 1] = ix; } return 1; }
int main(int argc, char **argv) {
  ff_init(atoi(argv[1]), atoi(argv[2]), atoi(argv[3])); NB = atoi(argv[4]);
  m = M_; Q = QQ; if (Q > 64 * NW || q_ + 1 > 10) { fprintf(stderr, "too large\n"); return 1; }
  NID = 1; for (int i = 0; i < m; i++) NID *= Q; if (NID > (1ULL << 26)) { fprintf(stderr, "Q^m too large\n"); return 1; }
  RT = malloc(sizeof(int) * m * TH); for (int i = 0; i < m; i++) for (int j = 0; j < TH; j++) { int x = EXP_[j]; RT[i * TH + j] = DIVV(FR[i][x], x); }
  { int nq = 0; for (int x = 0; x < Q; x++) if (FR[1 % m][x] == x) Fq[nq++] = x; if (nq != q_) { fprintf(stderr, "subfield error\n"); return 1; } }
  idx_of = malloc(sizeof(int32_t) * NID); int c[16];
  for (uint64_t id = 0; id < NID; id++) { uint64_t t = id; for (int i = 0; i < m; i++) { c[i] = (int)(t % Q); t /= Q; } mask_t mk; idx_of[id] = -1; if (!scattered(c, &mk)) continue; if (nS == capS) { capS = capS ? 2 * capS : 4096; Sc = realloc(Sc, sizeof(int) * (size_t)capS * m); Sm = realloc(Sm, sizeof(mask_t) * capS); } memcpy(Sc + (size_t)nS * m, c, sizeof(int) * m); Sm[nS] = mk; idx_of[id] = nS++; }
  printf("(q,m)=(%d,%d) Q=%d, nb=%d blocks of rank m next to a block of rank 2, dimension 3; scattered q-polys: %d of %llu\n", q_, m, Q, NB, nS, (unsigned long long)NID);
  // distinct masks
  D = malloc(sizeof(mask_t) * nS); memcpy(D, Sm, sizeof(mask_t) * nS); qsort(D, nS, sizeof(mask_t), cmpmask); nD = 0; for (int i = 0; i < nS; i++) if (i == 0 || memcmp(&D[i], &D[nD - 1], sizeof(mask_t))) D[nD++] = D[i];
  keep = malloc(nD); memset(keep, 1, nD);
  if (NB >= 2) { adj = malloc(sizeof(int *) * nD); nadj = calloc(nD, sizeof(int)); int *tmp = malloc(sizeof(int) * nD);
    for (int i = 0; i < nD; i++) { int k = 0; for (int j = 0; j < nD; j++) if (j != i && disj(&D[i], &D[j])) tmp[k++] = j; nadj[i] = k; adj[i] = malloc(sizeof(int) * (k + 1)); memcpy(adj[i], tmp, sizeof(int) * k); }
    int nk = 0; for (int i = 0; i < nD; i++) { keep[i] = (char)clique(1, adj[i], nadj[i]); nk += keep[i]; }
    printf("distinct value sets: %d; lying in a %d-clique of pairwise disjoint value sets: %d\n", nD, NB, nk); }
  // restrict S
  int nP = 0; for (int i = 0; i < nS; i++) { mask_t *p = bsearch(&Sm[i], D, nD, sizeof(mask_t), cmpmask); int cl = (int)(p - D); uint64_t id = idof(Sc + (size_t)i * m); if (!keep[cl]) { idx_of[id] = -1; continue; } memmove(Sc + (size_t)nP * m, Sc + (size_t)i * m, sizeof(int) * m); Sm[nP] = Sm[i]; idx_of[id] = nP++; }
  nS = nP; printf("q-polys kept: %d\n", nS);
  // disjointness lists
  int **dj = malloc(sizeof(int *) * nS), *ndj = calloc(nS, sizeof(int));
  if (NB >= 2) { if ((long long)nS * nS > 4000000000LL) { fprintf(stderr, "kept set too large\n"); return 1; } int *tmp = malloc(sizeof(int) * nS); for (int i = 0; i < nS; i++) { int k = 0; for (int j = 0; j < nS; j++) if (disj(&Sm[i], &Sm[j])) tmp[k++] = j; ndj[i] = k; dj[i] = malloc(sizeof(int) * (k + 1)); memcpy(dj[i], tmp, sizeof(int) * k); } }
  size_t capC = 1 << 16; blk *C = malloc(sizeof(blk) * capC); const blk **cp = NULL; size_t capcp = 0;
  for (int a = 0; a < nS; a++) { if (Sc[(size_t)a * m] != 0) continue;
    for (int b = 0; b < nS; b++) { if (Sc[(size_t)b * m] != 0) continue; blk b1; if (!mkblk(a, b, &b1)) continue; nB1++; cur[0] = &b1; if (single_violation(&b1)) { nB1rej++; continue; }
      if (NB == 1) { extend(1, NULL, 0); continue; }
      size_t nc = 0;
      for (int i = 0; i < ndj[a]; i++) for (int j = 0; j < ndj[b]; j++) { blk b2; if (!mkblk(dj[a][i], dj[b][j], &b2)) continue; if (!compat(&b1, &b2)) continue; if (nc == capC) { capC *= 2; C = realloc(C, sizeof(blk) * capC); } C[nc++] = b2; }
      if (nc > capcp) { capcp = nc * 2; cp = realloc(cp, sizeof(blk *) * capcp); } for (size_t i = 0; i < nc; i++) cp[i] = &C[i];
      extend(1, cp, nc); } }
  printf("normalised first blocks: %lld; tuples passing all pencil conditions: %lld; MSRD systems (all hyperplanes checked): %lld\n", nB1, npencil, nfull);
  printf("normalised first blocks that alone already have a hyperplane of weight > 2 (exact scan): %lld of %lld\n", nB1rej, nB1);
  printf("rejected by an exhibited hyperplane containing a block: %lld of %lld\n", nquick, npencil);
  printf("VERDICT: %s\n", nfull ? "SYSTEMS EXIST" : "NO SYSTEM");
  return 0;
}
