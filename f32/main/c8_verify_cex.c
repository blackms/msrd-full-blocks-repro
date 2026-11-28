/* C8: independent verification (C, from the definition, no shared code with the Python scripts) of the systems
   U_1 = {(x^{2^{h_1}}, ..., x^{2^{h_k}}) : x in F_32} (rank 5 over F_2),  U_{1+i} = <e_i>, i in P  (rank 1),
   over F_32 = F_2[z]/(z^5+z^2+1), in dimension k.  For every non-zero lambda in F_32^k (all vectors, not only projective
   representatives) the weight is  dim_{F_2} ker( x -> sum_i lambda_i x^{2^{h_i}} ) + #{i in P : lambda_i = 0}.
   MSRD  <=>  max weight <= k-1  (and the system spans: the kernel count never equals N).
   Prints the weight histogram over hyperplanes (projective count = count / 31). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static int mul(int a, int b) { int r = 0; while (b) { if (b & 1) r ^= a; b >>= 1; a <<= 1; if (a & 32) a ^= 37; } return r; }
static int frob(int a, int h) { while (h--) a = mul(a, a); return a; }
static int rank5(int *v) { /* rank over F_2 of five 5-bit vectors */
  int r = 0, w[5]; memcpy(w, v, sizeof w);
  for (int bit = 0; bit < 5; bit++) { int p = -1; for (int i = r; i < 5; i++) if (w[i] >> bit & 1) { p = i; break; }
    if (p < 0) continue; int t = w[p]; w[p] = w[r]; w[r] = t;
    for (int i = 0; i < 5; i++) if (i != r && (w[i] >> bit & 1)) w[i] ^= w[r]; r++; }
  return r; }
int main(int argc, char **argv) {
  /* packaging change: argument check and usage message (the stored version read argv[1] unconditionally) */
  if (argc < 2 || atoi(argv[1]) < 1 || atoi(argv[1]) > 8 || argc < 2 + atoi(argv[1]) || argc > 2 + atoi(argv[1]) + 8) {
    fprintf(stderr, "usage: %s k h_1 ... h_k [P_1 ... P_e]\n"
                    "  k        dimension, 1 <= k <= 8 (32^k vectors are enumerated)\n"
                    "  h_i      exponents: the full block is {(x^(2^h_1), ..., x^(2^h_k)) : x in F_32}\n"
                    "  P_j      coordinates (0-based, < k, at most 8) carrying a rank-1 block <e_(P_j)>\n"
                    "example (the [(5,1,1,1,1),4,6] code): %s 4 0 1 2 3 0 1 2 3\n", argv[0], argv[0]);
    return 2; }
  int k = atoi(argv[1]); int h[8], npts = argc - 2 - k; int P[8];
  for (int i = 0; i < k; i++) h[i] = atoi(argv[2 + i]);
  for (int i = 0; i < npts; i++) P[i] = atoi(argv[2 + k + i]);
  int basis[5] = {1, 2, 4, 8, 16}; int col[5][8];
  for (int b = 0; b < 5; b++) for (int i = 0; i < k; i++) col[b][i] = frob(basis[b], h[i]);
  long hist[16] = {0}; long total = 1; for (int i = 0; i < k; i++) total *= 32;
  int maxw = 0;
  for (long idx = 1; idx < total; idx++) { int lam[8]; long t = idx; for (int i = 0; i < k; i++) { lam[i] = t & 31; t >>= 5; }
    int v[5]; for (int b = 0; b < 5; b++) { int s = 0; for (int i = 0; i < k; i++) s ^= mul(lam[i], col[b][i]); v[b] = s; }
    int w = 5 - rank5(v); for (int i = 0; i < npts; i++) if (lam[P[i]] == 0) w++;
    hist[w]++; if (w > maxw) maxw = w; }
  int N = 5 + npts; long M = 31 + npts;
  printf("k=%d exponents:", k); for (int i = 0; i < k; i++) printf(" %d", h[i]); printf("  points at coords:"); for (int i = 0; i < npts; i++) printf(" %d", P[i]);
  printf("\n  profile (5,1^%d) N=%d kappa=%d  max hyperplane weight=%d  => MSRD: %s   M=%ld  Q+1=33\n", npts, N, k < N - k ? k : N - k, maxw, (maxw <= k - 1) ? "YES" : "NO", M);
  printf("  hyperplane weight histogram (projective):"); for (int w = 0; w <= maxw; w++) printf(" w%d:%ld", w, hist[w] / 31); printf("\n");
  return 0; }
