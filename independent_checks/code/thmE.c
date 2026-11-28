// Theorem E from the definition: G_k = ({(x, x^q, ..., x^{q^{k-1}})}, <e_1>,...,<e_k>) over F_{q^5} (or F_{q^m}).
// For every non-zero h in F^k (up to scalar): weight = #{i : h_i = 0} + dim_{F_q} ker(sum h_i x^{q^i}); MSRD <=> max <= k-1.
// Also (wd mode) the sum-rank weight distribution of the code with system G_k: codeword of h has weight
// (m - dim ker L_h) + #{i : h_i != 0}.
// Usage: thmE p n e k [wd]
#include "ff.h"
int main(int argc, char **argv) {
  ff_init(atoi(argv[1]), atoi(argv[2]), atoi(argv[3])); int k = atoi(argv[4]); int Q = QQ, m = M_; int wd = argc > 5;
  if (k > m) { printf("k>m\n"); return 1; }
  int h[8]; uint64_t tot = 1; for (int i = 0; i < k; i++) tot *= Q; int maxw = 0; long long nh = 0, bad = 0; long long dist[64] = {0}; long long wpat[64] = {0};
  int *acc = malloc(sizeof(int) * Q * (k + 1));
  // odometer with incremental value tables: level i table = sum_{j>=i} h_j x^{q^j}
  for (uint64_t t = 1; t < tot; t++) { uint64_t u = t; int lead = -1; for (int i = 0; i < k; i++) { h[i] = (int)(u % Q); u /= Q; if (h[i] && lead < 0) lead = i; }
    if (!wd && h[lead] != 1) continue; // projective representative
    int zc = 0; for (int i = 0; i < k; i++) zc += (h[i] == 0);
    int z = 0; for (int x = 0; x < Q; x++) { int s = 0; for (int i = 0; i < k; i++) if (h[i]) s = ADD(s, MUL(h[i], FR[i][x])); if (!s) z++; }
    int kd = DIMT[z]; int w = zc + kd; nh++; if (w > maxw) maxw = w; if (w > k - 1) bad++;
    if (wd) dist[(m - kd) + (k - zc)]++; }
  printf("(q,m)=(%d,%d) k=%d: %lld %s, max hyperplane weight %d (k-1=%d), violating: %lld => %s\n", q_, m, k, nh, wd ? "non-zero h" : "hyperplanes", maxw, k - 1, bad, bad ? "NOT MSRD" : "MSRD");
  if (wd) { printf("  sum-rank weight distribution (profile (m,1^k), N=%d): ", m + k); for (int w = 0; w < 64; w++) if (dist[w]) printf("%d: %lld  ", w, dist[w]); printf("\n"); }
  (void)wpat; (void)acc; return 0;
}
