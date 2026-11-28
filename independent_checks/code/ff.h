// Minimal finite-field layer: F_Q, Q = p^n, with subfield F_q, q = p^e, e | n, m = n/e.
// Elements are ints in [0,Q) = base-p digit vectors of polynomials mod a primitive polynomial (found by search).
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
static int P, NN, QQ, EE, q_, M_, TH; // TH = (Q-1)/(q-1)
static uint16_t *ADD_;
static int *EXP_, *LOG_, *NEG_;
static int **FR; // FR[i][x] = x^(q^i), i = 0..m-1
static int DIMT[1 << 13]; // DIMT[count of zeros] = F_q-dimension
#define ADD(a, b) ((int)ADD_[(a) * QQ + (b)])
static inline int MUL(int a, int b) { return (a && b) ? EXP_[LOG_[a] + LOG_[b]] : 0; }
static inline int INV(int a) { return EXP_[(QQ - 1 - LOG_[a]) % (QQ - 1)]; }
static inline int DIVV(int a, int b) { return a ? EXP_[LOG_[a] + QQ - 1 - LOG_[b]] : 0; }
static inline int POWE(int a, long long e) {
  if (!a) return e == 0 ? 1 : 0;
  long long r = ((long long)LOG_[a] * (e % (QQ - 1))) % (QQ - 1);
  if (r < 0) r += QQ - 1;
  return EXP_[r];
}
static int ipow(int b, int e) { int r = 1; while (e--) r *= b; return r; }
static int addraw(int a, int b) { int r = 0, w = 1; for (int i = 0; i < NN; i++) { r += ((a % P + b % P) % P) * w; a /= P; b /= P; w *= P; } return r; }
static int smulraw(int a, int s) { int r = 0, w = 1; for (int i = 0; i < NN; i++) { r += ((a % P) * s % P) * w; a /= P; w *= P; } return r; }
static int NORM(int a) { return POWE(a, TH); } // norm F_Q -> F_q (as element of F_Q)
static void ff_init(int p, int n, int e) {
  P = p; NN = n; EE = e; QQ = ipow(p, n); q_ = ipow(p, e); M_ = n / e; TH = (QQ - 1) / (q_ - 1);
  if (n % e) { fprintf(stderr, "e must divide n\n"); exit(1); }
  ADD_ = malloc((size_t)QQ * QQ * sizeof(uint16_t));
  for (int a = 0; a < QQ; a++) for (int b = 0; b < QQ; b++) ADD_[a * QQ + b] = (uint16_t)addraw(a, b);
  EXP_ = malloc(sizeof(int) * 3 * QQ); LOG_ = malloc(sizeof(int) * QQ); NEG_ = malloc(sizeof(int) * QQ);
  for (int a = 0; a < QQ; a++) NEG_[a] = smulraw(a, P - 1);
  int top = QQ / P, found = 0;
  for (int t = 1; t < QQ && !found; t++) { // x^n = -t
    int red = NEG_[t];
    int a = 1, ok = 1;
    for (int i = 1; i <= QQ - 1; i++) {
      int d = a / top; a = (a % top) * P; if (d) a = addraw(a, smulraw(red, d));
      if (a == 1 && i < QQ - 1) { ok = 0; break; }
      if (i == QQ - 1 && a != 1) ok = 0;
    }
    if (!ok) continue;
    found = 1; a = 1;
    for (int i = 0; i < QQ - 1; i++) { EXP_[i] = a; LOG_[a] = i; int d = a / top; a = (a % top) * P; if (d) a = addraw(a, smulraw(red, d)); }
    for (int i = QQ - 1; i < 3 * QQ; i++) EXP_[i] = EXP_[i - (QQ - 1)];
  }
  if (!found) { fprintf(stderr, "no primitive poly\n"); exit(1); }
  LOG_[0] = -1;
  FR = malloc(sizeof(int *) * M_);
  for (int i = 0; i < M_; i++) { FR[i] = malloc(sizeof(int) * QQ); long long ex = 1; for (int j = 0; j < i; j++) ex = (ex * q_) % (QQ - 1); for (int x = 0; x < QQ; x++) FR[i][x] = x ? POWE(x, ex) : 0; }
  for (int i = 0; i < (1 << 13); i++) DIMT[i] = -1;
  { int c = 1; for (int d = 0; c < (1 << 13) && d <= 12; d++) { DIMT[c] = d; if ((long long)c * q_ >= (1 << 13)) break; c *= q_; } }
  // self-test: distributivity and Frobenius additivity on a sample
  for (int a = 1; a < QQ; a += (QQ > 64 ? 7 : 1)) for (int b = 1; b < QQ; b += (QQ > 64 ? 5 : 1)) {
    int c = (a * 31 + b * 17 + 3) % QQ;
    if (MUL(a, ADD(b, c)) != ADD(MUL(a, b), MUL(a, c))) { fprintf(stderr, "field self-test failed\n"); exit(1); }
    if (M_ > 1 && FR[1][ADD(a, b)] != ADD(FR[1][a], FR[1][b])) { fprintf(stderr, "frobenius self-test failed\n"); exit(1); }
  }
}
// value of q-polynomial with coefficients c[0..m-1] at x
static inline int QP(const int *c, int x) { int v = 0; for (int i = 0; i < M_; i++) if (c[i]) v = ADD(v, MUL(c[i], FR[i][x])); return v; }
