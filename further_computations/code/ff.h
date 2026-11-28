/* ff.h -- exact arithmetic in F_Q, Q = q^m, q = p^e, log-domain representation.
 * Elements: logs 0..Q-2 w.r.t. a primitive element w; zero = Z0 = Q-1.
 * Tables: zech[i] = log(1 + w^i).  Digit representation (base p, polynomial basis in w)
 * is available through dexp[] / dlog[] for building F_q-coordinates.
 */
#ifndef FF_H
#define FF_H
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

typedef int32_t fe;                 /* field element (log form) */
static int FP, FE_, FM, FR;         /* p, e, m, r = e*m */
static int64_t FQ, Fq, FQ1;         /* Q, q, Q-1 */
static fe Z0;                       /* zero */
static fe *zech;                    /* Zech logs */
static int32_t *dexp, *dlog;        /* digit form <-> log form */
static int64_t qpw[64];             /* q^i mod (Q-1) */
static int64_t THETA;               /* (Q-1)/(q-1) */
static int32_t ff_red;              /* digit form of w^r (reduction) */
static int32_t ff_poly;             /* the minimal polynomial is x^r - (ff_red as poly), stored for printing */

static inline int32_t dadd(int32_t a, int32_t b) {     /* digit-wise addition mod p */
    if (FP == 2) return a ^ b;
    int32_t r = 0, mul = 1;
    for (int i = 0; i < FR; i++) { int d = (a % FP + b % FP) % FP; r += d * mul; mul *= FP; a /= FP; b /= FP; }
    return r;
}
static inline int32_t dscale(int32_t a, int c) {       /* c * a, c in F_p */
    int32_t r = 0, mul = 1;
    for (int i = 0; i < FR; i++) { int d = (a % FP) * c % FP; r += d * mul; mul *= FP; a /= FP; }
    return r;
}
static int32_t dmulx(int32_t a) {                      /* multiply by w in digit form */
    int64_t top_unit = FQ / FP;
    int top = (int)(a / top_unit);
    int32_t low = (int32_t)((a % top_unit) * FP);
    if (top) low = dadd(low, dscale(ff_red, top));
    return low;
}
/* initialise F_{p^(e*m)}; 'skip' selects the skip-th primitive polynomial found (0 = first) */
static void ff_init(int p, int e, int m, int skip) {
    FP = p; FE_ = e; FM = m; FR = e * m;
    FQ = 1; for (int i = 0; i < FR; i++) FQ *= p;
    Fq = 1; for (int i = 0; i < e; i++) Fq *= p;
    FQ1 = FQ - 1; Z0 = (fe)FQ1; THETA = FQ1 / (Fq - 1);
    dexp = (int32_t*)malloc(sizeof(int32_t) * (FQ + 1));
    dlog = (int32_t*)malloc(sizeof(int32_t) * (FQ + 1));
    zech = (fe*)malloc(sizeof(fe) * (FQ + 1));
    int found = 0;
    for (int32_t c = 1; c < FQ; c++) {
        ff_red = c;                                    /* w^r := c (digit form) */
        int32_t a = 1; int64_t ord = 0;
        do { a = dmulx(a); ord++; } while (a != 1 && ord <= FQ1 && a != 0);
        if (a == 1 && ord == FQ1) { if (found == skip) { found = -1; break; } found++; }
    }
    if (found != -1) { fprintf(stderr, "no primitive polynomial found\n"); exit(1); }
    ff_poly = ff_red;
    int32_t a = 1;
    for (int64_t i = 0; i < FQ1; i++) { dexp[i] = a; dlog[a] = (int32_t)i; a = dmulx(a); }
    dlog[0] = Z0; dexp[Z0] = 0;
    for (int64_t i = 0; i < FQ1; i++) zech[i] = dlog[dadd(1, dexp[i])];
    qpw[0] = 1 % FQ1; for (int i = 1; i < 64; i++) qpw[i] = (qpw[i-1] * (Fq % FQ1)) % FQ1;
}
static inline fe fmul(fe a, fe b) { if (a == Z0 || b == Z0) return Z0; int64_t s = (int64_t)a + b; if (s >= FQ1) s -= FQ1; return (fe)s; }
static inline fe finv(fe a) { return a == 0 ? 0 : (fe)(FQ1 - a); }           /* a != Z0 */
static inline fe fdiv(fe a, fe b) { if (a == Z0) return Z0; int64_t s = (int64_t)a - b; if (s < 0) s += FQ1; return (fe)s; }
static inline fe fadd(fe a, fe b) {
    if (a == Z0) return b; if (b == Z0) return a;
    int64_t d = (int64_t)b - a; if (d < 0) d += FQ1;
    fe z = zech[d]; if (z == Z0) return Z0;
    int64_t s = (int64_t)a + z; if (s >= FQ1) s -= FQ1; return (fe)s;
}
static inline fe fneg(fe a) { if (a == Z0 || FP == 2) return a; int64_t s = (int64_t)a + FQ1 / 2; if (s >= FQ1) s -= FQ1; return (fe)s; }
static inline fe fsub(fe a, fe b) { return fadd(a, fneg(b)); }
static inline fe ffrob(fe a, int h) { if (a == Z0) return Z0; h %= FM; if (h < 0) h += FM; return (fe)(((int64_t)a * qpw[h]) % FQ1); }  /* a^(q^h) */
static inline fe fpowi(fe a, int64_t n) { if (a == Z0) return Z0; n %= FQ1; if (n < 0) n += FQ1; return (fe)((__int128)a * n % FQ1); }
static inline int fnormclass(fe a) { return (int)(a % (Fq - 1)); }             /* N(a) = (w^theta)^(log a mod (q-1)) */
static inline fe fone(void) { return 0; }

/* rank of an n x n matrix (row-major, destroyed) */
static int frank(fe *M, int n, int ncol) {
    int rk = 0;
    for (int c = 0; c < ncol && rk < n; c++) {
        int piv = -1;
        for (int r = rk; r < n; r++) if (M[r * ncol + c] != Z0) { piv = r; break; }
        if (piv < 0) continue;
        if (piv != rk) for (int j = 0; j < ncol; j++) { fe t = M[rk * ncol + j]; M[rk * ncol + j] = M[piv * ncol + j]; M[piv * ncol + j] = t; }
        fe pinv = finv(M[rk * ncol + c]);
        for (int r = rk + 1; r < n; r++) {
            fe f = M[r * ncol + c];
            if (f == Z0) continue;
            f = fneg(fmul(f, pinv));
            for (int j = c; j < ncol; j++) M[r * ncol + j] = fadd(M[r * ncol + j], fmul(f, M[rk * ncol + j]));
        }
        rk++;
    }
    return rk;
}
/* kernel dimension over F_q of the q-polynomial sum_i c[i] x^(q^i), i in Z/m (Dickson matrix) */
static int qker(const fe *c) {
    fe M[64 * 64 > 1 ? 144 : 1];
    int m = FM;
    for (int r = 0; r < m; r++) for (int s = 0; s < m; s++) {
        int i = s - r; if (i < 0) i += m;
        M[r * m + s] = ffrob(c[i], r);
    }
    return m - frank(M, m, m);
}
static void ff_describe(FILE *f) {
    fprintf(f, "# field F_%lld = F_%d[w]/(w^%d = ", (long long)FQ, FP, FR);
    int32_t a = ff_poly; int first = 1;
    for (int i = 0; i < FR; i++) { int d = a % FP; a /= FP; if (d) { fprintf(f, "%s%d*w^%d", first ? "" : " + ", d, i); first = 0; } }
    fprintf(f, "), q = %lld, m = %d, elements printed as logs of w (Z = zero)\n", (long long)Fq, FM);
}
#endif
