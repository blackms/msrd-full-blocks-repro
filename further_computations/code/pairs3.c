/* pairs3.c -- exhaustive classification of TWO-block monomial systems in dimension 3
 *   U  = {(x^(q^s1), x^(q^t1), x)},  U' = {(a x^(q^s2), b x^(q^t2), x)},  points <e_1>, <e_2>
 * (ghost coordinate 3 carries no point), over F_{q^m}.
 * Search space: s1 != t1, s2 != t2 units mod m; a = w^nu, nu = 1..q-2 (fixed representative of each
 * norm class != 1; legitimate because U' -> c U' moves a inside its norm class and fixes U, the points
 * and the monomial shape); b in F^* with N(b) != 1.
 * MSRD (weights of all hyperplanes <= 2)  <=>
 *   (A) S={i,3}: N(a) != 1, N(b) != 1                         [imposed by the enumeration]
 *   (B) S={1,2}: dimker(l1 x^S1 + l2 x^T1) + dimker(l1 a x^S2 + l2 b x^T2) <= 2 for all l
 *   (C) S={1,2,3}: dimker(L_lambda) + dimker(L'_lambda) <= 2 for all lambda in (F^*)^2
 * Rejection of a candidate is always by an explicit violating hyperplane (exact).
 * Survivors of the sample test get a complete test:
 *   'sub' : all 2-dim F_q-subspaces V of F for each block -> unique lambda(V) (needs s-t unit),
 *           then own kernel == 2 and other kernel == 0;  plus all binomials for (B)
 *   'sweep': all lambda in F^2 (used when some exponent difference is not a unit, or with -sweep)
 * Option -three: additionally require the third point <e_3>  (weights with all three points:
 *   S={1,2}: sum <= 1,  S={i,3}: sum <= 1, S full: sum <= 2), i.e. profile (m,m,1,1,1) in dimension 3.
 * usage: pairs3 p e m skip [-three] [-sweep] [-samples K] [-part i n]
 */
#include "ff.h"
static int m, q;
static int units[64], nun;
static int64_t theta;
static int three = 0, force_sweep = 0, K = 96;

typedef struct { int s, t; fe a, b; } blk;

static inline int ker3(const blk *B, fe l1, fe l2) {     /* dim ker(l1 a x^S + l2 b x^T + x) */
    fe c[16]; for (int i = 0; i < m; i++) c[i] = Z0;
    c[0] = 0; c[B->s] = fadd(c[B->s], fmul(l1, B->a)); c[B->t] = fadd(c[B->t], fmul(l2, B->b));
    return qker(c);
}
static inline int ker2(const blk *B, fe l1, fe l2) {     /* dim ker(l1 a x^S + l2 b x^T) */
    fe c[16]; for (int i = 0; i < m; i++) c[i] = Z0;
    c[B->s] = fadd(c[B->s], fmul(l1, B->a)); c[B->t] = fadd(c[B->t], fmul(l2, B->b));
    return qker(c);
}
/* lambda(V) for V = <x,y>: returns 0 if the 2x2 system is singular */
static inline int lam(const blk *B, fe x, fe y, fe *l1, fe *l2) {
    fe xs = ffrob(x, B->s), ys = ffrob(y, B->s), xt = ffrob(x, B->t), yt = ffrob(y, B->t);
    fe det = fsub(fmul(xs, yt), fmul(ys, xt));
    if (det == Z0) return 0;
    fe n1 = fsub(fmul(y, xt), fmul(x, yt));              /* l1 * a * det */
    fe n2 = fsub(fmul(ys, x), fmul(xs, y));              /* l2 * b * det */
    *l1 = fdiv(n1, fmul(det, B->a)); *l2 = fdiv(n2, fmul(det, B->b));
    return 1;
}
static int gcd(int a, int b) { while (b) { int t = a % b; a = b; b = t; } return a < 0 ? -a : a; }

/* complete test of the pair (A,B).  returns 1 if MSRD. */
static int full_sub(const blk *A, const blk *B) {
    const blk *P[2] = { A, B };
    for (int side = 0; side < 2; side++) {
        const blk *X = P[side], *Y = P[1 - side];
        /* equal exponents in both blocks: L_lambda(mu x) = mu L_lambda'(x), lambda' = (l1 mu^(S-1), l2 mu^(T-1)),
           for BOTH blocks, so the set of violating lambda is invariant and it suffices to take V containing 1 */
        int same = (A->s == B->s && A->t == B->t);
        for (int64_t i = 0; i < (same ? 1 : theta); i++) for (int64_t j = i + 1; j < theta; j++) {
            /* canonical: i and j are the two smallest projective indices of V = <w^i, w^j> */
            fe x = (fe)i, y = (fe)j; int ok = 1;
            for (int c = 0; c < q - 1 && ok && !same; c++) {      /* points x + f y, f in F_q^* */
                fe z = fadd(x, fmul((fe)((int64_t)c * theta % FQ1), y));
                if ((int64_t)(z % theta) < j) ok = 0;
            }
            if (!ok) continue;
            fe l1, l2;
            if (!lam(X, x, y, &l1, &l2)) continue;       /* singular 2x2 system: y/x lies in the fixed field of q^(s-t);
                                                             then y = c x with c^(q^s) = c^(q^t) =: c', and the two equations give c' = c,
                                                             i.e. c in F_q (s is a unit): impossible, so no lambda has V in its kernel */
            if (l1 == Z0 || l2 == Z0) return 0;          /* 2-dim kernel of a binomial through the ghost */
            if (ker3(X, l1, l2) != 2) return 0;
            if (ker3(Y, l1, l2) != 0) return 0;
        }
    }
    /* (B): binomials, l1 = 1, l2 in F^* (done last: it never rejects quickly) */
    for (fe l2 = 0; l2 < FQ1; l2++) {
        int s = ker2(A, 0, l2) + ker2(B, 0, l2);
        if (s > (three ? 1 : 2)) return 0;
    }
    return 1;
}
static int full_sweep(const blk *A, const blk *B) {
    for (fe l2 = 0; l2 < FQ1; l2++) {
        int s = ker2(A, 0, l2) + ker2(B, 0, l2);
        if (s > (three ? 1 : 2)) return 0;
    }
    for (fe l1 = 0; l1 < FQ1; l1++) for (fe l2 = 0; l2 < FQ1; l2++)
        if (ker3(A, l1, l2) + ker3(B, l1, l2) > 2) return 0;
    return 1;
}
int main(int argc, char **argv) {
    if (argc < 5) { fprintf(stderr, "usage\n"); return 1; }
    int p = atoi(argv[1]), e = atoi(argv[2]); m = atoi(argv[3]); int skip = atoi(argv[4]);
    int part = 0, nparts = 1;
    for (int i = 5; i < argc; i++) {
        if (!strcmp(argv[i], "-three")) three = 1;
        else if (!strcmp(argv[i], "-sweep")) force_sweep = 1;
        else if (!strcmp(argv[i], "-samples")) K = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-part")) { part = atoi(argv[++i]); nparts = atoi(argv[++i]); }
    }
    ff_init(p, e, m, skip); q = (int)Fq; theta = THETA;
    ff_describe(stdout);
    printf("# pairs3: two monomial blocks + points e1,e2%s; samples K=%d; part %d/%d\n", three ? ",e3" : " (ghost e3)", K, part, nparts);
    for (int h = 1; h < m; h++) if (gcd(h, m) == 1) units[nun++] = h;
    fe *L1 = (fe*)malloc(sizeof(fe) * K), *L2 = (fe*)malloc(sizeof(fe) * K);
    long long ncand = 0, nsurv = 0, nsol = 0; int combo = 0;
    for (int i1 = 0; i1 < nun; i1++) for (int j1 = 0; j1 < nun; j1++) {
        if (i1 == j1) continue;
        if ((combo++) % nparts != part) continue;
        blk A = { units[i1], units[j1], 0, 0 };
        /* sample lambdas from 2-dim subspaces of block 1 */
        uint64_t rng = 88172645463325252ULL; int ns = 0;
        while (ns < K) {
            rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17;
            fe x = (fe)(rng % FQ1), y = (fe)((rng >> 24) % FQ1);
            if (x % theta == y % theta) continue;
            fe l1, l2; if (!lam(&A, x, y, &l1, &l2)) continue;
            if (l1 == Z0 || l2 == Z0) continue;
            L1[ns] = l1; L2[ns] = l2; ns++;
        }
        for (int i2 = 0; i2 < nun; i2++) for (int j2 = 0; j2 < nun; j2++) {
            if (i2 == j2) continue;
            for (int nu = 1; nu < q - 1; nu++) {
                blk B = { units[i2], units[j2], (fe)nu, 0 };
                for (fe b = 0; b < FQ1; b++) {
                    if (fnormclass(b) == 0) continue;
                    if (three && fnormclass(b) == nu) continue;      /* N(a/b) != 1 */
                    B.b = b; ncand++;
                    int rej = 0;
                    for (int u = 0; u < K; u++) if (ker3(&B, L1[u], L2[u]) != 0) { rej = 1; break; }
                    if (rej) continue;
                    nsurv++;
                    int ok = force_sweep ? full_sweep(&A, &B) : full_sub(&A, &B);
                    if (ok == 1) {
                        nsol++;
                        printf("SOL s1=%d t1=%d s2=%d t2=%d nu=%d logb=%d normclass_b=%d\n", A.s, A.t, B.s, B.t, nu, (int)b, fnormclass(b));
                        fflush(stdout);
                    }
                }
            }
        }
    }
    printf("# candidates %lld, survivors of sample test %lld, solutions %lld\n", ncand, nsurv, nsol);
    return 0;
}
