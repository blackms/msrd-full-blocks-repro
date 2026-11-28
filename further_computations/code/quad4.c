/* quad4.c (primitives shared with pairs3.c)
 * pairs3.c -- exhaustive classification of TWO-block monomial systems in dimension 3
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
static fe g_viol[3]; /* last violating hyperplane found by full_sub: (l1, l2, l3) */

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
            if (l1 == Z0 || l2 == Z0) { g_viol[0] = l1; g_viol[1] = l2; g_viol[2] = 0; return 0; }          /* 2-dim kernel of a binomial through the ghost */
            if (ker3(X, l1, l2) != 2) { g_viol[0] = l1; g_viol[1] = l2; g_viol[2] = 0; return 0; }
            if (ker3(Y, l1, l2) != 0) { g_viol[0] = l1; g_viol[1] = l2; g_viol[2] = 0; return 0; }
        }
    }
    /* (B): binomials, l1 = 1, l2 in F^* (done last: it never rejects quickly) */
    for (fe l2 = 0; l2 < FQ1; l2++) {
        int s = ker2(A, 0, l2) + ker2(B, 0, l2);
        if (s > (three ? 1 : 2)) { g_viol[0] = 0; g_viol[1] = l2; g_viol[2] = Z0; return 0; }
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

/* ---------------------------------------------------------------------------------------------
 * quad4: TWO-block monomial systems in dimension 4 with points <e_1>,<e_2>,<e_3> (ghost e_4):
 *   U = {(x^H1, x^H2, x^H3, x)},  U' = {(a1 x^H1', a2 x^H2', a3 x^H3', x)},  a1 = w^nu.
 * Necessary: each coordinate pair (i,j) gives a two-block system in dimension 3 (projection from
 * the third point).  Step 1: Sol(s1,t1,s2,t2,nu) = all b (complete list, as in pairs3).
 * Step 2: join on (1,2) and (1,3); test the pair (2,3) directly (complete test, arbitrary a2,a3).
 * Step 3: survivors: supports {1,2,3} and {1,2,3,4} by a full sweep over the hyperplanes.
 * --------------------------------------------------------------------------------------------- */
typedef struct { int n; fe *b; } sol_t;
static sol_t *SOL; static int nu_cnt;
static inline sol_t *solp(int i1, int j1, int i2, int j2, int nu) { return &SOL[((((i1 * nun + j1) * nun + i2) * nun + j2) * nu_cnt) + nu]; }
static int ker4(int h1, int h2, int h3, fe a1, fe a2, fe a3, fe l1, fe l2, fe l3, fe l4) {
    fe c[16]; for (int i = 0; i < m; i++) c[i] = Z0;
    c[0] = l4; c[h1] = fadd(c[h1], fmul(l1, a1)); c[h2] = fadd(c[h2], fmul(l2, a2)); c[h3] = fadd(c[h3], fmul(l3, a3));
    return qker(c);
}
int main(int argc, char **argv) {
    if (argc < 5) { fprintf(stderr, "usage: quad4 p e m skip [-samples K]\n"); return 1; }
    int p = atoi(argv[1]), e = atoi(argv[2]); m = atoi(argv[3]); int skip = atoi(argv[4]);
    int sweepmode = 0;
    for (int i = 5; i < argc; i++) { if (!strcmp(argv[i], "-samples")) K = atoi(argv[++i]); else if (!strcmp(argv[i], "-sweep")) sweepmode = 1; }
    ff_init(p, e, m, skip); q = (int)Fq; theta = THETA;
    ff_describe(stdout);
    for (int h = 1; h < m; h++) if (gcd(h, m) == 1) units[nun++] = h;
    nu_cnt = q - 1;
    SOL = (sol_t*)calloc((size_t)nun * nun * nun * nun * nu_cnt, sizeof(sol_t));
    long long ncand = 0, nsol = 0;
    int ncombo = nun * nun * nun * nun * nu_cnt;
    #pragma omp parallel for schedule(dynamic,1) reduction(+:ncand,nsol)
    for (int combo = 0; combo < ncombo; combo++) {
        int nu = combo % nu_cnt, r = combo / nu_cnt;
        int j2 = r % nun; r /= nun; int i2 = r % nun; r /= nun; int j1 = r % nun; r /= nun; int i1 = r;
        if (i1 == j1 || i2 == j2 || nu == 0) continue;
        blk A = { units[i1], units[j1], 0, 0 };
        fe *L1 = (fe*)malloc(sizeof(fe) * K), *L2 = (fe*)malloc(sizeof(fe) * K);
        uint64_t rng = 0x9E3779B97F4A7C15ULL; int ns = 0;
        while (ns < K) {
            rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17;
            fe x = (fe)(rng % FQ1), y = (fe)((rng >> 24) % FQ1);
            if (x % theta == y % theta) continue;
            fe l1, l2; if (!lam(&A, x, y, &l1, &l2)) continue;
            if (l1 == Z0 || l2 == Z0) continue;
            L1[ns] = l1; L2[ns] = l2; ns++;
        }
        blk B = { units[i2], units[j2], (fe)nu, 0 };
        sol_t *S = solp(i1, j1, i2, j2, nu);
        for (fe b = 0; b < FQ1; b++) {
            if (fnormclass(b) == 0) continue;
            B.b = b; ncand++;
            int rej = 0;
            for (int u = 0; u < K; u++) if (ker3(&B, L1[u], L2[u]) != 0) { rej = 1; break; }
            if (rej) continue;
            int ok = sweepmode ? full_sweep(&A, &B) : full_sub(&A, &B);
            if (ok == 1) { S->b = (fe*)realloc(S->b, sizeof(fe) * (S->n + 1)); S->b[S->n++] = b; nsol++; }
        }
        free(L1); free(L2);
    }
    for (int combo = 0; combo < ncombo; combo++) {
        int nu = combo % nu_cnt, r = combo / nu_cnt;
        int j2 = r % nun; r /= nun; int i2 = r % nun; r /= nun; int j1 = r % nun; r /= nun; int i1 = r;
        sol_t *S = &SOL[combo];
        for (int u = 0; u < S->n; u++) printf("SOL s1=%d t1=%d s2=%d t2=%d nu=%d logb=%d normclass_b=%d\n", units[i1], units[j1], units[i2], units[j2], nu, (int)S->b[u], fnormclass(S->b[u]));
    }
    printf("# step 1: dimension-3 pairs: candidates %lld, solutions %lld\n", ncand, nsol);
    long long njoin = 0, n23 = 0, nfull = 0;
    for (int i1 = 0; i1 < nun; i1++) for (int i2 = 0; i2 < nun; i2++) for (int i3 = 0; i3 < nun; i3++) {
        if (i1 == i2 || i1 == i3 || i2 == i3) continue;
        for (int k1 = 0; k1 < nun; k1++) for (int k2 = 0; k2 < nun; k2++) for (int k3 = 0; k3 < nun; k3++) {
            if (k1 == k2 || k1 == k3 || k2 == k3) continue;
            for (int nu = 1; nu < q - 1; nu++) {
                sol_t *S12 = solp(i1, i2, k1, k2, nu), *S13 = solp(i1, i3, k1, k3, nu);
                for (int u = 0; u < S12->n; u++) for (int v = 0; v < S13->n; v++) {
                    fe a2 = S12->b[u], a3 = S13->b[v]; njoin++;
                    blk A = { units[i2], units[i3], 0, 0 }, B = { units[k2], units[k3], a2, a3 };
                    int ok = sweepmode ? full_sweep(&A, &B) : full_sub(&A, &B);
                    if (ok != 1) {
                        if (!sweepmode) printf("CERT st=(%d,%d) st'=(%d,%d) a=%d b=%d zero=%d lambda=(%d,%d,%d)\n", A.s, A.t, B.s, B.t, (int)a2, (int)a3, (int)Z0, (int)g_viol[0], (int)g_viol[1], (int)g_viol[2]);
                        continue;
                    }
                    n23++;
                    printf("PAIRWISE-OK h=(%d,%d,%d) h'=(%d,%d,%d) nu=%d loga2=%d loga3=%d", units[i1], units[i2], units[i3], units[k1], units[k2], units[k3], nu, (int)a2, (int)a3);
                    /* step 3: supports {1,2,3} (l4 = 0) and full: sum of kernels <= 3 */
                    int bad = 0; fe bl[4] = {Z0, Z0, Z0, Z0}; int bw = 0;
                    int H1 = units[i1], H2 = units[i2], H3 = units[i3], G1 = units[k1], G2 = units[k2], G3 = units[k3];
                    for (int l4 = 0; l4 < 2 && !bad; l4++) {
                        fe L4 = l4 ? 0 : Z0;
                        /* l4 = 1: all (l1,l2,l3) in (F^*)^3; l4 = 0: l1 = 1, (l2,l3) in (F^*)^2 */
                        for (fe l1 = 0; l1 < (l4 ? FQ1 : 1) && !bad; l1++) for (fe l2 = 0; l2 < FQ1 && !bad; l2++) for (fe l3 = 0; l3 < FQ1; l3++) {
                            int w = ker4(H1, H2, H3, 0, 0, 0, l1, l2, l3, L4) + ker4(G1, G2, G3, (fe)nu, a2, a3, l1, l2, l3, L4);
                            if (w > 3) { bad = 1; bl[0] = l1; bl[1] = l2; bl[2] = l3; bl[3] = L4; bw = w; break; }
                        }
                    }
                    if (bad) printf("  -> NOT MSRD: hyperplane (logs) (%d,%d,%d,%d) has weight %d\n", (int)bl[0], (int)bl[1], (int)bl[2], (int)bl[3], bw);
                    else { printf("  -> MSRD (two blocks + 3 points, dimension 4)\n"); nfull++; }
                    fflush(stdout);
                }
            }
        }
    }
    printf("# step 2: joined candidates %lld, pairwise-consistent %lld; step 3: two-block systems in dimension 4: %lld\n", njoin, n23, nfull);
    return 0;
}
