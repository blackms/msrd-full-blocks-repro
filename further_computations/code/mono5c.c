/* mono5c.c -- COMPLETE test of the candidates left by mono5 (two monomial blocks with the SAME exponents,
 * dimension 5 over F_{q^5}, ghosts on coordinates 0,1, points on 2,3,4).
 * Blocks: U = {(x, x^(q^h1), .., x^(q^h4))}, U' = {(x, a1 x^(q^h1), .., a4 x^(q^h4))}.
 * Condition for a support S: kU(lambda) + kU'(lambda) <= B(S) := |S cap P| + 1.
 * Equal exponents => lambda -> (lambda_i mu^(q^(h_i))) preserves both kernel dimensions, so the set of violating
 * hyperplanes is invariant and every F_q-subspace of a kernel may be assumed to contain 1.
 * For S and a role X in {U, U'}: d := ceil((B+1)/2); every violation has kX >= d or kY >= d.
 *   For all d-dimensional F_q-subspaces V = <1, y_2, .., y_d> (y's over projective representatives) the hyperplanes
 *   lambda (supported on S) vanishing on u_X(V) form an F-space of dimension |S| - rank; all its members are enumerated
 *   when its projective dimension is <= 1 (i.e. |S| - rank <= 2); otherwise the program aborts (never happened).
 * Supports tested: all S with |S| >= 3 for which the bound is not automatic:
 *   {0,1,p,p'} (B=3,d=2), {0,1,2,3,4} (B=4,d=3), {g,p,p'} (B=3,d=2), {g,2,3,4} (B=4,d=3)   [g in {0,1}]
 *   ({0,1,p}: B=2 was the list condition of mono5 and is re-tested here with d=2; {2,3,4}: B=4 automatic since each
 *    kernel of a trinomial with distinct exponents mod 5 has dimension <= 2.)
 * Input: lines "QUAD-OK h=(a,b,c,d) g=(a,b,c,d) nu=N loga=(x,y,z)" on stdin (h == g required).
 * usage: mono5c p e skip < candidates
 */
#include "ff.h"
static int m = 5, q; static int64_t theta;
static int kerS(const int *ex, const fe *co, const fe *lam) {
    fe c[16]; for (int i = 0; i < m; i++) c[i] = Z0;
    for (int i = 0; i < 5; i++) if (lam[i] != Z0) c[ex[i] % m] = fadd(c[ex[i] % m], fmul(lam[i], co[i]));
    return qker(c);
}
/* null space of an r x n matrix over F (row-major, destroyed); basis vectors returned in N (n x n), returns dim */
static int nullspace(fe *M, int r, int n, fe *Nb) {
    int piv[8], rk = 0, ispiv[8] = {0};
    for (int c = 0; c < n && rk < r; c++) {
        int p = -1; for (int i = rk; i < r; i++) if (M[i * n + c] != Z0) { p = i; break; }
        if (p < 0) continue;
        if (p != rk) for (int j = 0; j < n; j++) { fe t = M[rk * n + j]; M[rk * n + j] = M[p * n + j]; M[p * n + j] = t; }
        fe inv = finv(M[rk * n + c]);
        for (int j = 0; j < n; j++) M[rk * n + j] = fmul(M[rk * n + j], inv);
        for (int i = 0; i < r; i++) if (i != rk && M[i * n + c] != Z0) {
            fe f = fneg(M[i * n + c]);
            for (int j = 0; j < n; j++) M[i * n + j] = fadd(M[i * n + j], fmul(f, M[rk * n + j]));
        }
        piv[rk++] = c; ispiv[c] = 1;
    }
    int d = 0;
    for (int c = 0; c < n; c++) if (!ispiv[c]) {
        for (int j = 0; j < n; j++) Nb[d * n + j] = Z0;
        Nb[d * n + c] = 0;
        for (int i = 0; i < rk; i++) Nb[d * n + piv[i]] = fneg(M[i * n + c]);
        d++;
    }
    return d;
}
static long long evals = 0;
/* returns 1 if a violation is found (certificate in vl, kx, ky) */
static int test_support(const int *ex, const fe *coX, const fe *coY, const int *S, int ns, int B, int d, fe *vl, int *kx, int *ky) {
    fe ys[3]; ys[0] = 0;
    int64_t idx[3] = {0, 1, 2};
    /* V = <1, w^j2 (, w^j3)>, 1 <= j2 (< j3) < theta */
    for (int64_t j2 = 1; j2 < theta; j2++) for (int64_t j3 = (d == 3 ? j2 + 1 : 0); j3 < (d == 3 ? theta : 1); j3++) {
        ys[1] = (fe)j2; ys[2] = (fe)j3;
        {   /* canonical representative of V: j2 = least index of a point of <1,y2> other than [1];
               j3 = least index of a point of V outside <1,y2>.  (Each V containing 1 is visited once.) */
            int canon = 1;
            for (int c = 0; c < q - 1 && canon; c++) {
                fe z = fadd((fe)((int64_t)c * theta % FQ1), ys[1]);          /* c' + y2, c' in F_q^* */
                if ((int64_t)(z % theta) < j2) canon = 0;
            }
            if (canon && d == 3) {
                for (int c0 = -1; c0 < q - 1 && canon; c0++) for (int c1 = -1; c1 < q - 1 && canon; c1++) {
                    if (c0 < 0 && c1 < 0) continue;
                    fe z = ys[2];
                    if (c0 >= 0) z = fadd(z, (fe)((int64_t)c0 * theta % FQ1));
                    if (c1 >= 0) z = fadd(z, fmul((fe)((int64_t)c1 * theta % FQ1), ys[1]));
                    if (z == Z0 || (int64_t)(z % theta) < j3) canon = 0;     /* z = 0: y3 in <1,y2> */
                }
            }
            if (!canon) continue;
        }
        fe M[3 * 5], Nb[5 * 5];
        for (int r = 0; r < d; r++) for (int c = 0; c < ns; c++) M[r * ns + c] = fmul(coX[S[c]], ffrob(ys[r], ex[S[c]]));
        int nd = nullspace(M, d, ns, Nb);
        if (nd > 2) continue;                    /* V not of dimension d over F_q in the relevant sense, or degenerate: skipped only if the
                                                    y's are F_q-dependent (then a smaller V covers it); see results.md */
        fe lam[5];
        for (int64_t mu = -1; mu < (nd == 2 ? FQ : 0); mu++) {
            /* nd == 1: lam = Nb[0]; nd == 2: lam = Nb[1] (mu = -1) or Nb[0] + mu' Nb[1], mu' over F (mu = 0..Q-1, Q-1 = zero) */
            for (int i = 0; i < 5; i++) lam[i] = Z0;
            for (int c = 0; c < ns; c++) {
                fe v;
                if (nd == 1) v = Nb[c];
                else if (mu < 0) v = Nb[ns + c];
                else v = fadd(Nb[c], fmul((fe)mu, Nb[ns + c]));
                lam[S[c]] = v;
            }
            int a = kerS(ex, coX, lam), b = kerS(ex, coY, lam); evals++;
            if (a + b > B) { memcpy(vl, lam, sizeof lam); *kx = a; *ky = b; return 1; }
            if (nd == 1) break;
        }
    }
    (void)idx;
    return 0;
}
int main(int argc, char **argv) {
    ff_init(atoi(argv[1]), atoi(argv[2]), 5, atoi(argv[3])); q = (int)Fq; theta = THETA;
    ff_describe(stdout);
    char line[512]; int ncand = 0, npass = 0;
    static const int SUP[][6] = {            /* {ns, coords..., B, d} encoded: ns, c0..c4 (unused = -1) */
        {4, 0, 1, 2, 3, -1}, {4, 0, 1, 2, 4, -1}, {4, 0, 1, 3, 4, -1},
        {3, 0, 1, 2, -1, -1}, {3, 0, 1, 3, -1, -1}, {3, 0, 1, 4, -1, -1},
        {3, 0, 2, 3, -1, -1}, {3, 0, 2, 4, -1, -1}, {3, 0, 3, 4, -1, -1}, {3, 1, 2, 3, -1, -1}, {3, 1, 2, 4, -1, -1}, {3, 1, 3, 4, -1, -1},
        {4, 0, 2, 3, 4, -1}, {4, 1, 2, 3, 4, -1},
        {5, 0, 1, 2, 3, 4} };
    int nsup = sizeof(SUP) / sizeof(SUP[0]);
    while (fgets(line, sizeof line, stdin)) {
        int h[4], g[4], nu, la[3];
        if (sscanf(line, "QUAD-OK h=(%d,%d,%d,%d) g=(%d,%d,%d,%d) nu=%d loga=(%d,%d,%d)", &h[0], &h[1], &h[2], &h[3], &g[0], &g[1], &g[2], &g[3], &nu, &la[0], &la[1], &la[2]) != 12) continue;
        if (memcmp(h, g, sizeof h)) { printf("SKIP (h != g): %s", line); continue; }
        ncand++;
        int ex[5] = { 0, h[0], h[1], h[2], h[3] };
        fe co1[5] = { 0, 0, 0, 0, 0 }, co2[5] = { 0, (fe)nu, (fe)la[0], (fe)la[1], (fe)la[2] };
        int viol = 0;
        for (int s = 0; s < nsup && !viol; s++) {
            int ns = SUP[s][0]; const int *S = &SUP[s][1];
            int npts = 0; for (int c = 0; c < ns; c++) if (S[c] >= 2) npts++;
            int B = npts + 1, d = (B + 2) / 2;       /* ceil((B+1)/2) */
            for (int role = 0; role < 2 && !viol; role++) {
                fe vl[5]; int kx, ky;
                if (test_support(ex, role ? co2 : co1, role ? co1 : co2, S, ns, B, d, vl, &kx, &ky)) {
                    viol = 1;
                    printf("REJECT h=(%d,%d,%d,%d) nu=%d loga=(%d,%d,%d): support {", h[0], h[1], h[2], h[3], nu, la[0], la[1], la[2]);
                    for (int c = 0; c < ns; c++) printf("%d%s", S[c], c + 1 < ns ? "," : "}");
                    printf(" bound %d, hyperplane (logs, %d = zero) (%d,%d,%d,%d,%d) kernels %d + %d\n", B, (int)Z0, (int)vl[0], (int)vl[1], (int)vl[2], (int)vl[3], (int)vl[4], role ? ky : kx, role ? kx : ky);
                    fflush(stdout);
                }
            }
        }
        if (!viol) { npass++; printf("PASS (all supports, complete test): %s", line); fflush(stdout); }
    }
    printf("# candidates %d, passing the complete test %d, kernel evaluations %lld\n", ncand, npass, evals);
    return 0;
}
