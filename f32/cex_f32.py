# Stand-alone check, from the definition, of the [(5,1,1,1,1),4,6] MSRD code over F_32 (q=2, m=5).
# Codeword of lambda in F_32^4: block 1 = (sum_j lambda_j * (z^i)^(2^j))_{i=0..4}, blocks 2..5 = lambda_1..lambda_4.
# Sum-rank weight = F_2-rank of block 1 (5 field elements as 5-bit vectors) + Hamming weight of lambda.
import itertools, collections
MOD = 0b100101  # z^5 + z^2 + 1
def mul(a, b):
    r = 0
    while b:
        if b & 1: r ^= a
        b >>= 1; a <<= 1
        if a & 32: a ^= MOD
    return r
# primitivity / field check: z has order 31
x, order = 2, 1
while x != 1: x = mul(x, 2); order += 1
assert order == 31
MUL = [[mul(a, b) for b in range(32)] for a in range(32)]
def frob(a, j):
    for _ in range(j): a = MUL[a][a]
    return a
basis = [1, 2, 4, 8, 16]                       # z^i, i = 0..4
A = [[frob(b, j) for b in basis] for j in range(4)]   # A[j][i] = (z^i)^(2^j)
def rank2(vs):
    r = 0; vs = list(vs)
    for bit in range(4, -1, -1):
        p = next((v for v in vs if v >> bit & 1), None)
        if p is None: continue
        vs = [v ^ p if v >> bit & 1 else v for v in vs if v != p or vs.count(p) > 1 and False]
        r += 1
    return r
def rank2(vs):                                  # clean Gaussian elimination over F_2
    piv = []
    for v in vs:
        for p in piv:
            v = min(v, v ^ p)
        if v: piv.append(v)
    return len(piv)
hist = collections.Counter()
for lam in itertools.product(range(32), repeat=4):
    if not any(lam): continue
    blk = [MUL[lam[0]][A[0][i]] ^ MUL[lam[1]][A[1][i]] ^ MUL[lam[2]][A[2][i]] ^ MUL[lam[3]][A[3][i]] for i in range(5)]
    hist[rank2(blk) + sum(1 for l in lam if l)] += 1
print("sum-rank weight distribution:", sorted(hist.items()))
d = min(hist); N, k = 9, 4
print("min distance", d, "| Singleton N-k+1 =", N - k + 1, "| MSRD:", d == N - k + 1)
print("M(n) = theta_4 + 4 =", 31 + 4, "> Q+1 =", 33, "| kappa = min(k, N-k) =", min(k, N - k))
