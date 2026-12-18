"""Proposition 11 (block formulas) and Theorem 12 (total nonnegativity), exact arithmetic.
Usage: python blocks_check.py"""
import itertools
from fractions import Fraction as Fr
from flint import fmpq_mat, fmpq
from diamond import diamond

def blocks_from_matrix(n):
    """-P and -Q computed directly from D_n (even basis e_k + e_{n+1-k}, centre last; odd basis e_k - e_{n+1-k}),
    up to the positive factor fixed below."""
    m = n // 2; D = diamond(n); kap = Fr(n * n + 1, 2)
    Dp = [[Fr(D[i][j]) - kap for j in range(n)] for i in range(n)]
    ev = []
    for k in range(m):
        v = [0] * n; v[k] = 1; v[n - 1 - k] = 1; ev.append(v)
    if n % 2:
        v = [0] * n; v[m] = 1; ev.append(v)
    od = []
    for k in range(m):
        v = [0] * n; v[k] = 1; v[n - 1 - k] = -1; od.append(v)
    bil = lambda x, y: sum(x[i] * Dp[i][j] * y[j] for i in range(n) for j in range(n) if x[i] and y[j])
    M = [[-bil(e, o) for o in od] for e in ev]          # rows j (even), cols k (odd)
    Nt = [[-bil(o, e) for o in od] for e in ev]         # N^T: rows j (even), cols k (odd)
    return M, Nt

def blocks_formula(n):
    m = n // 2; rows = m + (n % 2)
    M = [[Fr((2 * j + n) * (n + 1 - 2 * k) - 2 * max(j - k, 0) ** 2) for k in range(1, m + 1)] for j in range(1, rows + 1)]
    Nt = [[Fr((n + 1 - 2 * k) * (2 * j + n - 2) - 2 * max(j - k, 0) ** 2) for k in range(1, m + 1)] for j in range(1, rows + 1)]
    if n % 2:                                            # centre row carries a factor 1/2
        M[-1] = [x / 2 for x in M[-1]]; Nt[-1] = [x / 2 for x in Nt[-1]]
    return M, Nt

def all_minors_nonneg(A):
    R, C = len(A), len(A[0])
    for r in range(1, min(R, C) + 1):
        for I in itertools.combinations(range(R), r):
            for J in itertools.combinations(range(C), r):
                if fmpq_mat([[fmpq(A[i][j].numerator, A[i][j].denominator) for j in J] for i in I]).det() < 0:
                    return False
    return True

def neville_ok(A):
    """Row Neville elimination (bottom-up in each column): nonnegative multipliers, positive pivots."""
    A = [r[:] for r in A]; R, C = len(A), len(A[0])
    for c in range(C):
        for r in range(R - 1, c, -1):
            if A[r][c] == 0:
                continue
            if A[r - 1][c] <= 0 or A[r][c] / A[r - 1][c] < 0:
                return False
            mu = A[r][c] / A[r - 1][c]
            A[r] = [x - mu * y for x, y in zip(A[r], A[r - 1])]
        if A[c][c] <= 0:
            return False
    return True

if __name__ == "__main__":
    # formulas: the matrix computation equals the formula up to one positive constant per block
    for n in range(4, 41):
        M1, N1 = blocks_from_matrix(n); M2, N2 = blocks_formula(n)
        for X, Y in ((M1, M2), (N1, N2)):
            c = X[0][0] / Y[0][0]
            assert c > 0 and all(X[i][j] == c * Y[i][j] for i in range(len(X)) for j in range(len(X[0]))), n
    print("Proposition 11: formulas agree with D_n for n = 4..40 (up to a positive constant)")
    for n in range(4, 16):
        M, Nt = blocks_formula(n)
        assert all_minors_nonneg(M) and all_minors_nonneg(Nt), n
    print("Theorem 12: all minors of M and N are >= 0 for n = 4..15")
    for n in range(5, 152):
        M, Nt = blocks_formula(n)
        assert neville_ok(M) and neville_ok(Nt), n
    print("Theorem 12: Neville elimination succeeds for n = 5..151")
