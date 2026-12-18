"""Theorem 15 (W1): the formula for TM, total nonnegativity of A = T G T^{-1}, and positivity of the weights w_i."""
import itertools
from fractions import Fraction as F
from flint import fmpq_mat, fmpq
import mpmath as mp
from blocks_check import blocks_formula

def T_times(M):
    return [M[0]] + [[M[j][k] - M[j - 1][k] for k in range(len(M[0]))] for j in range(1, len(M))]

def matmul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]

if __name__ == "__main__":
    for n in range(6, 101, 2):
        M, _ = blocks_formula(n); m = n // 2
        TM = T_times(M)
        for j in range(1, m + 1):
            for k in range(1, m + 1):
                expect = (n + 2) * (n + 1 - 2 * k) if j == 1 else 2 * min(n + 2 - 2 * j, n + 1 - 2 * k)
                assert TM[j - 1][k - 1] == expect, (n, j, k)
    print("Theorem 15, Step 3: formula for TM holds for even n = 6..100")
    for n in range(4, 15, 2):
        M, _ = blocks_formula(n); m = n // 2
        L = [[F(1) if j <= i else F(0) for j in range(m)] for i in range(m)]
        MT = [list(r) for r in zip(*M)]
        A = matmul(T_times(M), matmul(MT, L))
        for r in range(1, m + 1):
            for I in itertools.combinations(range(m), r):
                for J in itertools.combinations(range(m), r):
                    assert fmpq_mat([[fmpq(A[i][j].numerator, A[i][j].denominator) for j in J] for i in I]).det() >= 0
    print("Theorem 15: A = T G T^-1 has no negative minor for even n = 4..14")
    mp.mp.dps = 60
    for n in (8, 16, 24, 32, 48):
        M, _ = blocks_formula(n); m = n // 2
        Mm = mp.matrix([[mp.mpf(x.numerator) / x.denominator for x in row] for row in M])
        E, Q = mp.eigsy(Mm * Mm.T)
        w = [sum(Q[i, k] for i in range(m)) * Q[0, k] for k in range(m)]
        assert min(w) > 0 and abs(sum(w) - 1) < mp.mpf(10) ** -40
    print("W1 weights positive and summing to 1 for n = 8, 16, 24, 32, 48 (60 digits)")
