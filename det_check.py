"""Theorems 2 and 4: det D_n and det(S + tK), exact arithmetic (FLINT).
Since K has rank 2, det(S + tK) is a polynomial of degree at most 2 in t,
so agreement at t = 0, 1, 2 proves Theorem 4 for that n.
Usage: python det_check.py N [extra n ...]"""
import sys
from fractions import Fraction as Fr
from flint import fmpq_mat, fmpq
from diamond import diamond

def det_D_t(n, t):
    D = diamond(n)
    M = [[fmpq(D[i][j] + D[j][i], 2) + fmpq(t) * fmpq(D[i][j] - D[j][i], 2) for j in range(n)] for i in range(n)]
    return fmpq_mat(M).det()

def predicted(n, t):
    if n % 2 == 0:
        return fmpq((-1) ** (n // 2) * ((n + 1) ** 2 - t * t), 4)
    return fmpq((-1) ** ((n - 1) // 2) * (n * n + 1), 2)

if __name__ == "__main__":
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 100
    extra = [int(x) for x in sys.argv[2:]]
    for n in list(range(2, N + 1)) + extra:
        for t in (0, 1, 2):
            assert det_D_t(n, t) == predicted(n, t), (n, t)
    print(f"Theorem 2 (t = 1) and Theorem 4 (all t) hold for n = 2..{N}" + (f" and n = {extra}" if extra else ""))
