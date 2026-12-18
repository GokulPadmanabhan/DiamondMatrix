"""Related work: J*D_n (rows reversed) is not totally nonnegative for n >= 5.
The minor with rows 1,2,3 and columns 3,4,5 of J*D_n equals -1 for every n >= 5."""
import sympy as sp
from flint import fmpz_mat
from diamond import diamond

N = sp.symbols("n")
T = lambda k: k * (k + 1) / 2
# row r of J*D_n is row n+1-r of D_n; D[a][b] = n^2+1 - D[n+1-a][n+1-b] and (n+1-a)+(n+1-b) <= n+1 here
entry = lambda r, b: N ** 2 + 1 - (T(r + (N + 1 - b) - 2) + (N + 1 - b))
M = sp.Matrix(3, 3, lambda i, j: entry(i + 1, 3 + j))
print("symbolic value of the minor:", sp.simplify(M.det()))
for n in range(5, 31):
    JD = diamond(n)[::-1]
    assert fmpz_mat([[JD[i][j] for j in (2, 3, 4)] for i in (0, 1, 2)]).det() == -1
print("exact check: the minor equals -1 for n = 5..30")
