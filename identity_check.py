"""Theorem 12, Step 3 (entries written in the paper's first normalization, i.e. twice the formulas of Proposition 11; a positive factor does not affect the identity): after two Neville steps, every entry of W in column c >= 3 and row r >= c + 2
vanishes identically as a rational function of (n, r, c, delta).
(1) symbolic simplification with sympy; (2) independent exact evaluation at random rational points
(Schwartz-Zippel) and at all integer points n <= 400."""
import random, sympy as sp
from fractions import Fraction as F

# ---- (1) symbolic, sympy ----
n, r, c, dl = sp.symbols("n r c delta")
a = lambda k: n + 1 - 2 * k
def Wsym(j, k):
    if k == 1:
        return 2 * (2 * j + n + dl) * (n - 1) - 4 * (j - 1) ** 2
    rho = a(k) / a(k - 1); t = j - k
    return 4 * (rho * (t + 1) ** 2 - t ** 2)
mu = lambda j: Wsym(j, 1) / Wsym(j - 1, 1)
A1 = lambda j, k: Wsym(j, k) - mu(j) * Wsym(j - 1, k)
expr = A1(r, c) - (A1(r, 2) / A1(r - 1, 2)) * A1(r - 1, c)
print("sympy simplification of the entry:", sp.simplify(sp.together(expr)))

# ---- (2) independent exact evaluation ----
def a_(n, k): return n + 1 - 2 * k
def W(n, d, j, k):
    if k == 1:
        return 2 * (2 * j + n + d) * (n - 1) - 4 * (j - 1) ** 2
    rho = F(a_(n, k), a_(n, k - 1)); t = j - k
    return 4 * (rho * (t + 1) ** 2 - t ** 2)
def entry(n, d, r, c):
    m = lambda j: F(W(n, d, j, 1), W(n, d, j - 1, 1))
    A1 = lambda j, k: W(n, d, j, k) - m(j) * W(n, d, j - 1, k)
    return A1(r, c) - A1(r, 2) / A1(r - 1, 2) * A1(r - 1, c)
random.seed(7); bad = tested = 0
for _ in range(3000):
    q = lambda: F(random.randint(-10 ** 6, 10 ** 6), random.randint(1, 10 ** 4))
    try:
        v = entry(q(), random.choice([F(0), F(-2), q()]), q(), q()); tested += 1; bad += (v != 0)
    except ZeroDivisionError:
        pass
print(f"random rational points: {tested} tested, {bad} nonzero")
cnt = 0
for nn in range(6, 402, 2):
    for d in (0, -2):
        for cc in range(3, nn // 2 + 1):
            for rr in range(cc + 2, nn // 2 + 1):
                cnt += entry(nn, d, rr, cc) != 0
print("nonzero values at integer points n <= 400:", cnt)
