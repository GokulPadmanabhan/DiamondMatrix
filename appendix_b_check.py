"""Line-by-line exact check of Appendix B (complete proof of Theorem 12), for even and odd n.
Every claimed formula is compared with the actual numbers, in exact rational arithmetic.
Usage: python appendix_b_check.py NMAX"""
import sys
from fractions import Fraction as F
from blocks_check import blocks_formula

def check(n, delta):
    m = n // 2; R = m + (n % 2)
    a = lambda k: F(n + 1 - 2 * k)
    rho = lambda k: a(k) / a(k - 1)
    f = lambda j: (2 * j + n + delta) * (n - 1) - 2 * (j - 1) ** 2
    # the block (unhalved; the half-weight row of odd n is a positive rescaling applied at the end)
    Mx = [[(2 * j + n + delta) * a(k) - 2 * max(j - k, 0) ** 2 for k in range(1, m + 1)] for j in range(1, R + 1)]
    # consistency with Proposition 11 (blocks_formula), up to the half-weight last row for odd n
    Mp, Ntp = blocks_formula(n); ref = Mp if delta == 0 else Ntp
    for j in range(R):
        s = F(1, 2) if (n % 2 and j == R - 1) else F(1)
        assert all(ref[j][k] == s * Mx[j][k] for k in range(m))
    # B1: column operations give W, and M = W U
    W = [row[:] for row in Mx]
    for k in range(m, 1, -1):
        for j in range(R):
            W[j][k - 1] = Mx[j][k - 1] - rho(k) * Mx[j][k - 2]
    for j in range(1, R + 1):
        for k in range(1, m + 1):
            if j < k: assert W[j - 1][k - 1] == 0
            elif k == 1: assert W[j - 1][0] == f(j)
            else:
                t = j - k; assert W[j - 1][k - 1] == 2 * (rho(k) * (t + 1) ** 2 - t ** 2)
    U = [[a(k) / a(i) if k >= i else F(0) for k in range(1, m + 1)] for i in range(1, m + 1)]
    assert all(sum(W[j][i] * U[i][k] for i in range(m)) == Mx[j][k] for j in range(R) for k in range(m))
    # B2: first column positive with the stated lower bound
    for j in range(1, R + 1):
        assert f(j) >= F((n - 1) * (n + 5 + 2 * delta), 2) > 0
    for r in range(2, R + 1):
        assert f(r - 1) == n * n + delta * n - delta + 2 * n * r - 3 * n - 2 * r * r + 6 * r - 6
    # B3: step 1
    A1 = [row[:] for row in W]
    mults = []
    for r in range(R, 1, -1):
        mu = F(f(r), f(r - 1)); assert mu > 0; mults.append(mu)
        A1[r - 1] = [x - mu * y for x, y in zip(W[r - 1], W[r - 2])]
    H = lambda c: F(n * n + 2 * c * n + delta * n - delta + 4 * c - 2 * n - 3 - 2 * c * c, n + 3 - 2 * c)
    assert H(2) == n + 3 + delta
    for c in range(2, m + 1):                      # Key Lemma at every admissible (r, c)
        for r in range(c + 1, R + 1):
            Nc = W[r - 1][c - 1] * f(r - 1) - f(r) * W[r - 2][c - 1]
            assert Nc == 4 * (n + 2 - 2 * r) * H(c), (n, delta, r, c)
    assert A1[1][1] == 2 * rho(2) > 0
    for r in range(3, R + 1):
        assert A1[r - 1][1] == F(4 * (n + 3 + delta) * (n + 2 - 2 * r), f(r - 1)) > 0
    # B4: step 2
    A2 = [row[:] for row in A1]
    for r in range(R, 2, -1):
        nu = A1[r - 1][1] / A1[r - 2][1]; assert nu > 0; mults.append(nu)
        A2[r - 1] = [x - nu * y for x, y in zip(A1[r - 1], A1[r - 2])]
    for c in range(3, m + 1):
        for r in range(c + 2, R + 1):
            assert A2[r - 1][c - 1] == 0, (n, delta, r, c)
        assert A2[c - 1][c - 1] == 2 * rho(c) > 0
    # B5: remaining columns
    A = [row[:] for row in A2]
    for c in range(3, m + 1):
        if c + 1 <= R:
            mc = A[c][c - 1] / A[c - 1][c - 1]
            assert mc == F((n - 2 * c) * (n - 2 * c + 3), (n - 2 * c + 1) * (n - 2 * c + 2)) >= 0
            mults.append(mc)
            A[c] = [x - mc * y for x, y in zip(A[c], A[c - 1])]
    # B6: the result is diagonal with positive diagonal (plus one zero row for odd n)
    for j in range(R):
        for k in range(m):
            if j == k: assert A[j][k] > 0
            else: assert A[j][k] == 0, (n, delta, j, k)
    assert all(x >= 0 for x in mults)
    return True

if __name__ == "__main__":
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 80
    for n in range(5, N + 1):
        for delta in (0, -2):
            check(n, delta)
    print(f"Appendix B verified line by line for n = 5..{N} (even and odd), delta = 0 (M) and -2 (N^T)")
