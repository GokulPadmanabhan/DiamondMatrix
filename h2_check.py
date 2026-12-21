"""Hypothesis H2 (Section 5), checked exactly with certified root enclosures.
H2: every eigenvalue s of S0 appears in eps^T (S0 - z)^{-1} eps with a positive weight beta.
Method. Since J D' J = -D', the square E = (2D')^2 maps J-symmetric vectors to J-symmetric vectors, and on that
subspace it is 4 S0. In the integer basis b_k = e_k + e_{n+1-k} (k <= m), plus the centre e_c for odd n, E has an
integer matrix A, and 1^T (E - z)^{-1} 1 = w^T (A - z)^{-1} eps with eps = (1,...,1), w = (2,...,2[,1]).
With p = charpoly(A) and q = charpoly(A - eps w^T) - p, the weights are beta_j = q(s_j) / p'(s_j).
The roots s_j of p are enclosed in certified complex balls (FLINT/Arb); every ball must be real, simple and
give q(s_j)/p'(s_j) a certainly positive real part.  Usage: python h2_check.py N1 N2 [step]"""
import sys
from flint import fmpz_mat, fmpz_poly, ctx
from diamond import diamond

def reduced_matrix(n):
    D = diamond(n); m = n // 2; c = (n - 1) // 2 if n % 2 else None
    D2 = [[2 * D[i][j] - (n * n + 1) for j in range(n)] for i in range(n)]          # 2D'
    E = (fmpz_mat(D2) * fmpz_mat(D2)).tolist()
    idx = list(range(m)) + ([c] if n % 2 else [])
    cols = []
    for k in idx:                                    # E b_k, read off at the coordinates idx
        v = [E[i][k] + (E[i][n - 1 - k] if k != n - 1 - k else 0) for i in range(n)]
        cols.append([int(v[i]) for i in idx])
    A = [[cols[k][i] for k in range(len(idx))] for i in range(len(idx))]
    w = [2] * m + ([1] if n % 2 else [])
    return A, w

def check(n, prec=400):
    A, w = reduced_matrix(n); r = len(A)
    p = fmpz_mat(A).charpoly()
    Aw = [[A[i][j] - w[j] for j in range(r)] for i in range(r)]      # A - eps w^T
    q = fmpz_mat(Aw).charpoly() - p
    dp = p.derivative()
    ctx.prec = prec
    roots = p.complex_roots()
    assert len(roots) == r and all(mult == 1 for _, mult in roots), "roots not simple"
    worst = None
    for z, _ in roots:
        assert z.imag.contains(0) and z.imag.rad() < 1e-50, "a root is not real"
        beta = (q(z) / dp(z)).real
        assert beta > 0, f"weight not positive at n = {n}"
        rel = beta / max(abs(beta.mid()), 1)
        worst = beta if worst is None or beta.mid() < worst.mid() else worst
    return r

if __name__ == "__main__":
    n1, n2 = int(sys.argv[1]), int(sys.argv[2]); step = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    done = []
    for n in range(n1, n2 + 1, step):
        check(n); done.append(n)
    print(f"H2 holds (certified) for n = {done[0]}..{done[-1]}" + (f" in steps of {step}" if step > 1 else "") + f" ({len(done)} values)")
