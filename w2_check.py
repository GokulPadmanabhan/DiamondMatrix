"""Conjecture B (W2), even n: e(mu) = eps^T (G - mu)^{-1} eps > 0 at every eigenvalue mu of S0 = G(I - theta e1 eps^T).
High-precision check (mpmath). Usage: python w2_check.py n1 n2 ... (even)"""
import sys, mpmath as mp
from blocks_check import blocks_formula
mp.mp.dps = 110

def check(n):
    M, _ = blocks_formula(n); m = n // 2
    Mm = mp.matrix([[mp.mpf(x.numerator) / x.denominator for x in row] for row in M])
    G = Mm * Mm.T; th = mp.mpf(2) / (n + 2)
    one = mp.matrix([1] * m); e1 = mp.matrix([1] + [0] * (m - 1))
    S = G * (mp.eye(m) - th * e1 * one.T)
    mus = mp.eig(S, left=False, right=False)
    assert max(abs(mp.im(x)) for x in mus) < mp.mpf(10) ** -80
    vals = [(one.T * mp.lu_solve(G - mp.re(mu) * mp.eye(m), one))[0] for mu in mus]
    return min(vals)

if __name__ == "__main__":
    for n in [int(x) for x in sys.argv[1:]] or [8, 12, 16, 24, 32]:
        v = check(n)
        print(f"n = {n}: smallest e(mu) = {mp.nstr(v, 6)}  ->  {'W2 holds' if v > 0 else 'W2 FAILS'}", flush=True)
