"""Section 5: eigenvalues of K_g (Nystrom discretisation, midpoint rule), the decay constant
4 pi^3 k^3 |lambda_k|, and rho(D_n)/n^3 for very large n by FFT-based power iteration."""
import time
import numpy as np
from scipy.signal import fftconvolve

def g(s):
    return np.where(s <= 1, s ** 2 / 2, 1 - (2 - s) ** 2 / 2)

def Kg_eigs(N=6000):
    x = (np.arange(N) + 0.5) / N
    K = g(x[:, None] + x[None, :]) / N
    return np.linalg.eigvalsh(K)

def rho_large(n, iters=60):
    """D_n x = H x + 1 (u.x) with H Hankel (entries depend on a+b), computed by FFT; power iteration."""
    a = np.arange(1, n + 1); s = np.arange(2, 2 * n + 1)          # antidiagonal index a+b
    # value on antidiagonal s at column b is phi(s) + b; phi(s) = D[s-1][1] - 1 (first column, a = s-1)
    T = lambda k: k * (k + 1) / 2
    phi = np.where(s <= n + 1, T(s - 2), 0.0)
    hi = s > n + 1                                                # use complement symmetry for s > n+1
    # D[a][b] = n^2+1 - D[n+1-a][n+1-b];  with s' = 2n+2-s:  phi(s) + b = n^2+1 - (phi(s') + n+1-b)
    sp_ = 2 * n + 2 - s[hi]
    phi[hi] = n * n + 1 - T(sp_ - 2) - (n + 1)
    x = np.ones(n) / np.sqrt(n); lam = 0
    for _ in range(iters):
        conv = fftconvolve(phi, x[::-1])                         # sum_b phi(a+b) x_b
        Hx = conv[n - 1: 2 * n - 1]
        y = Hx + (a @ x)                                          # + 1 * (u . x)
        lam = np.linalg.norm(y); x = y / lam
    return lam / n ** 3

if __name__ == "__main__":
    ev = Kg_eigs()
    top = ev[np.argsort(-np.abs(ev))][:8]
    print("eigenvalues of K_g:", np.round(top, 7))
    pos = np.sort(ev[ev > 0])[::-1]; neg = np.sort(-ev[ev < 0])[::-1]
    c = lambda arr, k: 4 * np.pi ** 3 * k ** 3 * arr[k - 1]
    for k in (10, 20, 40, 80):
        print(f"k = {k}: 4 pi^3 k^3 |lambda_k| = {c(pos, k):.4f} (positive), {c(neg, k):.4f} (negative)")
    ks = np.arange(20, 81)
    for arr, name in ((pos, "positive"), (neg, "negative")):
        A = np.vstack([np.ones(len(ks)), 1.0 / ks, 1.0 / ks ** 2]).T
        print(f"fit c + a/k + b/k^2 over k = 20..80 ({name}): c = {np.linalg.lstsq(A, [c(arr, k) for k in ks], rcond=None)[0][0]:.4f}")
    from diamond import diamond
    D = np.array(diamond(200), float)
    print("check against dense matrix, n = 200:", rho_large(200), np.max(np.abs(np.linalg.eigvals(D))) / 200 ** 3)
    for n in (10 ** 3, 10 ** 4, 10 ** 5, 4 * 10 ** 5):
        t0 = time.time(); r = rho_large(n)
        print(f"rho(D_n)/n^3 at n = {n}: {r:.8f}  ({time.time() - t0:.1f} s)")
