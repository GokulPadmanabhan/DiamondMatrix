"""Section 6, 'How much room is there': in the family D(t) = S + tK (Theorem 4),
(1) the first t at which two eigenvalues meet (and become complex), t_c(n), for n = 10, 20, 40, ..., 320,
    and the limit of t_c/n by repeated Richardson extrapolation;
(2) the alternating sign pattern up to t = n + 1: for even n it holds just below n + 1 (where an eigenvalue
    is 0 by Theorem 4) and fails just above; for odd n the first failure is near n + 1.
Double-precision eigenvalues (numpy); bisection to about 1e-12."""
import numpy as np
from diamond import diamond

def parts(n):
    D = np.array(diamond(n), float); return (D + D.T) / 2, (D - D.T) / 2

def n_complex(S, K, t):
    w = np.linalg.eigvals(S + t * K); return np.sum(np.abs(w.imag) > 1e-9 * np.abs(w).max())

def alternates(S, K, t):
    w = np.linalg.eigvals(S + t * K)
    if np.abs(w.imag).max() > 1e-9 * np.abs(w).max():
        return False
    w = w.real[np.argsort(-np.abs(w.real))]
    return all((w[i] > 0) == (i % 2 == 0) for i in range(len(w)))

def t_collision(n):
    S, K = parts(n); lo, hi = 1.0, 3.0 * n
    for _ in range(55):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if n_complex(S, K, mid) == 0 else (lo, mid)
    return lo

if __name__ == "__main__":
    ns = [10, 20, 40, 80, 160, 320]; r = [t_collision(n) / n for n in ns]
    print("t_c/n:", ", ".join(f"n = {n}: {x:.10f}" for n, x in zip(ns, r)))
    for p in (2, 4):                                             # errors ~ 1/n^2, 1/n^4
        r = [(2 ** p * b - a) / (2 ** p - 1) for a, b in zip(r, r[1:])]
    print(f"extrapolated limit of t_c/n: {r[-1]:.10f}   (pi/sqrt 2 = {np.pi / np.sqrt(2):.10f})")
    for n in range(4, 41, 2):
        S, K = parts(n)
        assert all(alternates(S, K, t) for t in np.linspace(1, (n + 1) * (1 - 1e-6), 200)) and not alternates(S, K, (n + 1) * (1 + 1e-6)), n
    print("even n = 4..40: the pattern holds for t from 1 up to just below n + 1 (200 sample points) and fails just above")
    for n in range(5, 42, 2):
        S, K = parts(n); lo, hi = 1.0, 3.0 * n
        for _ in range(50):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if all(alternates(S, K, s) for s in np.linspace(1, mid, 40)) else (lo, mid)
        print(f"odd n = {n}: pattern first fails at t = {lo:.3f} = (n + 1) * {lo / (n + 1):.4f}")
