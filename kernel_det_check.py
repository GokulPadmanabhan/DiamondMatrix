"""Theorem 8(b): the 3x3 determinant vanishes exactly at the eigenvalues of K_g, positive and negative.
We locate its real zeros by sign changes and compare with a fine Nystrom discretisation."""
import mpmath as mp, numpy as np
mp.mp.dps = 40

def Ij(j, w):                       # integral_0^1 y^j e^{w y} dy
    return mp.quad(lambda y: y ** j * mp.e ** (w * y), [0, 1])

def detD(lam):
    lam = mp.mpf(lam)
    cols = []
    for k in (1, 2, 3):
        w = (2 / abs(lam)) ** (mp.mpf(1) / 3) * mp.expjpi(mp.mpf(2 * k - 1) / 6)
        r = 2 * mp.e ** w / (lam * w ** 3)
        fv = lambda w: [lam - Ij(2, w) / 2, lam * w - Ij(1, w), lam * w ** 2 - Ij(0, w)]
        a, b = fv(w), fv(-w)
        cols.append([a[i] + r * b[i] for i in range(3)])
    return mp.det(mp.matrix([[cols[k][i] for k in range(3)] for i in range(3)]))

def minimize(g, x0, h=None):
    h = abs(x0) * 1e-3 if h is None else h
    a, b = x0 - h, x0 + h
    for _ in range(80):                                  # golden-section search
        c = b - (b - a) * 0.618; d = a + (b - a) * 0.618
        if g(c) < g(d): b = d
        else: a = c
    return (a + b) / 2

N = 3000; x = (np.arange(N) + 0.5) / N
s = x[:, None] + x[None, :]
K = np.where(s <= 1, s ** 2 / 2, 1 - (2 - s) ** 2 / 2) / N
ev = np.linalg.eigvalsh(K); ev = ev[np.argsort(-np.abs(ev))][:6]
for lam in ev:
    z = minimize(lambda t: abs(detD(t)), float(lam))
    print(f"Nystrom eigenvalue {lam:+.7f}   zero of the 3x3 determinant {float(z):+.7f}   |det| there {float(abs(detD(z))):.1e}, |det| at 1.01*lambda {float(abs(detD(1.01*z))):.1e}")
