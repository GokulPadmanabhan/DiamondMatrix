"""Proposition 16: eta = |x| |y| / |y^T x| for the top eigenvalue (x right, y left eigenvector);
n^2 (eta - 1) at n = 20, 40, 80, 160, 320, 640 and its limit c_1 by Richardson extrapolation (error ~ 1/n^2)."""
import numpy as np, scipy.linalg as sl
from diamond import diamond

def c(n):
    D = np.array(diamond(n), float); w, vl, vr = sl.eig(D, left=True, right=True); i = np.argmax(w.real)
    x, y = vr[:, i].real, vl[:, i].real
    return n * n * (np.linalg.norm(x) * np.linalg.norm(y) / abs(y @ x) - 1)

if __name__ == "__main__":
    ns = [20, 40, 80, 160, 320, 640]; v = {n: c(n) for n in ns}
    print("n^2 (eta - 1):", ", ".join(f"n = {n}: {v[n]:.5f}" for n in ns))
    print(f"extrapolated limit c_1 = {(4 * v[640] - v[320]) / 3:.5f}  (from n = 320, 640)")
    print(f"angle between left and right eigenvectors ~ sqrt(2 c_1)/n = {np.sqrt(2 * v[640]):.3f}/n")
