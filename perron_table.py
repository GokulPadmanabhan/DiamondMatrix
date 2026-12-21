"""Section 3: Theorem 5 (the ceiling 1/sqrt(3)), the comparison table, the best 3 x 3 table, the shell
arrangement versus the diamond, and Proposition 7 (exchange rule)."""
import itertools, math
import numpy as np, scipy.linalg as sl
from scipy.stats import gamma
from diamond import diamond

def rho(M):
    return max(abs(np.linalg.eigvals(np.asarray(M, float))))

def row_by_row(n):
    return np.arange(1, n * n + 1, dtype=float).reshape(n, n)

def ulam(n):
    """Square spiral from the centre."""
    M = np.zeros((n, n)); x = y = (n - 1) // 2; dx, dy = 1, 0; steps = 1; v = 1; M[y, x] = v
    while v < n * n:
        for _ in range(2):
            for _ in range(steps):
                x += dx; y += dy
                if 0 <= x < n and 0 <= y < n and v < n * n:
                    v += 1; M[y, x] = v
            dx, dy = -dy, dx
        steps += 1
    return M

def shell(n):
    """L-shaped shells max(a, b) = const around the top-left corner; the largest numbers in the corner,
    decreasing outward shell by shell."""
    cells = sorted(((max(a, b), b != max(a, b), a if b == max(a, b) else b, a, b) for a in range(n) for b in range(n)))
    M = np.zeros((n, n)); v = n * n
    for *_, a, b in cells:
        M[a, b] = v; v -= 1
    return M

def theorem5_arrangement(n):
    """Step 3 of the proof: rank the cells by x_a x_b, x_a = quantile of X = exp(-Gamma(1/2)) at (a - 1/2)/n."""
    p = (np.arange(1, n + 1) - 0.5) / n
    x = np.exp(-gamma.ppf(1 - p, 0.5))
    order = np.argsort(np.outer(x, x).ravel(), kind="stable")
    M = np.empty(n * n); M[order] = np.arange(1, n * n + 1)
    return M.reshape(n, n)

if __name__ == "__main__":
    # Theorem 5, Step 1: rho <= sqrt(sum of squares) = sqrt(n^2 (n^2+1)(2n^2+1)/6)
    for n in range(2, 41):
        bound = math.sqrt(n * n * (n * n + 1) * (2 * n * n + 1) / 6)
        assert all(rho(f(n)) <= bound for f in (lambda k: diamond(k), row_by_row, ulam, shell, theorem5_arrangement))
    print("Theorem 5 bound holds for the five arrangements, n = 2..40")
    print("Theorem 5 arrangement R, rho/n^3 (limit 1/sqrt 3 = 0.57735):",
          ", ".join(f"n = {n}: {rho(theorem5_arrangement(n)) / n**3:.5f}" for n in (100, 400, 1600)))
    # the table (rho/n^3 for large n; the diamond's limit 0.5716678 comes from Theorem 8, see continuum.py)
    print("  n    diamond   shell     Ulam      row")
    for n in (100, 200, 400, 800):
        print(f"{n:4d}  {rho(diamond(n))/n**3:.5f}  {rho(shell(n))/n**3:.5f}  {rho(ulam(n))/n**3:.5f}  {rho(row_by_row(n))/n**3:.5f}")
    # best 3 x 3 table, by checking all 9! arrangements
    perms = np.array(list(itertools.permutations(range(1, 10))), float).reshape(-1, 3, 3)
    r = np.abs(np.linalg.eigvals(perms)).max(axis=1); best = r.max()
    winners = perms[r > best * (1 - 1e-12)].astype(int).tolist()
    target = [[1, 2, 5], [3, 6, 7], [4, 8, 9]]
    same = []                                  # the same table after renumbering rows and columns alike, or transposing
    for p in itertools.permutations(range(3)):
        T = [[target[p[i]][p[j]] for j in range(3)] for i in range(3)]
        same += [T, [list(c) for c in zip(*T)]]
    assert sorted(winners) == sorted(same)
    print(f"n = 3: best of all 9! tables has rho = {best:.6f}, reached only by {target} up to the same permutation "
          f"of rows and columns and transposition (12 tables); diamond: {rho(diamond(3)):.6f}")
    # shell versus diamond
    beats = [n for n in range(2, 201) if rho(shell(n)) > rho(diamond(n))]
    assert beats == list(range(7, 201))
    print("the shell arrangement has a larger Perron root than the diamond exactly for n = 7..200 (n = 2..200 tested)")
    # Proposition 7: for the diamond's top eigenvector (right or left), the average weight of the antidiagonals
    # increases with a + b, so the exchange rule picks exactly the diamond order
    for n in list(range(2, 41)) + [60, 100, 150]:
        D = np.array(diamond(n), float); w, vl, vr = sl.eig(D, left=True, right=True); i = np.argmax(w.real)
        for x in (np.abs(vr[:, i].real), np.abs(vl[:, i].real)):
            W = np.outer(x, x)
            avg = [np.mean([W[a, s - a] for a in range(max(0, s - n + 1), min(n - 1, s) + 1)]) for s in range(2 * n - 1)]
            assert all(np.diff(avg) > 0), n
    print("Proposition 7: the exchange-rule order is the diamond order for n = 2..40 and 60, 100, 150")
