"""The diamond matrix D_n: 1..n^2 written along antidiagonals a+b = 2,...,2n,
each antidiagonal in order of increasing column b (rows/columns indexed from 1)."""

def T(k):
    return k * (k + 1) // 2

def diamond(n):
    """Return D_n as a list of lists of Python ints."""
    D = [[0] * n for _ in range(n)]
    for a in range(1, n + 1):
        for b in range(1, n + 1):
            if a + b <= n + 1:
                D[a - 1][b - 1] = T(a + b - 2) + b
    for a in range(1, n + 1):
        for b in range(1, n + 1):
            if a + b > n + 1:
                D[a - 1][b - 1] = n * n + 1 - D[n - a][n - b]
    return D

def diamond_by_filling(n):
    """Independent construction: fill antidiagonals one after another."""
    D = [[0] * n for _ in range(n)]
    v = 1
    for s in range(2, 2 * n + 1):
        for b in range(1, n + 1):
            a = s - b
            if 1 <= a <= n:
                D[a - 1][b - 1] = v
                v += 1
    return D

if __name__ == "__main__":
    assert all(diamond(n) == diamond_by_filling(n) for n in range(1, 60))
    for row in diamond(4):
        print(row)
    print("closed form agrees with direct filling for n < 60")
