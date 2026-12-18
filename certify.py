"""Theorem 9: exact certification that D_n has a real, simple, self-interlacing spectrum.
Usage: python certify.py N1 N2"""
import sys, time
from flint import fmpz_mat, fmpq, ctx
from diamond import diamond

def to_fmpq(x):
    man, exp = x.man_exp()
    man, exp = int(man), int(exp)
    return fmpq(man * 2 ** exp) if exp >= 0 else fmpq(man, 2 ** (-exp))

def certify(n, prec=400, eps=fmpq(1, 10 ** 40)):
    ctx.prec = prec
    p = fmpz_mat(diamond(n)).charpoly()            # exact integer coefficients
    roots = p.complex_roots()                      # certified enclosures
    if any(mult != 1 for _, mult in roots):
        return "repeated root"
    xs = sorted(to_fmpq(r.real.mid()) for r, _ in roots)
    sign = lambda q: (p(q) > 0) - (p(q) < 0)
    w = [eps * (1 + abs(x)) for x in xs]
    for x, wi in zip(xs, w):                       # a sign change in each small interval
        if sign(x - wi) * sign(x + wi) >= 0:
            return f"no sign change near {float(x)}"
    for i in range(len(xs) - 1):                   # intervals are disjoint
        if xs[i] + w[i] >= xs[i + 1] - w[i + 1]:
            return "intervals overlap"
    # n disjoint intervals with a sign change and deg p = n  =>  all roots real and simple
    by_size = sorted(range(n), key=lambda i: -abs(xs[i]))
    for i, j in zip(by_size, by_size[1:]):         # order by |root| is certain
        if abs(xs[i]) - abs(xs[j]) <= w[i] + w[j]:
            return "order by size not certified"
    signs = [1 if xs[i] > 0 else -1 for i in by_size]
    ok = signs[0] == 1 and all(s != t for s, t in zip(signs, signs[1:]))
    return "OK" if ok else "real and simple, but not alternating"

if __name__ == "__main__":
    n1, n2 = int(sys.argv[1]), int(sys.argv[2])
    t0 = time.time(); bad = []
    for n in range(n1, n2 + 1):
        r = certify(n)
        if r != "OK":
            bad.append((n, r)); print(n, r, flush=True)
    print(f"n = {n1}..{n2}: {'all certified' if not bad else bad}  ({time.time() - t0:.1f} s)")

def zigzag(n):
    """Control example: antidiagonals filled in alternating directions (JPEG-style);
    its spectrum has a complex pair, so certification must fail."""
    M = [[0] * n for _ in range(n)]; v = 1
    for s in range(2 * n - 1):
        cells = [(a, s - a) for a in range(n) if 0 <= s - a < n]
        if s % 2 == 0:
            cells = cells[::-1]
        for a, b in cells:
            M[a][b] = v; v += 1
    return M
