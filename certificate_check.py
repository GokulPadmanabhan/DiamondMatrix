"""Independent re-check of Theorem 9.
certify.py finds the isolating intervals with FLINT. This script writes those intervals to a
certificate file and then re-checks them with a different arithmetic path: the polynomial is
evaluated at each endpoint with plain Python integers (Horner's rule on p(u/v)*v^n), and the
disjointness, the ordering by absolute value and the sign pattern are re-checked from scratch.
Usage: python certificate_check.py N1 N2"""
import sys, json, time
from flint import fmpz_mat, fmpq, ctx
from diamond import diamond
from certify import to_fmpq

def make_certificate(n, prec=400, eps=fmpq(1, 10 ** 40)):
    ctx.prec = prec
    p = fmpz_mat(diamond(n)).charpoly()
    xs = sorted(to_fmpq(r.real.mid()) for r, _ in p.complex_roots())
    iv = [(x - eps * (1 + abs(x)), x + eps * (1 + abs(x))) for x in xs]
    return {"n": n, "coeffs": [str(c) for c in p.coeffs()],          # constant term first
            "intervals": [[str(a), str(b)] for a, b in iv]}

def sign_at(coeffs, q):
    """sign of p(u/v) using integers only: v^d p(u/v) = sum c_i u^i v^(d-i)."""
    num, den = q.split("/") if "/" in q else (q, "1")
    u, v = int(num), int(den)
    d = len(coeffs) - 1
    acc, vp = coeffs[d], 1                      # homogeneous Horner: acc_i = acc_{i+1} u + c_i v^(d-i)
    for i in range(d - 1, -1, -1):
        vp *= v
        acc = acc * u + coeffs[i] * vp
    return (acc > 0) - (acc < 0)

def frac(q):
    from fractions import Fraction
    return Fraction(q)

def check_certificate(cert):
    n = cert["n"]; coeffs = [int(c) for c in cert["coeffs"]]
    assert len(coeffs) == n + 1 and coeffs[-1] == 1               # monic of degree n
    iv = [(frac(a), frac(b)) for a, b in cert["intervals"]]
    assert len(iv) == n
    for (a, b), (sa, sb) in zip(iv, cert["intervals"]):
        assert a < b
        assert sign_at(coeffs, sa) * sign_at(coeffs, sb) < 0     # a root inside each interval
    for (a1, b1), (a2, b2) in zip(iv, iv[1:]):
        assert b1 < a2                                            # disjoint, so n distinct real roots
    for a, b in iv:
        assert a > 0 or b < 0                                     # 0 is not inside any interval
    # order by size: |root| lies in [min(|a|,|b|), max(|a|,|b|)]; these ranges must not overlap
    rng = sorted(((min(abs(a), abs(b)), max(abs(a), abs(b)), 1 if a > 0 else -1) for a, b in iv), key=lambda t: -t[0])
    for (lo1, hi1, _), (lo2, hi2, _) in zip(rng, rng[1:]):
        assert lo1 > hi2
    signs = [s for _, _, s in rng]
    assert signs[0] == 1 and all(x != y for x, y in zip(signs, signs[1:]))
    gap = min(lo1 - hi2 for (lo1, hi1, _), (lo2, hi2, _) in zip(rng, rng[1:]))
    return gap / rng[0][1]                                        # smallest gap relative to the largest root

if __name__ == "__main__":
    n1, n2 = int(sys.argv[1]), int(sys.argv[2]); t0 = time.time(); worst = None
    for n in range(n1, n2 + 1):
        cert = make_certificate(n)
        rel = check_certificate(json.loads(json.dumps(cert)))      # round-trip through plain text
        worst = rel if worst is None else min(worst, rel)
    print(f"n = {n1}..{n2}: all certificates re-checked with integer arithmetic; "
          f"smallest relative gap between |roots| = {float(worst):.3e}  ({time.time()-t0:.0f} s)")
