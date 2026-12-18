"""Conjecture E: for random decreasing sequences n >= a_1 > ... > a_m >= 1, the blocks
M(j,k) = (n + 2j) a_k - 2 max(j-k,0)^2 and N = M^T - 2 a eps^T satisfy H1 (S0 = MN has real, simple,
positive eigenvalues) and H2 (all weights of eps^T (S0 - z)^{-1} eps positive). mpmath, 60 digits.
Usage: python conjE_check.py TRIALS"""
import sys, random, mpmath as mp
mp.mp.dps = 60

def check(a):
    m = len(a); n = 2 * m
    M = mp.matrix([[(n + 2 * (j + 1)) * a[k] - 2 * max(j - k, 0) ** 2 for k in range(m)] for j in range(m)])
    N = mp.matrix([[M[j, k] - 2 * a[k] for j in range(m)] for k in range(m)])
    E, ER = mp.eig(M * N)
    if any(abs(mp.im(x)) > mp.mpf(10) ** -40 * abs(x) for x in E) or min(mp.re(x) for x in E) <= 0:
        return "H1 fails"
    EL = mp.inverse(ER); one = mp.matrix([1] * m)
    beta = [mp.re((EL[j, :] * one)[0] * (one.T * ER[:, j])[0]) for j in range(m)]
    return "ok" if min(beta) > 0 else "H2 fails"

if __name__ == "__main__":
    trials = int(sys.argv[1]) if len(sys.argv) > 1 else 300
    random.seed(31); bad = []
    for t in range(trials):
        m = random.choice([4, 6, 8, 10, 12, 16]); n = 2 * m
        a = [mp.mpf(x) for x in sorted((random.uniform(1, n) for _ in range(m)), reverse=True)]
        r = check(a)
        if r != "ok":
            bad.append((m, r))
    print(f"{trials} random sequences: {'all satisfy H1 and H2' if not bad else bad}")
    print("diamond itself (a_k = n+1-2k), m = 3..16:",
          all(check([mp.mpf(2 * m + 1 - 2 * (k + 1)) for k in range(m)]) == "ok" for m in range(3, 17)))
