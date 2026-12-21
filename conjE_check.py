"""Conjecture E: for random decreasing sequences n >= a_1 > ... > a_m >= 1, the blocks
M(j,k) = (n + 2j) a_k - 2 max(j-k,0)^2 and N = M^T - 2 a eps^T satisfy H1 (S0 = MN has real, simple,
positive eigenvalues) and H2 (all weights of eps^T (S0 - z)^{-1} eps positive). mpmath, 60 digits.
Also: with fully random coefficients al, be, ga (cases with positive entries only), how often H1 and H2 hold.
Usage: python conjE_check.py TRIALS [RANDOM_COEFFICIENT_TRIALS]"""
import sys, random, mpmath as mp
mp.mp.dps = 60

def check(a, al=None, be=2, ga=2):
    """M(j,k) = (al + be j) a_k - ga max(j-k,0)^2, N = M^T - be a eps^T; the conjecture is al = n, be = ga = 2."""
    m = len(a); n = 2 * m; al = n if al is None else al
    M = mp.matrix([[(al + be * (j + 1)) * a[k] - ga * max(j - k, 0) ** 2 for k in range(m)] for j in range(m)])
    if min(M[j, k] for j in range(m) for k in range(m)) <= 0:
        return "entries not positive"
    N = mp.matrix([[M[j, k] - be * a[k] for j in range(m)] for k in range(m)])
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
    if len(sys.argv) > 2:
        random.seed(7); res = {}
        for t in range(int(sys.argv[2])):
            m = random.choice([3, 4, 5, 6, 8]); n = 2 * m
            a = [mp.mpf(x) for x in sorted((random.uniform(0.05, 1.5) * random.uniform(0.3, n) for _ in range(m)), reverse=True)]
            r = check(a, mp.mpf(random.uniform(0.5, 3 * n)), mp.mpf(random.uniform(0.3, 3)), mp.mpf(random.uniform(0.3, 3)))
            res[r] = res.get(r, 0) + 1
        tested = sum(v for k, v in res.items() if k != "entries not positive")
        print(f"fully random coefficients: {res}; H1 and H2 hold in {100 * res.get('ok', 0) / tested:.1f}% "
              f"of the {tested} cases with positive entries")
