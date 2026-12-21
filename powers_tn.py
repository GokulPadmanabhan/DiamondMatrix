"""Related work (Tyaglov's Remark 2.10 and the minor count): exact counts of negative minors.
(1) J*D_n is totally nonnegative for n <= 4; J*D_5 has 15 negative minors out of 251, J*D_6 has 107 out of 923.
(2) D^2, D^4, D^6 are totally nonnegative for n <= 5, but not for n = 6, 7, 8."""
import itertools
from flint import fmpz_mat
from diamond import diamond

def count_negative_minors(A):
    n = len(A); M = fmpz_mat(A); neg = tot = 0
    for r in range(1, n + 1):
        for I in itertools.combinations(range(n), r):
            for J in itertools.combinations(range(n), r):
                tot += 1
                if fmpz_mat([[A[i][j] for j in J] for i in I]).det() < 0:
                    neg += 1
    return neg, tot

if __name__ == "__main__":
    expected = {2: (0, 5), 3: (0, 19), 4: (0, 69), 5: (15, 251), 6: (107, 923)}
    for n, e in expected.items():
        neg, tot = count_negative_minors(diamond(n)[::-1])
        print(f"J*D_{n}: {neg} negative minors out of {tot}"); assert (neg, tot) == e
    for n in range(2, 9):
        D = fmpz_mat(diamond(n)); res = []
        for p in (2, 4, 6):
            P = D ** p
            neg, tot = count_negative_minors([[int(P[i, j]) for j in range(n)] for i in range(n)])
            res.append(f"D^{p}: {neg}/{tot} negative")
            assert (neg == 0) == (n <= 5)
        print(f"n = {n}: " + ", ".join(res))
    print("D^2, D^4, D^6 are totally nonnegative for n <= 5 and not for n = 6, 7, 8")
