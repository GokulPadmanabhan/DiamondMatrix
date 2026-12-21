# The diamond matrix: reproducibility package

Code for every computation in the paper *The diamond matrix: triangular numbers at 45° and a self-interlacing spectrum beyond the total-positivity criterion* (Gokul P).

## Requirements

Tested with Python 3.13.18, python-flint 0.9.0, sympy 1.14.0, mpmath 1.3.0, numpy 2.5.3 and scipy 1.18.1; `exhaustive_orders.c` needs a C compiler with OpenMP (gcc).

```
pip install python-flint sympy mpmath numpy scipy
```

## Files and what they check

| File | Paper result | What it checks (ranges exactly as stated in the paper) |
| --- | --- | --- |
| `diamond.py` | Section 1 | builds D_n by the closed formula and checks it against direct antidiagonal filling |
| `det_check.py 100 120 161` | Theorems 2 and 4 | exact determinants (FLINT) for n ≤ 100 and n = 120, 161; det(S + tK) has degree at most 2 in t, so checking t = 0, 1, 2 proves Theorem 4 for each such n |
| `perron_table.py` | Theorem 5, table in Section 3, Proposition 7 | the bound ρ ≤ √(sum of squares); the arrangement R of the proof; ρ/n³ of the diamond, shell, Ulam spiral and row-by-row tables (n = 100–800); the best 3 × 3 table among all 9! tables; shell beats diamond exactly for n = 7..200; the exchange-rule order is the diamond order for n ≤ 40 and n = 60, 100, 150 |
| `exhaustive_orders.c` | Theorem 6 | all (2n − 1)! antidiagonal orders for n = 3..6 (39,916,800 for n = 6), in C with OpenMP, about 30 s |
| `continuum.py` | Section 4, Conjecture C | eigenvalues of K_g; 4π³k³\|λ_k\| up to k = 80 and its fitted limit; ρ(D_n)/n³ up to n = 400,000 by FFT power iteration |
| `kernel_det_check.py` | Theorem 8(b) | the 3 × 3 determinant vanishes at each of the first six eigenvalues of K_g, positive and negative |
| `certify.py 2 300` | Theorem 9 | exact certification of a real, simple, self-interlacing spectrum (see below) |
| `certificate_check.py 2 300` | Theorem 9 (independent re-check) | writes the isolating intervals to a plain-text certificate and re-checks sign changes, disjointness, ordering by size and the sign pattern with plain Python integers (homogeneous Horner evaluation), independently of FLINT's arithmetic |
| `blocks_check.py` | Proposition 11, Theorem 12 | block formulas against D_n (n = 4..61); all minors ≥ 0 (n ≤ 15); Neville elimination on the blocks (n = 5..151) |
| `identity_check.py` | Theorem 12, Step 3 | sympy simplification, plus independent exact evaluation at 3000 random rational points and at all integer points n ≤ 400 |
| `appendix_b_check.py 300` | Theorem 12, Appendix B | every formula of the complete proof (B1–B6) checked line by line in exact arithmetic, even and odd n ≤ 300 |
| `h2_check.py 2 300` | H2 (Section 5), Conjecture B′ | H2 certified exactly (integer characteristic polynomials, certified root enclosures) for every n = 2..300 |
| `w1_check.py` | Theorem 15 | the min-kernel formula for TM; no negative minor of A = TGT⁻¹ (n ≤ 14); W1 weights positive |
| `w2_check.py 4 6 ... 200` | Conjecture B | W2 in 110-digit arithmetic for every even n ≤ 200 |
| `eta_check.py` | Proposition 16 | n²(η − 1) for n = 20..640 and its extrapolated limit c₁ |
| `margin_check.py` | Section 6 | first eigenvalue collision t_c(n) in S + tK for n = 10, 20, ..., 320 and the extrapolated limit 2.2194004180; where the sign pattern stops |
| `tyaglov_minor.py` | Related work | the 3 × 3 minor of J·D_n (rows 1–3, columns 3–5) equals −1 for all n ≥ 5 (symbolic, and exactly for n ≤ 30) |
| `powers_tn.py` | Related work | J·D_6 has 107 negative minors out of 923; D², D⁴, D⁶ are totally nonnegative for n ≤ 5 and not for n = 6, 7, 8 |
| `conjE_check.py 1500 2500` | Conjecture E | H1 and H2 for 1500 random decreasing sequences; the same test with fully random coefficients (2500 trials) |
| `run_all.sh` | all | runs everything above with exactly these ranges |

## How the certification in Theorem 9 works

1. The characteristic polynomial p of D_n is computed exactly (integer coefficients).
2. Certified root enclosures give approximations x₁ < … < xₙ of the real parts of the roots.
3. For each xᵢ, p is evaluated exactly at the two rationals xᵢ ± 10⁻⁴⁰(1 + |xᵢ|), and the signs must differ.
4. The n intervals must be disjoint. Then p has a root in each, and since deg p = n, all roots are real and simple.
5. The absolute values must be separated by more than the interval widths, so the order by size is certain; then the signs must alternate, starting positive.

Steps 3–5 use only exact rational arithmetic. A control example (`zigzag` in `certify.py`, antidiagonals filled in alternating directions) has complex eigenvalues and correctly fails step 3.

Expected output of `python3 certify.py 2 300`: `n = 2..300: all certified` (about 15–20 minutes). The full `run_all.sh` takes about 2 hours on a 2-core machine, most of it in `w2_check.py` and the two certification scripts.

## Status of the claims

"Proved" results are proved in the paper; these scripts check them independently. "Verified" results and conjectures rest on these computations, for the stated ranges only.
