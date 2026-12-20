# The diamond matrix: reproducibility package

Code for every computation in the paper *The diamond matrix: triangular numbers at 45° and a self-interlacing spectrum beyond the total-positivity criterion* (Gokul P).

## Requirements

Tested with Python 3.13.18, python-flint 0.9.0, sympy 1.14.0, mpmath 1.3.0, numpy 2.5.3 and scipy.

```
pip install python-flint sympy mpmath numpy scipy
```

## Files and what they check

| File | Paper result | Method |
| --- | --- | --- |
| `diamond.py` | Section 1 | builds D_n by the closed formula and checks it against direct antidiagonal filling |
| `det_check.py N` | Theorems 2 and 4 | exact determinants (FLINT); det(S + tK) has degree at most 2 in t, so checking t = 0, 1, 2 proves Theorem 4 for each n |
| `certify.py N1 N2` | Theorem 9 | exact certification of a real, simple, self-interlacing spectrum (see below) |
| `certificate_check.py N1 N2` | Theorem 9 (independent re-check) | writes the isolating intervals to a plain-text certificate and re-checks sign changes, disjointness, ordering by size and the sign pattern with plain Python integers (homogeneous Horner evaluation), independently of FLINT's arithmetic; about 35 minutes for n ≤ 300 on 2 cores |
| `blocks_check.py` | Proposition 11, Theorem 12 | block formulas against D_n (n ≤ 40); all minors ≥ 0 (n ≤ 15); Neville elimination (n ≤ 151) |
| `identity_check.py` | Theorem 12, Step 3 | sympy simplification, plus independent exact evaluation at 3000 random rational points and at all integer points n ≤ 400 |
| `appendix_b_check.py N` | Theorem 12, Appendix B | every formula of the complete proof (B1–B6) checked line by line in exact arithmetic, even and odd n ≤ N |
| `w1_check.py` | Theorem 15 | the min-kernel formula for TM; no negative minor of A = TGT⁻¹ (n ≤ 14); W1 weights positive |
| `tyaglov_minor.py` | Related work | the 3 × 3 minor of J·D_n (rows 1–3, columns 3–5) equals −1 for all n ≥ 5 (symbolic) |
| `kernel_det_check.py` | Theorem 8(b) | the 3 × 3 determinant vanishes at each of the first six eigenvalues of K_g, positive and negative |
| `w2_check.py n ...` | Conjecture B | W2 in 110-digit arithmetic |
| `continuum.py` | Theorem 8, Conjecture C | eigenvalues of K_g; decay constant; ρ(D_n)/n³ up to n = 10⁵ by FFT power iteration |
| `conjE_check.py T` | Conjecture E | H1 and H2 for T random decreasing sequences |
| `run_all.sh` | all | runs everything with the ranges used in the paper |

## How the certification in Theorem 9 works

1. The characteristic polynomial p of D_n is computed exactly (integer coefficients).
2. Certified root enclosures give approximations x₁ < … < xₙ of the real parts of the roots.
3. For each xᵢ, p is evaluated exactly at the two rationals xᵢ ± 10⁻⁴⁰(1 + |xᵢ|), and the signs must differ.
4. The n intervals must be disjoint. Then p has a root in each, and since deg p = n, all roots are real and simple.
5. The absolute values must be separated by more than the interval widths, so the order by size is certain; then the signs must alternate, starting positive.

Steps 3–5 use only exact rational arithmetic. A control example (`zigzag` in `certify.py`, antidiagonals filled in alternating directions) has complex eigenvalues and correctly fails step 3.

Expected output of `python3 certify.py 2 300`: `n = 2..300: all certified` (about 15–20 minutes; the full `run_all.sh` takes about 1 hour on a 2-core machine, most of it in the two certification scripts).

## Status of the claims

"Proved" results are proved in the paper; these scripts check them independently. "Verified" results and conjectures rest on these computations, for the stated ranges only.
