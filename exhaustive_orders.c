/* Theorem 6: among all (2n-1)! orders of filling the antidiagonals of an n x n table with 1..n^2
   (each antidiagonal filled in order of increasing column, as in the diamond), only the diamond
   order and its reverse give the largest Perron root.  n = 3..6 (n = 6: 39,916,800 orders).
   Perron root by power iteration from the all-ones vector (positive matrix, ratio |l2/l1| < 0.2,
   so 60 iterations give full double precision); ties are declared within 1e-9 relative.
   Build: gcc -O3 -march=native -fopenmp exhaustive_orders.c -o exhaustive_orders   Run: ./exhaustive_orders */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define MAXN 6
static int n, A;
static double rho(const int *ord) {
    double M[MAXN][MAXN], x[MAXN], y[MAXN], r = 0; int v = 1;
    for (int t = 0; t < A; t++) { int s = ord[t];                 /* s = a + b (0-based) */
        for (int b = 0; b < n; b++) { int a = s - b; if (a >= 0 && a < n) M[a][b] = v++; } }
    for (int i = 0; i < n; i++) x[i] = 1;
    for (int it = 0; it < 60; it++) { double mx = 0;
        for (int i = 0; i < n; i++) { double s = 0; for (int j = 0; j < n; j++) s += M[i][j] * x[j]; y[i] = s; if (s > mx) mx = s; }
        for (int i = 0; i < n; i++) x[i] = y[i] / mx; r = mx; }
    return r;
}
static int next_perm(int *p, int k) {
    int i = k - 2; while (i >= 0 && p[i] >= p[i + 1]) i--; if (i < 0) return 0;
    int j = k - 1; while (p[j] <= p[i]) j--; int t = p[i]; p[i] = p[j]; p[j] = t;
    for (int l = i + 1, r = k - 1; l < r; l++, r--) { t = p[l]; p[l] = p[r]; p[r] = t; }
    return 1;
}
int main(void) {
    for (n = 3; n <= MAXN; n++) {
        A = 2 * n - 1; int dia[2 * MAXN], rev[2 * MAXN];
        for (int i = 0; i < A; i++) { dia[i] = i; rev[i] = A - 1 - i; }
        double rd = rho(dia), best = 0; long long total = 0, ties = 0, above = 0; int isdia = 1;
        #pragma omp parallel for schedule(dynamic, 1) reduction(+:total, ties, above)
        for (int f = 0; f < A; f++) {                       /* split by the first antidiagonal */
            int rest[2 * MAXN], ord[2 * MAXN], k = 0;
            for (int i = 0; i < A; i++) if (i != f) rest[k++] = i;
            do { ord[0] = f; memcpy(ord + 1, rest, sizeof(int) * (A - 1));
                 double r = rho(ord); total++;
                 if (r > rd * (1 + 1e-9)) above++;
                 else if (r > rd * (1 - 1e-9)) {
                     ties++;
                     if (memcmp(ord, dia, sizeof(int) * A) && memcmp(ord, rev, sizeof(int) * A)) {
                         #pragma omp critical
                         isdia = 0; } }
            } while (next_perm(rest, A - 1));
        }
        printf("n = %d: %lld orders, diamond rho = %.6f, orders above it: %lld, orders tying: %lld (%s)\n",
               n, total, rd, above, ties, (above == 0 && ties == 2 && isdia) ? "only the diamond order and its reverse" : "FAIL");
        if (!(above == 0 && ties == 2 && isdia)) return 1;
    }
    return 0;
}
