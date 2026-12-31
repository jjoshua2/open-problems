/* log psi of a matrix product state on a Hubbard-Holstein chain, rows of qrec_verify/bosons.py: down, up, phonons.
   Parameters (little endian): int64 L, chi, cell, levels; double left[chi], right[chi], A[cell][4 * levels][chi][chi],
   local index up + 2 down + 4 phonons. The chain is cut in the middle: left and right vectors are always built from the ends, so
   rows of one batch can share what they have in common with the row before and every value stays the same bit for bit. */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#ifndef BOND
#error compile with -DBOND=<bond dimension>
#endif
#define X BOND
#define XMAX BOND
static int64_t L, C, M; static double *l0, *r0, *A, *T;
int qmbl_init(const char *path) {
    FILE *f = fopen(path, "rb"); int64_t h[4];
    if (!f || fread(h, 8, 4, f) != 4) return 1;
    L = h[0]; C = h[2]; M = h[3];
    if (h[1] != X) return 3;
    size_t n = C * 4 * M * X * X;
    l0 = malloc(8 * X); r0 = malloc(8 * X); A = malloc(8 * n); T = malloc(8 * n);
    if (fread(l0, 8, X, f) != (size_t)X || fread(r0, 8, X, f) != (size_t)X || fread(A, 8, n, f) != n) return 2;
    for (size_t k = 0; k < n / (X * X); k++) for (int i = 0; i < X; i++) for (int j = 0; j < X; j++) T[k * X * X + j * X + i] = A[k * X * X + i * X + j];
    fclose(f); return 0;
}
/* out = v B, B[i][j] */
static void step(const double *restrict v, const double *restrict B, double *restrict out) {
    double t[XMAX] = {0};
    for (int i = 0; i < X; i++) { double c = v[i]; const double *restrict b = B + i * X; if (c != 0) for (int j = 0; j < X; j++) t[j] += c * b[j]; }
    memcpy(out, t, 8 * X);
}
/* scale to largest entry 1 and return the logarithm of the scale. Called at fixed sites, whatever was reused */
static double rescale(double *restrict v) {
    double s = 0; for (int j = 0; j < X; j++) { double a = fabs(v[j]); if (a > s) s = a; }
    if (s == 0) return -INFINITY;
    for (int j = 0; j < X; j++) v[j] /= s;
    return log(s);
}
void logpsi(const int8_t *x, int n, int width, double *re, double *im) {
    (void)width; int64_t H = L / 2, XX = X * X;
#pragma omp parallel
    {
        double *V = malloc(8 * (H + 1) * X), *R = malloc(8 * (L - H + 1) * X), *sv = calloc(H + 1, 8), *sr = calloc(L - H + 1, 8);
        memcpy(V, l0, 8 * X); memcpy(R, r0, 8 * X); int last = -2;
#pragma omp for schedule(static)
        for (int k = 0; k < n; k++) {
            const int8_t *d = x + (int64_t)k * 3 * L, *u = d + L, *m = u + L, *p = d - 3 * L;
            int64_t a = 0, b = L; int bad = 0;
            if (last == k - 1) {                         /* same thread, row before: first and last site that differ */
                while (a < H && d[a] == p[a] && u[a] == p[L + a] && m[a] == p[2 * L + a]) a++;
                while (b > H && d[b - 1] == p[b - 1] && u[b - 1] == p[L + b - 1] && m[b - 1] == p[2 * L + b - 1]) b--;
            }
            for (int64_t i = 0; i < L; i++) bad |= m[i] >= M || m[i] < 0;
            if (bad) { re[k] = -INFINITY; im[k] = 0; last = -2; continue; }
#define W(S, i) (S + ((i) % C * 4 * M + u[i] + 2 * d[i] + 4 * m[i]) * XX)
            for (int64_t i = a; i < H; i++) { step(V + i * X, W(A, i), V + (i + 1) * X); sv[i + 1] = sv[i] + (i % 8 == 7 || i == H - 1 ? rescale(V + (i + 1) * X) : 0); }
            for (int64_t i = b - 1; i >= H; i--) { step(R + (L - 1 - i) * X, W(T, i), R + (L - i) * X); sr[L - i] = sr[L - 1 - i] + (i % 8 == 0 || i == H ? rescale(R + (L - i) * X) : 0); }
            last = k;
            double z = 0, *v = V + H * X, *r = R + (L - H) * X; for (int j = 0; j < X; j++) z += v[j] * r[j];
            int up = 0, inv = 0; for (int64_t i = 0; i < L; i++) { up += u[i]; inv += d[i] * up; }
            double lp = sv[H] + sr[L - H] + log(fabs(z));
            re[k] = isnan(lp) ? -INFINITY : lp; im[k] = ((z < 0) + inv) % 2 ? M_PI : 0.0;
            if (!isfinite(sv[H]) || !isfinite(sr[L - H])) last = -2;        /* zeros: start afresh */
        }
        free(V); free(R); free(sv); free(sr);
    }
}
