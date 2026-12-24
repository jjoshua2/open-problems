// psi(R) = sum_D c_D det_ij exp(i G k_D[i] . r_j) for 7 polarized electrons; local energy by analytic derivatives.
#include <complex>
#include <vector>
#include <cmath>
#include <cstdio>
using cd = std::complex<double>;
extern "C" {
// dets: nd*7 ints, coef: nd, K: M*3 ints, R: m*7*3, out: m complex psi, m*7*3 complex grad, m complex lap, m complex sets unused
void evalci(int nd, const int *dets, const double *coef, int M, const int *K, double G, int m, const double *R, cd *psi, cd *grad, cd *lap) {
#pragma omp parallel
  {
    std::vector<cd> pw(M * 7);
    std::vector<cd> A(49), inv(49), adj(49);
#pragma omp for schedule(dynamic, 16)
    for (int s = 0; s < m; s++) {
        const double *r = R + s * 21;
        for (int k = 0; k < M; k++) for (int j = 0; j < 7; j++) { double ph = G * (K[3*k]*r[3*j] + K[3*k+1]*r[3*j+1] + K[3*k+2]*r[3*j+2]); pw[k*7+j] = cd(cos(ph), sin(ph)); }
        cd P = 0, GR[21] = {0}, LP = 0;
        for (int d = 0; d < nd; d++) {
            const int *o = dets + d * 7;
            for (int i = 0; i < 7; i++) for (int j = 0; j < 7; j++) A[i*7+j] = pw[o[i]*7+j];
            // inverse and determinant by Gauss-Jordan
            for (int i = 0; i < 49; i++) inv[i] = (i % 8 == 0) ? 1.0 : 0.0;
            cd det = 1; bool sing = false;
            for (int c = 0; c < 7; c++) {
                int piv = c; double best = std::abs(A[c*7+c]);
                for (int q = c + 1; q < 7; q++) if (std::abs(A[q*7+c]) > best) { best = std::abs(A[q*7+c]); piv = q; }
                if (best < 1e-300) { sing = true; break; }
                if (piv != c) { for (int q = 0; q < 7; q++) { std::swap(A[c*7+q], A[piv*7+q]); std::swap(inv[c*7+q], inv[piv*7+q]); } det = -det; }
                cd p = A[c*7+c]; det *= p;
                for (int q = 0; q < 7; q++) { A[c*7+q] /= p; inv[c*7+q] /= p; }
                for (int q = 0; q < 7; q++) if (q != c) { cd f = A[q*7+c]; if (f != 0.0) for (int t = 0; t < 7; t++) { A[q*7+t] -= f * A[c*7+t]; inv[q*7+t] -= f * inv[c*7+t]; } }
            }
            if (sing) continue;
            double w = coef[d]; P += w * det;
            // d det / d r_{j,a} = det * sum_i i G K[o_i]_a Ainv_{j i};  Ainv_{j,i} = inv[j*7+i]
            double k2 = 0;
            for (int j = 0; j < 7; j++) for (int a = 0; a < 3; a++) {
                cd t = 0; for (int i = 0; i < 7; i++) t += inv[j*7+i] * (double)K[3*o[i]+a];
                GR[3*j+a] += w * det * cd(0, G) * t;
            }
            for (int i = 0; i < 7; i++) k2 += K[3*o[i]]*K[3*o[i]] + K[3*o[i]+1]*K[3*o[i]+1] + K[3*o[i]+2]*K[3*o[i]+2];
            LP += w * det * (-G * G * k2);
        }
        psi[s] = P; lap[s] = LP; for (int t = 0; t < 21; t++) grad[s*21+t] = GR[t];
    }
  }
}
}
