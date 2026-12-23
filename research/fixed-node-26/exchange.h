// Spin-exchange dressing of a singlet determinant (included inside struct Gas).
//
// For a spatial function Psi0 = det M(up,down), exchanging the spins of an up electron i and a down electron j gives
//   sigma_i . sigma_j Psi0 = -(1 + 2 Q_ij) Psi0,   Q_ij = det M(y_i <-> y_j) / det M.
// With B = M^-1, R_jb = G(y_j - y_b) (down, down) and C_ai = G(y_a - y_i) (up, up), the ratio has the closed form
//   Q_ij = (RB)_ji (BC)_ji - B_ji [ (RBC)_ji - M_ij ].
// The state is S = det M [ 1 + sum_{i up, j down} kappa(r_ij) (Q_ij - c[26]) ].
//   kappa(r) = c[20] [u_anti(r) - u_par(r)] + sum_l c[21+l] exp(-t(r)/w_l^2),  w = .68 .95 1.35 1.9 2.7
// c[20] = 1 is the value that spin-rotation symmetry gives the first-order partner of the spin-dependent pair factor.
P2 kappa(double dx, double dy) const {
  static const double wd[5] = {.68, .95, 1.35, 1.9, 2.7};
  P2 o{0, 0, 0, 0};
  if (c[20]) {
    double ex = dx - L * std::nearbyint(dx / L), ey = dy - L * std::nearbyint(dy / L), r2 = ex * ex + ey * ey;
    if (r2 < rc * rc) {
      double r = std::sqrt(r2), q = r - rc, A = 0, B = 0, C = 0;
      for (int l = 8; l >= 0; l--) {
        C = C * r + 2 * B;
        B = B * r + A;
        A = A * r + (f[1][0][l] - f[0][0][l]);
      }
      P2 R{r, ex / r, ey / r, 1 / r};
      o = o + c[20] * fn(R, q * q * q * A, q * q * (3 * A + q * B), q * (6 * A + 6 * q * B + q * q * C));
    }
  }
  if (c[21] || c[22] || c[23] || c[24] || c[25]) {
    P2 s[2], t = periodic_t(k, dx, dy, s);
    for (int l = 0; l < 5; l++)
      if (c[21 + l]) {
        double b = -1 / sq(wd[l]), e = c[21 + l] * std::exp(b * t.v);
        o = o + fn(t, e, b * e, b * b * e);
      }
  }
  return o;
}
template <class T>
void pairs2(const vector<T> &co, const vector<T> &si, const vector<double> &wt, int i0, int j0, vector<T> &M) const {
  int Q = wt.size();
  M.assign(U * U, T(0.));
  vector<T> a(Q), b(Q);
  for (int i = 0; i < U; i++) {
    for (int q = 0; q < Q; q++) {
      a[q] = wt[q] * co[(i0 + i) * Q + q];
      b[q] = wt[q] * si[(i0 + i) * Q + q];
    }
    for (int j = 0; j < U; j++) {
      T &m = M[i * U + j];
      m += a[0];
      for (int q = 1; q < Q; q++) {
        fma_(m, a[q], co[(j0 + j) * Q + q]);
        fma_(m, b[q], si[(j0 + j) * Q + q]);
      }
    }
  }
}
template <class T>
static void mul(const vector<T> &A, const vector<T> &B, vector<T> &C) {
  C.assign(U * U, T(0.));
  for (int i = 0; i < U; i++)
    for (int q = 0; q < U; q++)
      for (int j = 0; j < U; j++) fma_(C[i * U + j], A[i * U + q], B[q * U + j]);
}
template <class T>
void ratios(const vector<T> &co, const vector<T> &si, const vector<double> &wt, const vector<T> &M, vector<T> &Q, T &ld,
            double &sg) const {
  vector<T> A = M, B, R, C, RB, BC, E;
  inverse(A, B, ld, sg);
  pairs2(co, si, wt, U, U, R);
  pairs2(co, si, wt, 0, 0, C);
  mul(R, B, RB);
  mul(B, C, BC);
  mul(RB, C, E);
  Q.assign(U * U, T(0.));
  for (int i = 0; i < U; i++)
    for (int j = 0; j < U; j++) {
      int q = j * U + i;
      T e = E[q] - M[i * U + j];
      fma_(Q[i * U + j], RB[q], BC[q]);
      fms_(Q[i * U + j], B[q], e);
    }
}
template <class T>
T exchange(const double *x, const T *, const vector<T> &co, const vector<T> &si, const vector<double> &wt,
           const vector<T> &M, double &sg) const {
  vector<T> Q;
  T ld;
  ratios(co, si, wt, M, Q, ld, sg);
  T s(1.);
  for (int i = 0; i < U; i++)
    for (int j = 0; j < U; j++) {
      int J = U + j;
      T kp(0.);
      put(kp, i, J, 1, kappa(x[2 * i] - x[2 * J], x[2 * i + 1] - x[2 * J + 1]));
      fma_(s, kp, Q[i * U + j] + T(-c[26]));
    }
  if (val(s) < 0) sg = -sg;
  return ld + logabs(s) + T(-(U - 1) * std::log(2.));
}
