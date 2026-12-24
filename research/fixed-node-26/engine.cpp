// Closed-shell 2D electron gas (square cell, Gamma) with interchangeable nodes.
// SPDX-License-Identifier: Apache-2.0
//
// Coordinates are in units of rs. Every quantity that enters log|psi| carries its value, its full gradient and
// its Laplacian (forward mode), so a new determinant or operator needs only its value formula.
//
// psi(X) = exp(U(X)) * S(X)
//   U  smooth positive factor: pair polynomial, up to eight plane-wave shells, capped three-electron field
//      (same form as research/heg-periodic-fields/nodes/state.py, whose numbers it must reproduce)
//   S  the part with the zeros, selected by `kind`
//        0  plane waves at the bare positions
//        1  plane waves / pairing matrix at moved positions (node vector c[0..18])
//        2  kind 1 times (1 + exchange operator), see exchange()
#include <algorithm>
#include <cmath>
#include <cstring>
#include <random>
#include <memory>
#include <vector>
using std::vector;
#ifndef NE
#define NE 26
#endif
#ifndef NU
#define NU (NE / 2)
#endif
// -DNE=42 for 42 electrons, -DNU=21 for 21 of them with spin up; both spins have closed shells
constexpr int N = NE, U = NU, H = 2 * N, PAD = (H + 7) / 8 * 8;
// equal numbers: one pairing matrix between the spins.  Otherwise: one matrix of plane waves for each spin
constexpr bool PAIR = 2 * U == N;
constexpr double pi = M_PI;
static inline double sq(double x) { return x * x; }

// ---- forward-Laplacian number over all coordinates -------------------------------------------------------
struct alignas(64) F {
  double g[PAD];
  double v, l;
  F() {}
  F(double a) : v(a), l(0) { std::memset(g, 0, sizeof g); }
};
static inline double dot(const double *a, const double *b) {
  double s = 0;
#pragma omp simd reduction(+ : s)
  for (int i = 0; i < PAD; i++) s += a[i] * b[i];
  return s;
}
static inline F operator+(const F &a, const F &b) {
  F c;
  for (int i = 0; i < PAD; i++) c.g[i] = a.g[i] + b.g[i];
  c.v = a.v + b.v;
  c.l = a.l + b.l;
  return c;
}
static inline F operator-(const F &a, const F &b) {
  F c;
  for (int i = 0; i < PAD; i++) c.g[i] = a.g[i] - b.g[i];
  c.v = a.v - b.v;
  c.l = a.l - b.l;
  return c;
}
static inline F operator*(const F &a, const F &b) {
  F c;
  for (int i = 0; i < PAD; i++) c.g[i] = a.g[i] * b.v + a.v * b.g[i];
  c.v = a.v * b.v;
  c.l = a.l * b.v + a.v * b.l + 2 * dot(a.g, b.g);
  return c;
}
static inline F operator*(double s, const F &a) {
  F c;
  for (int i = 0; i < PAD; i++) c.g[i] = s * a.g[i];
  c.v = s * a.v;
  c.l = s * a.l;
  return c;
}
static inline F &operator+=(F &a, const F &b) {
  for (int i = 0; i < PAD; i++) a.g[i] += b.g[i];
  a.v += b.v;
  a.l += b.l;
  return a;
}
static inline F chain(const F &a, double f, double f1, double f2) {
  F c;
  for (int i = 0; i < PAD; i++) c.g[i] = f1 * a.g[i];
  c.v = f;
  c.l = f1 * a.l + f2 * dot(a.g, a.g);
  return c;
}
static inline F inv(const F &a) {
  double r = 1 / a.v;
  return chain(a, r, -r * r, 2 * r * r * r);
}
static inline F logabs(const F &a) {
  double r = 1 / a.v;
  return chain(a, std::log(std::fabs(a.v)), r, -r * r);
}
static inline F Cos(const F &a) {
  double c = std::cos(a.v), s = std::sin(a.v);
  return chain(a, c, -s, -c);
}
static inline F Sin(const F &a) {
  double c = std::cos(a.v), s = std::sin(a.v);
  return chain(a, s, c, -s);
}
// the same interface for plain values (proposals)
static inline double inv(double a) { return 1 / a; }
static inline double logabs(double a) { return std::log(std::fabs(a)); }
static inline double Cos(double a) { return std::cos(a); }
static inline double Sin(double a) { return std::sin(a); }
static inline double val(double a) { return a; }
static inline double val(const F &a) { return a.v; }
// a += w * b * c without a temporary
static inline void fma_(F &a, const F &b, const F &c) {
  for (int i = 0; i < PAD; i++) a.g[i] += b.g[i] * c.v + b.v * c.g[i];
  a.v += b.v * c.v;
  a.l += b.l * c.v + b.v * c.l + 2 * dot(b.g, c.g);
}
static inline void fma_(double &a, double b, double c) { a += b * c; }
static inline void fms_(F &a, const F &b, const F &c) {
  for (int i = 0; i < PAD; i++) a.g[i] -= b.g[i] * c.v + b.v * c.g[i];
  a.v -= b.v * c.v;
  a.l -= b.l * c.v + b.v * c.l + 2 * dot(b.g, c.g);
}
static inline void fms_(double &a, double b, double c) { a -= b * c; }

// ---- function of one pair vector: value, two slopes, 2D Laplacian -------------------------------------------
struct P2 {
  double v, a, b, l;
};
static inline P2 operator*(const P2 &x, const P2 &y) {
  return {x.v * y.v, x.a * y.v + x.v * y.a, x.b * y.v + x.v * y.b, x.l * y.v + x.v * y.l + 2 * (x.a * y.a + x.b * y.b)};
}
static inline P2 operator+(const P2 &x, const P2 &y) { return {x.v + y.v, x.a + y.a, x.b + y.b, x.l + y.l}; }
static inline P2 operator*(double s, const P2 &x) { return {s * x.v, s * x.a, s * x.b, s * x.l}; }
static inline P2 fn(const P2 &x, double f, double f1, double f2) {
  return {f, f1 * x.a, f1 * x.b, f1 * x.l + f2 * (x.a * x.a + x.b * x.b)};
}
// add a pair function of x_i - x_j, with sign s, to a full number
static inline void put(F &o, int i, int j, double s, const P2 &p) {
  o.v += s * p.v;
  o.l += 2 * s * p.l;
  o.g[2 * i] += s * p.a;
  o.g[2 * i + 1] += s * p.b;
  o.g[2 * j] -= s * p.a;
  o.g[2 * j + 1] -= s * p.b;
}
static inline void put(double &o, int, int, double s, const P2 &p) { o += s * p.v; }

struct Wave {
  int a, b, m;
  double kx, ky, v;
};
struct Gas {
  double rs, L, k, rc, alpha, bg;
  double f[2][2][9] = {}, p[8] = {};  // [same/anti][u / eta][power]
  double field[41], c[64];
  int kind, nw13;
  bool soft;
  double pu[2][7], ph_[2][7], ps[8] = {};  // smooth pair functions (c[40] = 1), see jstate.py
  double pr[2][13];  // ripples of the pair function: a polynomial in q = 2 tau / .75^2 times e^{-q / 2}
  bool rippled = false;
  vector<Wave> w;
  Gas(double r, const double *base, const double *fld, const double *node, int nc, int kd) : rs(r), kind(kd) {
    L = std::sqrt(N * pi);
    k = 2 * pi / L;
    rc = L / 2;
    alpha = 3.2 / L;
    for (int s = 0; s < 2; s++)
      for (int e = 0; e < 2; e++)
        for (int j = 0; j < 8; j++) {
          int l = j + (!e && j > 0);
          f[s][e][l] = base[(e * 2 + s) * 8 + j] * std::pow(r, l + 3);
        }
    for (int s = 0; s < 2; s++) f[s][0][1] = (3 * sq(rc) * f[s][0][0] - r / (s == 0 ? 3. : 1.)) / (rc * rc * rc);
    soft = nc > 40 && node[40];
    if (soft) {
      for (int q = 0; q < 7; q++)
        for (int s = 0; s < 2; s++) {
          pu[s][q] = base[36 + 2 * q + s];
          ph_[s][q] = base[50 + 2 * q + s];
        }
      std::copy(base + 64, base + 72, ps);
      std::copy(base + 72, base + 76, p + 4);
      for (int q = 0; q < 13; q++)
        for (int s = 0; s < 2; s++) rippled |= (pr[s][q] = base[76 + 2 * q + s]) != 0;
    }
    std::copy(base + 32, base + 36, p);
    std::copy(fld, fld + 41, field);
    std::fill(c, c + 64, 0.);
    std::copy(node, node + nc, c);
    bg = -N * alpha / std::sqrt(pi) - double(N) * N * std::sqrt(pi) / alpha / (L * L);
    for (int a = 0; a <= 6; a++)
      for (int b = -6; b <= 6; b++) {
        int m = a * a + b * b;
        if ((!a && b <= 0) || m > 36) continue;
        double q = k * std::sqrt(m);
        w.push_back({a, b, m, a * k, b * k, 2 * pi * std::erfc(q / (2 * alpha)) / q / (L * L)});
      }
    std::stable_sort(w.begin(), w.end(), [](const Wave &x, const Wave &y) { return x.m < y.m; });
    nw13 = 0;
    for (auto &q : w)
      if (q.m <= 13) nw13++;
  }

  double coulomb(const double *x) const {  // times 1/rs = Hartree
    double V = bg;
    for (int i = 0; i < N; i++)
      for (int j = 0; j <= i; j++) {
        double d[2];
        for (int a = 0; a < 2; a++) {
          double z = x[2 * i + a] - x[2 * j + a];
          d[a] = z - L * std::nearbyint(z / L);
        }
        for (int a = -2; a <= 2; a++)
          for (int b = -2; b <= 2; b++) {
            double q = sq(d[0] + L * a) + sq(d[1] + L * b);
            if (q > 0 && q < sq(1.9 * L)) {
              double t = std::sqrt(q);
              V += (i == j ? .5 : 1.) * std::erfc(alpha * t) / t;
            }
          }
      }
    for (auto &q : w) {
      double C = 0, S = 0;
      for (int i = 0; i < N; i++) {
        double t = q.kx * x[2 * i] + q.ky * x[2 * i + 1];
        C += std::cos(t);
        S += std::sin(t);
      }
      V += q.v * (C * C + S * S);
    }
    return V;
  }

  // Gauss-Jordan inverse with row pivoting, log|det| and sign.
  template <class T>
  void inverse(vector<T> &A, vector<T> &B, T &ld, double &sg, const int m = U) const {
    B.assign(m * m, T(0.));
    for (int i = 0; i < m; i++) B[i * m + i] = T(1.);
    ld = T(0.);
    sg = 1;
    for (int i = 0; i < m; i++) {
      int q = i;
      for (int j = i + 1; j < m; j++)
        if (std::fabs(val(A[j * m + i])) > std::fabs(val(A[q * m + i]))) q = j;
      if (q != i) {
        sg = -sg;
        for (int j = 0; j < m; j++) {
          std::swap(A[i * m + j], A[q * m + j]);
          std::swap(B[i * m + j], B[q * m + j]);
        }
      }
      sg *= std::copysign(1., val(A[i * m + i]));
      ld = ld + logabs(A[i * m + i]);
      T r = inv(A[i * m + i]);
      for (int j = i + 1; j < m; j++) A[i * m + j] = A[i * m + j] * r;
      for (int j = 0; j < m; j++) B[i * m + j] = B[i * m + j] * r;
      for (int t = 0; t < m; t++)
        if (t != i) {
          T z = A[t * m + i];
          for (int j = i + 1; j < m; j++) fms_(A[t * m + j], z, A[i * m + j]);
          for (int j = 0; j < m; j++) fms_(B[t * m + j], z, B[i * m + j]);
        }
    }
  }
  template <class T>
  void logdet(vector<T> &A, T &ld, double &sg, const int m = U) const {
    ld = T(0.);
    sg = 1;
    for (int i = 0; i < m; i++) {
      int q = i;
      for (int j = i + 1; j < m; j++)
        if (std::fabs(val(A[j * m + i])) > std::fabs(val(A[q * m + i]))) q = j;
      if (q != i) {
        sg = -sg;
        for (int j = i; j < m; j++) std::swap(A[i * m + j], A[q * m + j]);
      }
      sg *= std::copysign(1., val(A[i * m + i]));
      ld = ld + logabs(A[i * m + i]);
      if (i == m - 1) break;
      T r = inv(A[i * m + i]);
      for (int t = i + 1; t < m; t++) {
        T z = A[t * m + i] * r;
        for (int j = i + 1; j < m; j++) fms_(A[t * m + j], z, A[i * m + j]);
      }
    }
  }
  static P2 periodic_t(double k, double dx, double dy, P2 s[2]) {
    // t = sum_a [v + v^2/6 + 2 v^3/45]/k^2 with v = 1 - cos(k d_a), and s_a = sin(k d_a)(1 + v/3 + 2v^2/15)/k
    P2 t{0, 0, 0, 0};
    double d[2] = {dx, dy};
    for (int a = 0; a < 2; a++) {
      double sn = std::sin(k * d[a]), cs = std::cos(k * d[a]), v = 1 - cs, q = 1 + v / 3 + 2 * v * v / 15,
             q1 = 1. / 3 + 4 * v / 15;
      double s0 = sn * q / k, s1 = cs * q + sn * sn * q1, s2 = k * sn * (-q + 3 * cs * q1 + sn * sn * 4 / 15);
      t.v += v * (1 + v / 6 + 2 * v * v / 45) / (k * k);
      t.l += s1;
      if (a == 0) {
        t.a = s0;
        s[0] = {s0, s1, 0, s2};
      } else {
        t.b = s0;
        s[1] = {s0, 0, s1, s2};
      }
    }
    return t;
  }

  // log of the positive factor (T) and moved positions y
  template <class T>
  void smooth(const double *x, T &J, T *y) const {
    J = T(0.);
    T a(field[40]);
    static const double wd[4] = {.48, .68, .95, 1.35};
    static thread_local vector<T> z;
    z.assign(N * 4 * 2 * 4, T(0.));
    bool nested = c[10] || c[11] || c[12] || c[13];
    static thread_local vector<T> y0;
    y0.assign(H, T(0.));
    if (kind)
      for (int i = 0; i < H; i++) {
        coord(y[i], x, i);
        coord(y0[i], x, i);
      }
    else
      for (int i = 0; i < H; i++) coord(y[i], x, i);
    for (int i = 0; i < N; i++)
      for (int j = 0; j < i; j++) {
        int b = (i < U) != (j < U);
        double dx = x[2 * i] - x[2 * j], dy = x[2 * i + 1] - x[2 * j + 1];
        double ex = dx - L * std::nearbyint(dx / L), ey = dy - L * std::nearbyint(dy / L), r2 = ex * ex + ey * ey;
        if (soft) {
          static const double pw[7] = {.34, .48, .68, .95, 1.35, 1.9, 2.7};
          P2 s[2], t = periodic_t(k, dx, dy, s);
          // contact r exp(-r^2) with the periodic distance r = sqrt(2 t): smooth where a pair is half a cell apart
          const double q2 = 2 * t.v, r = std::sqrt(q2), e = std::exp(-q2), d1 = e * (1 - 2 * q2) / r;
          put(J, i, j, b ? rs : rs / 3, fn(t, r * e, d1, (e * r * (4 * q2 - 6) - d1) / q2));
          P2 A{0, 0, 0, 0}, B{0, 0, 0, 0};
          for (int q = 0; q < 7; q++) {
            double be = -1 / sq(pw[q]), e0 = std::exp(be * t.v);
            P2 g = fn(t, e0, be * e0, be * be * e0);
            A = A + pu[b][q] * g;
            B = B + ph_[b][q] * g;
          }
          if (rippled) {
            const double be = -1 / sq(.75), q = -2 * be * t.v, e0 = std::exp(be * t.v);
            double v0 = 0, v1 = 0, v2 = 0;
            for (int n = 12; n >= 0; n--) {
              v2 = v2 * q + v1;
              v1 = v1 * q + v0;
              v0 = v0 * q + pr[b][n];
            }
            A = A + fn(t, e0 * v0, be * e0 * (v0 - 2 * v1), be * be * e0 * (v0 - 4 * v1 + 8 * v2));
          }
          put(J, i, j, 1, A);
          if (kind)
            for (int d = 0; d < 2; d++) {
              P2 h = B * s[d];
              put(y[2 * i + d], i, j, 1, h);
              put(y[2 * j + d], i, j, -1, h);
            }
        } else if (r2 < rc * rc) {
          double r = std::sqrt(r2), q = r - rc;
          P2 X{ex, 1, 0, 0}, Y{ey, 0, 1, 0}, R{r, ex / r, ey / r, 1 / r};
          for (int e = 0; e < (kind ? 2 : 1); e++) {
            double A = 0, B = 0, C = 0;
            for (int l = 8; l >= 0; l--) {
              C = C * r + 2 * B;
              B = B * r + A;
              A = A * r + f[b][e][l];
            }
            double g0 = q * q * q * A, g1 = q * q * (3 * A + q * B), g2 = q * (6 * A + 6 * q * B + q * q * C);
            P2 G = fn(R, g0, g1, g2);
            if (!e)
              put(J, i, j, 1, G);
            else {
              P2 gx = G * X, gy = G * Y;
              double s = 1 + c[b];
              put(y[2 * i], i, j, s, gx);
              put(y[2 * j], i, j, -s, gx);
              put(y[2 * i + 1], i, j, s, gy);
              put(y[2 * j + 1], i, j, -s, gy);
              if (nested) {
                put(y0[2 * i], i, j, 1, gx);
                put(y0[2 * j], i, j, -1, gx);
                put(y0[2 * i + 1], i, j, 1, gy);
                put(y0[2 * j + 1], i, j, -1, gy);
              }
            }
          }
        }
        P2 s[2], t = periodic_t(k, dx, dy, s), ss = s[0] * s[0] + s[1] * s[1];
        P2 T1 = .5 * (s[0] * s[0] + (-1.) * (s[1] * s[1])), T2 = s[0] * s[1];
        for (int l = 0; l < 4; l++) {
          double be = -1 / sq(wd[l]), e0 = std::exp(be * t.v);
          P2 g = fn(t, e0, be * e0, be * be * e0);
          const double *q = field + 8 * l;
          P2 g2 = g * g;
          put(a, i, j, 1, q[b] * g + (-2 * q[2 + b]) * (g2 * ss) + (-q[5 + b]) * (g2 * (ss * ss)));
          P2 h[4] = {g * s[0], g * s[1], g * T1, g * T2};
          for (int d = 0; d < 4; d++) {
            put(z[((i * 4 + l) * 2 + b) * 4 + d], i, j, 1, h[d]);
            put(z[((j * 4 + l) * 2 + b) * 4 + d], i, j, d < 2 ? -1 : 1, h[d]);
          }
          if (kind && c[2 + 2 * l + b])
            for (int d = 0; d < 2; d++) {
              double v = c[2 + 2 * l + b];
              put(y[2 * i + d], i, j, v, h[d]);
              put(y[2 * j + d], i, j, -v, h[d]);
            }
        }
        if (kind && (c[17] || c[18])) {
          double g = c[18] + (b ? -c[17] : c[17]);
          double D[2] = {dx, dy};
          for (int d = 0; d < 2; d++) {
            double sn = std::sin(k * D[d]), cs = std::cos(k * D[d]);
            P2 h{k * sn, d ? 0 : k * k * cs, d ? k * k * cs : 0, -k * k * k * sn};
            put(y[2 * i + d], i, j, g, h);
            put(y[2 * j + d], i, j, -g, h);
          }
        }
      }
    for (int i = 0; i < N; i++)
      for (int l = 0; l < 4; l++)
        for (int d = 0; d < 4; d++) {
          const double *q = field + 8 * l + (d < 2 ? 2 : 5);
          double m = d < 2 ? 1 : 2;
          T &A = z[((i * 4 + l) * 2) * 4 + d], &B = z[((i * 4 + l) * 2 + 1) * 4 + d];
          // m (q0 A^2 + q1 B^2 + 2 q2 A B) = m [ A (q0 A + 2 q2 B) + q1 B^2 ]
          fma_(a, A, (m * q[0]) * A + (2 * m * q[2]) * B);
          fma_(a, B, (m * q[1]) * B);
        }
    int idx = -1, prev = 0;
    for (int q = 0; q < nw13; q++) {
      if (w[q].m != prev) {
        prev = w[q].m;
        idx++;
      }
      T C(0.), S(0.);
      wave(C, S, x, w[q]);
      T h = C * C;
      fma_(h, S, S);
      h = h + T(-double(N));
      J += p[idx] * h;
      a += field[32 + idx] * h;
    }
    if (soft) {
      int id = -1, pr = 0;
      for (auto &q : w) {
        if (q.m != pr) {
          pr = q.m;
          id++;
        }
        if (id > 7) break;
        T C(0.), S(0.);
        swave(C, S, x, q);
        T h = C * C;
        fma_(h, S, S);
        J += ps[id] * (h + T(-double(N)));
      }
    }
    J += cap(a);
    if (kind && nested)
      for (int i = 0; i < N; i++)
        for (int j = 0; j < i; j++) {
          int b = (i < U) != (j < U);
          double u1 = c[10 + b], u2 = c[12 + b];
          if (!u1 && !u2) continue;
          T s[2], t(0.);
          gfield(y0[2 * i], y0[2 * j], y0[2 * i + 1], y0[2 * j + 1], s, t);
          T g = gauss(t, u1, u2);
          for (int d = 0; d < 2; d++) {
            T h = g * s[d];
            y[2 * i + d] += h;
            y[2 * j + d] += (-1.) * h;
          }
        }
  }
  static void coord(double &y, const double *x, int i) { y = x[i]; }
  static void coord(F &y, const double *x, int i) {
    y = F(x[i]);
    y.g[i] = 1;
  }
  static void wave(double &C, double &S, const double *x, const Wave &q) {
    for (int i = 0; i < N; i++) {
      double t = q.kx * x[2 * i] + q.ky * x[2 * i + 1];
      C += std::cos(t);
      S += std::sin(t);
    }
  }
  static void wave(F &C, F &S, const double *x, const Wave &q) {
    double kk = q.kx * q.kx + q.ky * q.ky;
    for (int i = 0; i < N; i++) {
      double t = q.kx * x[2 * i] + q.ky * x[2 * i + 1], c = std::cos(t), s = std::sin(t);
      C.v += c;
      S.v += s;
      C.l -= kk * c;
      S.l -= kk * s;
      C.g[2 * i] -= s * q.kx;
      C.g[2 * i + 1] -= s * q.ky;
      S.g[2 * i] += c * q.kx;
      S.g[2 * i + 1] += c * q.ky;
    }
  }
  static void swave(double &C, double &S, const double *x, const Wave &q) {
    for (int i = 0; i < N; i++) {
      double t = q.kx * x[2 * i] + q.ky * x[2 * i + 1], g = i < U ? 1 : -1;
      C += g * std::cos(t);
      S += g * std::sin(t);
    }
  }
  static void swave(F &C, F &S, const double *x, const Wave &q) {
    double kk = q.kx * q.kx + q.ky * q.ky;
    for (int i = 0; i < N; i++) {
      double t = q.kx * x[2 * i] + q.ky * x[2 * i + 1], g = i < U ? 1 : -1, c = g * std::cos(t), s = g * std::sin(t);
      C.v += c;
      S.v += s;
      C.l -= kk * c;
      S.l -= kk * s;
      C.g[2 * i] -= s * q.kx;
      C.g[2 * i + 1] -= s * q.ky;
      S.g[2 * i] += c * q.kx;
      S.g[2 * i + 1] += c * q.ky;
    }
  }
  static void capd(double t, double &f, double &f1, double &f2) {
    double q = std::pow(t / 1.5, 6), z = 1 + q;
    f = t * std::pow(z, -1. / 6);
    f1 = std::pow(z, -7. / 6);
    f2 = t == 0 ? 0 : -7 * q / t * std::pow(z, -13. / 6);
  }
  static double cap(double a) {
    double f, g, h;
    capd(a, f, g, h);
    return f;
  }
  static F cap(const F &a) {
    double f, g, h;
    capd(a.v, f, g, h);
    return chain(a, f, g, h);
  }
  static double gauss(double t, double a, double b) { return a * std::exp(-t / sq(.68)) + b * std::exp(-t / sq(.95)); }
  static F gauss(const F &t, double a, double b) {
    double p = -1 / sq(.68), q = -1 / sq(.95), u = a * std::exp(p * t.v), v = b * std::exp(q * t.v);
    return chain(t, u + v, p * u + q * v, p * p * u + q * q * v);
  }
  template <class T>
  void gfield(const T &xi, const T &xj, const T &yi, const T &yj, T *s, T &t) const {
    T d[2] = {xi - xj, yi - yj};
    for (int a = 0; a < 2; a++) {
      double z = val(d[a]), sn = std::sin(k * z), cs = std::cos(k * z), v = 1 - cs, q = 1 + v / 3 + 2 * v * v / 15,
             q1 = 1. / 3 + 4 * v / 15;
      double s0 = sn * q / k, s1 = cs * q + sn * sn * q1, s2 = k * sn * (-q + 3 * cs * q1 + sn * sn * 4 / 15);
      t += lift(d[a], v * (1 + v / 6 + 2 * v * v / 45) / (k * k), s0, s1);
      s[a] = lift(d[a], s0, s1, s2);
    }
  }
  static double lift(double, double f, double, double) { return f; }
  static F lift(const F &a, double f, double g, double h) { return chain(a, f, g, h); }

  // rows: the electrons first .. first + m - 1 of one spin; columns: 1, cos and sin of the (m - 1) / 2 shortest waves
  template <class T>
  void orbitals(const T *y, int first, int m, vector<T> &A) const {
    A.assign(m * m, T(1.));
    for (int i = 0; i < m; i++)
      for (int q = 0; q < (m - 1) / 2; q++) {
        const T *r = y + 2 * (first + i);
        T t = w[q].kx * r[0] + w[q].ky * r[1];
        A[i * m + 2 * q + 1] = Cos(t);
        A[i * m + 2 * q + 2] = Sin(t);
      }
  }
  template <class T>
  void blocks(const T *y, T &ld, double &sg) const {
    static thread_local vector<T> A;
    ld = T(0.);
    sg = 1;
    for (int s = 0; s < 2; s++) {
      const int m = s ? N - U : U;
      if (!m) continue;
      T l;
      double t;
      orbitals(y, s * U, m, A);
      logdet(A, l, t, m);
      ld = ld + l;
      sg *= t;
    }
  }
  // Pair matrix M_ij = 1 + 2 sum_occ cos q.(y_i - y_j) + 2 sum_s c[14+s] sum_shell cos q.(y_i - y_j)
  template <class T>
  void phases(const T *y, vector<T> &co, vector<T> &si, vector<double> &wt) const {
    wt.assign(1, 1.);
    int idx = -1, last = 0, nq = 0;
    for (size_t a = 0; a < w.size(); a++) {
      if ((int)a >= U / 2) {
        if (w[a].m != last) {
          idx++;
          last = w[a].m;
        }
        if (idx >= 3) break;
        if (!kind || !c[14 + idx]) continue;
        wt.push_back(2 * c[14 + idx]);
      } else
        wt.push_back(2.);
      nq++;
    }
    co.assign(N * (nq + 1), T(1.));
    si.assign(N * (nq + 1), T(0.));
    int q = 1;
    idx = -1;
    last = 0;
    for (size_t a = 0; a < w.size(); a++) {
      if ((int)a >= U / 2) {
        if (w[a].m != last) {
          idx++;
          last = w[a].m;
        }
        if (idx >= 3) break;
        if (!kind || !c[14 + idx]) continue;
      }
      for (int i = 0; i < N; i++) {
        T t = w[a].kx * y[2 * i] + w[a].ky * y[2 * i + 1];
        co[i * (nq + 1) + q] = Cos(t);
        si[i * (nq + 1) + q] = Sin(t);
      }
      q++;
    }
  }
  template <class T>
  void pairs(const vector<T> &co, const vector<T> &si, const vector<double> &wt, vector<T> &M) const {
    int Q = wt.size();
    M.assign(U * U, T(0.));
    for (int i = 0; i < U; i++) {
      static thread_local vector<T> a, b;
      a.resize(Q);
      b.resize(Q);
      for (int q = 0; q < Q; q++) {
        a[q] = wt[q] * co[i * Q + q];
        b[q] = wt[q] * si[i * Q + q];
      }
      for (int j = 0; j < U; j++) {
        T &m = M[i * U + j];
        m += a[0];
        for (int q = 1; q < Q; q++) {
          fma_(m, a[q], co[(U + j) * Q + q]);
          fma_(m, b[q], si[(U + j) * Q + q]);
        }
      }
    }
  }
#include "exchange.h"
  template <class T>
  void split(const double *x, T &J, T &ld, double &sg) const {
    static thread_local vector<T> y, co, si, M;
    static thread_local vector<double> wt;
    y.resize(H);
    smooth(x, J, y.data());
    if (!PAIR) return blocks(y.data(), ld, sg);
    phases(y.data(), co, si, wt);
    pairs(co, si, wt, M);
    if (kind == 2) {
      ld = exchange(x, y.data(), co, si, wt, M, sg);
      return;
    }
    logdet(M, ld, sg);
    ld = ld + T(-(U - 1) * std::log(2.));
  }
  template <class T>
  T eval(const double *x, double &sg) const {
    static thread_local vector<T> y, co, si, M;
    static thread_local vector<double> wt;
    y.resize(H);
    T J, ld;
    smooth(x, J, y.data());
    if (!PAIR) {
      blocks(y.data(), ld, sg);
      return J + ld;
    }
    phases(y.data(), co, si, wt);
    pairs(co, si, wt, M);
    if (kind == 2) {
      T e = exchange(x, y.data(), co, si, wt, M, sg);
      return J + e;
    }
    logdet(M, ld, sg);
    J += ld;
    J = J + T(-(U - 1) * std::log(2.));
    return J;
  }
  // out: log|psi|, sign, Laplacian of log, |grad|^2, local energy (uHa per electron), potential part; grad[H]
  void full(const double *x, double *o, double *g) const {
    F f = eval<F>(x, o[1]);
    o[0] = f.v;
    o[2] = f.l;
    o[3] = dot(f.g, f.g);
    std::copy(f.g, f.g + H, g);
    o[5] = 1e6 / N * coulomb(x) / rs;
    o[4] = o[5] - 5e5 / N / (rs * rs) * (o[2] + o[3]);
  }
};

extern "C" {
void evaluate(double rs, const double *b, const double *f, const double *c, int nc, int kind, int m, const double *x,
              double *o, double *g) {
#pragma omp parallel
  {
    Gas G(rs, b, f, c, nc, kind);
#pragma omp for schedule(dynamic, 8)
    for (int i = 0; i < m; i++) G.full(x + i * H, o + 6 * i, g + H * i);
  }
}
// out per configuration: U, lap U, log|S|, lap log|S|, sign, potential (uHa/e); gradients of U and of log|S|
void parts(double rs, const double *b, const double *f, const double *c, int nc, int kind, int m, const double *x,
           double *o, double *gu, double *gs) {
#pragma omp parallel
  {
    Gas G(rs, b, f, c, nc, kind);
#pragma omp for schedule(dynamic, 8)
    for (int i = 0; i < m; i++) {
      F J, S;
      double sg;
      G.split(x + i * H, J, S, sg);
      double *q = o + 6 * i;
      q[0] = J.v;
      q[1] = J.l;
      q[2] = S.v;
      q[3] = S.l;
      q[4] = sg;
      q[5] = 1e6 / N * G.coulomb(x + i * H) / rs;
      std::copy(J.g, J.g + H, gu + i * H);
      std::copy(S.g, S.g + H, gs + i * H);
    }
  }
}
void values(double rs, const double *b, const double *f, const double *c, int nc, int kind, int m, const double *x,
            double *o) {
#pragma omp parallel
  {
    Gas G(rs, b, f, c, nc, kind);
#pragma omp for schedule(dynamic, 8)
    for (int i = 0; i < m; i++) o[2 * i] = G.eval<double>(x + i * H, o[2 * i + 1]);
  }
}
// Metropolis with symmetric all-electron and drifted moves. x is updated in place; saves every `thin` steps.
void vmc(double rs, const double *b, const double *f, const double *c, int nc, int kind, int chains, long seed,
         int burn, int count, int thin, double step, double *x, double *xs, double *os, double *acc) {
#pragma omp parallel for schedule(dynamic, 1)
  for (int ch = 0; ch < chains; ch++) {
    Gas G(rs, b, f, c, nc, kind);
    std::mt19937_64 r(seed + 7919L * ch);
    std::normal_distribution<> nn;
    std::uniform_real_distribution<> un;
    double *X = x + ch * H, y[H], s;
    double l = G.eval<double>(X, s);
    long a = 0, tot = 0;
    for (long it = -burn; it < (long)count * thin; it++) {
      double h = step * (it % 5 == 0 ? .35 : it % 5 == 1 ? 1.8 : 1.);
      int one = it % 5 == 1 || it % 5 == 2 ? int(un(r) * N) : -1;
      for (int i = 0; i < H; i++) y[i] = X[i];
      if (one < 0)
        for (int i = 0; i < H; i++) y[i] += h * nn(r);
      else
        for (int d = 0; d < 2; d++) y[2 * one + d] += 4 * h * nn(r);
      double t, v = G.eval<double>(y, t);
      if (std::log(un(r)) < 2 * (v - l)) {
        for (int i = 0; i < H; i++) X[i] = y[i] - G.L * std::nearbyint(y[i] / G.L);
        l = v;
        a += it >= 0;
      }
      tot += it >= 0;
      if (it >= 0 && it % thin == thin - 1) {
        long q = (long)ch * count + it / thin;
        std::copy(X, X + H, xs + q * H);
        double g[H];
        G.full(X, os + 6 * q, g);
      }
    }
    acc[ch] = double(a) / tot;
  }
}

// Fixed-node diffusion Monte Carlo, one population of nw weighted walkers, all-electron moves.
// Drift limiter and effective time step after Umrigar, Nightingale and Runge (1993); branching energies are cut at
// eb +- 0.2 sqrt(N rs^2/tau) / rs^2 Hartree, the density-scaled form of the size-consistent cut. stat per step:
// weighted mean energy, log mean weight, acceptance, ESS fraction, weighted potential energy.
void dmc(double rs, const double *b, const double *f, const double *c, int nc, int kind, int nw, long seed, double tau,
         double eb, int burn, int count, double *x, double *stat) {
  double dt = tau / (rs * rs), ecut = .2 * std::sqrt(N / dt) / (rs * rs) * 1e6 / N, conv = tau * N * 1e-6;
  vector<double> e(nw), l(nw), s(nw), v(nw), g(nw * H), lw(nw, 0.), up(nw), ue(nw);
  vector<std::mt19937_64> r;
  for (int i = 0; i < nw; i++) r.emplace_back(seed + 104729L * i);
  std::mt19937_64 rr(seed ^ 0x5bd1e995);
  auto drift = [&](const double *g, double *d) {
    for (int i = 0; i < N; i++) {
      double q = sq(g[2 * i]) + sq(g[2 * i + 1]), h = 2 / (1 + std::sqrt(1 + 2 * dt * q));
      d[2 * i] = dt * h * g[2 * i];
      d[2 * i + 1] = dt * h * g[2 * i + 1];
    }
  };
  auto cut = [&](double a) { return std::max(-ecut, std::min(ecut, a - eb)); };
#pragma omp parallel
  {
    Gas G(rs, b, f, c, nc, kind);
#pragma omp for schedule(static)
    for (int i = 0; i < nw; i++) {
      double o[6];
      G.full(&x[i * H], o, &g[i * H]);
      l[i] = o[0];
      s[i] = o[1];
      e[i] = o[4];
      v[i] = o[5];
    }
    for (int it = -burn; it < count; it++) {
#pragma omp for schedule(dynamic, 4)
      for (int i = 0; i < nw; i++) {
        double y[H], n[H], d[H], d2[H], o[6], g2[H], q = 0, back = 0;
        std::normal_distribution<> nn;
        std::uniform_real_distribution<> un;
        double *X = &x[i * H];
        drift(&g[i * H], d);
        for (int a = 0; a < H; a++) {
          n[a] = std::sqrt(dt) * nn(r[i]);
          y[a] = X[a] + d[a] + n[a];
          q += n[a] * n[a];
        }
        G.full(y, o, g2);
        drift(g2, d2);
        for (int a = 0; a < H; a++) back += sq(n[a] + d[a] + d2[a]);
        double p = o[1] == s[i] ? std::min(1., std::exp(2 * (o[0] - l[i]) + (q - back) / (2 * dt))) : 0;
        if (!(p >= 0)) p = 0;
        double old = e[i];
        ue[i] = p;
        if (un(r[i]) < p) {
          for (int a = 0; a < H; a++) X[a] = y[a] - G.L * std::nearbyint(y[a] / G.L);
          std::copy(g2, g2 + H, &g[i * H]);
          l[i] = o[0];
          e[i] = o[4];
          v[i] = o[5];
        }
        up[i] = .5 * (cut(old) + cut(e[i]));
      }
#pragma omp single
      {
        double pa = 0;
        for (int i = 0; i < nw; i++) pa += ue[i];
        pa /= nw;  // tau_eff = tau * acceptance
        double m = -1e300;
        for (int i = 0; i < nw; i++) {
          lw[i] -= conv * pa * up[i];
          m = std::max(m, lw[i]);
        }
        double W = 0, W2 = 0, E = 0, V = 0;
        for (int i = 0; i < nw; i++) {
          double w = std::exp(lw[i] - m);
          W += w;
          W2 += w * w;
          E += w * e[i];
          V += w * v[i];
        }
        double lm = m + std::log(W / nw);
        for (int i = 0; i < nw; i++) lw[i] -= lm;
        if (it >= 0) {
          double *o = stat + 5 * it;
          o[0] = E / W;
          o[1] = lm;
          o[2] = pa;
          o[3] = W * W / W2 / nw;
          o[4] = V / W;
        }
        if (W * W / W2 < .7 * nw || it == count - 1) {  // systematic resampling
          vector<int> id(nw);
          double u = std::uniform_real_distribution<>()(rr), cu = 0;
          int j = 0;
          for (int i = 0; i < nw; i++) {
            cu += std::exp(lw[i]);
            while (j < nw && j + u < cu) id[j++] = i;
          }
          while (j < nw) id[j++] = nw - 1;
          vector<double> X(x, x + nw * H), g0 = g, e0 = e, l0 = l, s0 = s, v0 = v;
          for (int i = 0; i < nw; i++) {
            int q = id[i];
            std::copy(&X[q * H], &X[q * H] + H, x + i * H);
            std::copy(&g0[q * H], &g0[q * H] + H, &g[i * H]);
            e[i] = e0[q];
            l[i] = l0[q];
            s[i] = s0[q];
            v[i] = v0[q];
            lw[i] = 0;
          }
        }
      }
    }
  }
}
}
#include "fast.h"
#include "clock.h"
#include "cheap.h"
#include "mover.h"
#include "descend.h"
#include "fields.h"
