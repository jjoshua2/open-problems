// Repeated backflow with three-electron features, 2D electron gas, square cell (state of N-09): log|psi|, sign, gradient and local energy.
// A port of Model.lap() in model.py, one electron at a time so that everything stays in cache. Lengths inside in units of rs.
// Single precision for the pair functions and the products of derivatives, double for coordinates, determinants and the Ewald sum.
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <omp.h>
#include <vector>
using std::vector;
typedef float R;
typedef R V __attribute__((vector_size(64), aligned(4)));
const int VL = 16;

template <class T> struct Al {
  typedef T value_type;
  Al() {}
  template <class U> Al(const Al<U> &) {}
  T *allocate(size_t n) { return (T *)aligned_alloc(64, (n * sizeof(T) + 63) / 64 * 64); }
  void deallocate(T *p, size_t) { free(p); }
  template <class U> bool operator==(const Al<U> &) const { return true; }
  template <class U> bool operator!=(const Al<U> &) const { return false; }
};
typedef vector<R, Al<R>> Vec;

struct Layer {
  int nin;
  const R *W2;                                                    // [2][K][NC] : scalar (As), pair, vector (Av), eta, tensor (At)
  const R *P, *Q, *Pt, *Qt, *X1, *X2, *X3, *W, *b, *uh, *cv, *ct;
};
struct Conf {
  int n, nup, K, As, Av, At, Mv, Mt, Mx, H, layers, npw, D, DS, NC, C;
  double L, Lc, rs;
  vector<Layer> la;
  vector<double> G, k[2], eg, ew;                                 // plane waves, orbitals; Ewald: half of the reciprocal vectors (bohr)
  vector<R> pw, pwb;                                              // weights already per wave and divided by n
  double alpha, zero, madelung;
} S;
static vector<R> store;
const R XCAP = .9, H0 = .7, W0 = .6;
const double CL = 2.4 * std::sqrt(5.) / 5., CU = 1.5 * std::sqrt(5.) / 5.;

extern "C" void setup(const int *ic, double L, double rs, const double *p, int np, const double *G, const double *k0, const double *k1, int ne, const double *eg, const double *ew,
                      double alpha, double zero, double madelung) {
  S = Conf();
  S.n = ic[0], S.nup = ic[1], S.K = ic[2], S.As = ic[3], S.Av = ic[4], S.At = ic[5], S.Mv = ic[6], S.Mt = ic[7], S.Mx = ic[8], S.H = ic[9], S.layers = ic[10], S.npw = ic[11];
  S.D = 2 * S.n, S.DS = (S.D + VL - 1) / VL * VL, S.NC = S.As + 1 + S.Av + 1 + S.At, S.C = S.As + 1 + 2 * (S.Av + 1) + 2 * S.At;
  S.L = L, S.Lc = L / 2, S.rs = rs;
  store.assign(p, p + np);
  const R *q = store.data();
  auto take = [&](int m) { const R *r = q; q += m; return r; };
  for (int l = 0; l < S.layers; l++) {
    Layer a;
    a.nin = S.As + S.Mv + S.Mt + S.Mx + (l ? S.H : 0);
    a.W2 = take(2 * S.K * S.NC);
    a.P = take(S.Mv * S.Av), a.Q = take(S.Mv * S.Av), a.Pt = take(S.Mt * S.At), a.Qt = take(S.Mt * S.At);
    a.X1 = take(S.Mx * S.Av), a.X2 = take(S.Mx * S.Av), a.X3 = take(S.Mx * S.At);
    a.W = take(S.H * a.nin), a.b = take(S.H), a.uh = take(S.H), a.cv = take(S.Av * S.H), a.ct = take(S.Av * S.At);
    S.la.push_back(a);
  }
  const R *pw = take(S.npw), *pwb = take(S.npw);
  S.pw.assign(pw, pw + S.npw), S.pwb.assign(pwb, pwb + S.npw);
  S.G.assign(G, G + 2 * S.npw);
  S.k[0].assign(k0, k0 + S.nup - 1), S.k[1].assign(k1, k1 + std::max(0, S.n - S.nup - 1));
  S.eg.assign(eg, eg + 2 * ne), S.ew.assign(ew, ew + ne);
  S.alpha = alpha, S.zero = zero, S.madelung = madelung;
}

static inline V ld(const R *p) { return *(const V *)p; }
static inline void st(R *p, V v) { *(V *)p = v; }
// O (m x nc) = A (m x k) * B (k x nc); nc is a multiple of VL
template <int RR, int CC> static inline void kern(int k, const R *A, int lda, const R *B, int ldb, R *O, int ldo) {
  V a[RR][CC];
  for (int r = 0; r < RR; r++)
    for (int c = 0; c < CC; c++) a[r][c] = V{};
  for (int q = 0; q < k; q++) {
    V b[CC];
    for (int c = 0; c < CC; c++) b[c] = ld(B + q * ldb + c * VL);
    for (int r = 0; r < RR; r++) {
      R s = A[r * lda + q];
      for (int c = 0; c < CC; c++) a[r][c] += s * b[c];
    }
  }
  for (int r = 0; r < RR; r++)
    for (int c = 0; c < CC; c++) st(O + r * ldo + c * VL, a[r][c]);
}
template <int CC> static void cols(int m, int k, const R *A, int lda, const R *B, int ldb, R *O, int ldo) {
  int i = 0;
  for (; i + 6 <= m; i += 6) kern<6, CC>(k, A + i * lda, lda, B, ldb, O + i * ldo, ldo);
  if (m - i >= 4) kern<4, CC>(k, A + i * lda, lda, B, ldb, O + i * ldo, ldo), i += 4;
  if (m - i >= 2) kern<2, CC>(k, A + i * lda, lda, B, ldb, O + i * ldo, ldo), i += 2;
  if (m - i >= 1) kern<1, CC>(k, A + i * lda, lda, B, ldb, O + i * ldo, ldo);
}
static void gemm(int m, int k, const R *A, int lda, const R *B, int ldb, R *O, int ldo, int nc) {
  int c = 0;
  for (; c + 4 * VL <= nc; c += 4 * VL) cols<4>(m, k, A, lda, B + c, ldb, O + c, ldo);
  if (nc - c >= 2 * VL) cols<2>(m, k, A, lda, B + c, ldb, O + c, ldo), c += 2 * VL;
  if (nc - c >= VL) cols<1>(m, k, A, lda, B + c, ldb, O + c, ldo);
}

// value, gradient (rows of length DS, padded with zeros) and Laplacian of scalar functions
struct Tri {
  int DS;
  Vec v, j, l;
  Tri(int m, int DS) : DS(DS), v(m), j(m * DS), l(m) {}
  void zero(int m) { std::fill(v.begin(), v.begin() + m, R(0)), std::fill(j.begin(), j.begin() + m * DS, R(0)), std::fill(l.begin(), l.begin() + m, R(0)); }
};
static inline void axpy(int D, R a, const R *__restrict x, R *__restrict y) {
  for (int i = 0; i < D; i += VL) st(y + i, ld(y + i) + a * ld(x + i));
}
// o[off..] = M (rows x cols) applied to t[col0..]
static void lin(const R *M, int rows, int cols, const Tri &t, int col0, Tri &o, int off = 0) {
  int D = t.DS;
  gemm(rows, cols, M, cols, &t.j[col0 * D], D, &o.j[off * D], D, D);
  for (int r = 0; r < rows; r++) {
    R v = 0, l = 0;
    for (int c = 0; c < cols; c++) v += M[r * cols + c] * t.v[col0 + c], l += M[r * cols + c] * t.l[col0 + c];
    o.v[off + r] = v, o.l[off + r] = l;
  }
}
static inline R hsum(V s) {
  R r = 0;
  for (int i = 0; i < VL; i++) r += s[i];
  return r;
}
static inline R dot(int D, const R *a, const R *b) {
  V s{};
  for (int i = 0; i < D; i += VL) s += ld(a + i) * ld(b + i);
  return hsum(s);
}
// o[oi] += s * a[ai] * b[bi]
static inline void addmul(R s, const Tri &a, int ai, const Tri &b, int bi, Tri &o, int oi) {
  int D = a.DS;
  const R *__restrict x = &a.j[ai * D], *__restrict y = &b.j[bi * D];
  R *__restrict J = &o.j[oi * D], u = s * a.v[ai], w = s * b.v[bi];
  V d{};
  for (int i = 0; i < D; i += VL) {
    V p = ld(x + i), q = ld(y + i);
    st(J + i, ld(J + i) + u * q + w * p), d += p * q;
  }
  o.v[oi] += u * b.v[bi], o.l[oi] += u * b.l[bi] + w * a.l[ai] + 2 * s * hsum(d);
}

struct Work {
  int n, D, DS, C, NC, K;
  vector<double> X, LX;
  Vec J, G, a0, a1, a2, dx, dy, B, gU, gD, LXf, nJ, w0, w1, w2;
  vector<Tri> hp, hn;
  Tri f, A, Bq, Cq, Dq, z, y, g, t1, t2, xi, m1, m2;
  Work()
      : n(S.n), D(S.D), DS(S.DS), C(S.C), NC(S.NC), K(S.K), X(D), LX(D), J(D * DS), G(D * DS), a0(n * n * NC), a1(n * n * NC), a2(n * n * NC), dx(n * n), dy(n * n), B(C * DS), gU(DS), gD(DS), LXf(DS),
        nJ(D * DS), w0(K), w1(K), w2(K), hp(n, Tri(S.H, DS)), hn(n, Tri(S.H, DS)), f(C, DS), A(16, DS), Bq(16, DS), Cq(16, DS), Dq(16, DS),
        z(S.As + S.Mv + S.Mt + S.Mx + S.H, DS), y(S.H, DS), g(S.Av, DS), t1(S.Av, DS), t2(S.Av, DS), xi(2, DS), m1(16, DS), m2(16, DS) {}
};

static double ewald(const double *x) {
  int n = S.n;
  double L = S.L * S.rs, e = 0;
  for (int i = 0; i < n; i++)
    for (int j = 0; j < i; j++) {
      double ax = x[2 * i] - x[2 * j], ay = x[2 * i + 1] - x[2 * j + 1];
      ax -= L * std::nearbyint(ax / L), ay -= L * std::nearbyint(ay / L);
      for (int p = -1; p <= 1; p++)
        for (int q = -1; q <= 1; q++) {
          double r2 = (ax + p * L) * (ax + p * L) + (ay + q * L) * (ay + q * L);
          if (S.alpha * S.alpha * r2 > 34) continue;               // erfc < 2e-16
          double r = std::sqrt(r2);
          e += std::erfc(S.alpha * r) / r;
        }
    }
  for (size_t g = 0; g < S.ew.size(); g++) {
    double c = 0, s = 0, gx = S.eg[2 * g], gy = S.eg[2 * g + 1];
#pragma omp simd reduction(+ : c, s)
    for (int i = 0; i < n; i++) {
      double f = gx * x[2 * i] + gy * x[2 * i + 1];
      c += std::cos(f), s += std::sin(f);
    }
    e += .5 * S.ew[g] * (c * c + s * s - n);
  }
  return e - S.zero * n * (n - 1) / 2 + n * S.madelung / 2;
}

static void gram(const Vec &J, Vec &G, int D, int DS) {
  for (int i = 0; i < D; i++)
    for (int j = 0; j <= i; j++) G[i * DS + j] = G[j * DS + i] = dot(DS, &J[i * DS], &J[j * DS]);
}

// log|psi|, sign, gradient (per bohr), local energy (Ha). psi = e^U D: gd is the gradient of log|D|, zn = -(lap D + 2 grad U . grad D) / (2 D), the part of the
// local energy that diverges at the zeros.
static void one(Work &w, const double *x, double *la, double *sg, double *grad, double *el, double *gd, double *zn) {
  const int n = S.n, D = S.D, DS = S.DS, C = S.C, NC = S.NC, K = S.K, As = S.As, Av = S.Av, At = S.At, H = S.H;
  const double L = S.L;
  const R Lc = S.Lc;
  double U = 0, lU = 0;
  for (int i = 0; i < D; i++) w.X[i] = x[i] / S.rs;
  std::fill(w.gU.begin(), w.gU.end(), R(0)), std::fill(w.LX.begin(), w.LX.end(), 0.), std::fill(w.J.begin(), w.J.end(), R(0));
  for (int i = 0; i < D; i++) w.J[i * DS + i] = 1;
  vector<R> co, si;
  vector<double> rc, rs_;
  for (int l = 0; l < S.layers; l++) {
    const Layer &q = S.la[l];
    for (int i = 0; i < n; i++)                                    // pair functions
      for (int j = 0; j < i; j++) {
        double bx = w.X[2 * i] - w.X[2 * j], by = w.X[2 * i + 1] - w.X[2 * j + 1];
        bx -= L * std::nearbyint(bx / L), by -= L * std::nearbyint(by / L);
        R ax = bx, ay = by;
        w.dx[i * n + j] = ax, w.dy[i * n + j] = ay, w.dx[j * n + i] = -ax, w.dy[j * n + i] = -ay;
        R r2 = ax * ax + ay * ay, r = std::sqrt(r2);
        bool same = (i < S.nup) == (j < S.nup);
        R *b0 = &w.a0[(i * n + j) * NC], *b1 = &w.a1[(i * n + j) * NC], *b2 = &w.a2[(i * n + j) * NC];
        std::fill(b0, b0 + NC, R(0)), std::fill(b1, b1 + NC, R(0)), std::fill(b2, b2 + NC, R(0));
        R s = 1 - r2 / (Lc * Lc);
        if (s > 0) {
          R c0 = s * s * s, c1 = -6 * r / (Lc * Lc) * s * s, c2 = -6 / (Lc * Lc) * s * s + 24 * r2 / (Lc * Lc * Lc * Lc) * s, ir = 1 / r, ir2 = 1 / r2;
          const R *Wk = q.W2 + (same ? 0 : K * NC);
          R *f0 = w.w0.data(), *f1 = w.w1.data(), *f2 = w.w2.data();
          const R iw = 1 / (W0 * W0);
#pragma omp simd
          for (int k = 0; k < K; k++) {
            R ck = H0 * k, m = r - ck, p = r + ck, a = std::exp(R(-.5) * iw * m * m), b = std::exp(R(-.5) * iw * p * p);
            R g = a + b, g1 = (-m * a - p * b) * iw, g2 = ((m * m * iw - 1) * a + (p * p * iw - 1) * b) * iw;
            R h1 = (g1 * c0 + g * c1) * ir, h2 = g2 * c0 + 2 * g1 * c1 + g * c2;
            f0[k] = g * c0, f1[k] = h1, f2[k] = (h2 - h1) * ir2;
          }
          for (int k = 0; k < K; k++) {
            const R *wk = Wk + k * NC, x0 = f0[k], x1 = f1[k], x2 = f2[k];
#pragma omp simd
            for (int c = 0; c < NC; c++) b0[c] += x0 * wk[c], b1[c] += x1 * wk[c], b2[c] += x2 * wk[c];
          }
          if (l == 0) {
            R F = same ? CL : CU, gam = same ? S.rs / 3 : S.rs, e = -gam * F * std::exp(-r / F), e1 = -e / F, e2 = e / (F * F);
            R q0 = e * c0 * R(.5), q1 = (e1 * c0 + e * c1) * ir * R(.5), q2 = (e2 * c0 + 2 * e1 * c1 + e * c2) * R(.5);
            b0[As] += q0, b1[As] += q1, b2[As] += (q2 - q1) * ir2;
          }
        }
        std::copy(b0, b0 + NC, &w.a0[(j * n + i) * NC]), std::copy(b1, b1 + NC, &w.a1[(j * n + i) * NC]), std::copy(b2, b2 + NC, &w.a2[(j * n + i) * NC]);
      }
    if (l) gram(w.J, w.G, D, DS);                                  // inner products of the gradients of the coordinates
    w.nJ = w.J;
    for (int k = 0; k < D; k++) w.LXf[k] = w.LX[k];
    vector<double> nX(w.X), nL(w.LX);
    if (l == 0) {                                                  // plane waves act on the bare coordinates
      int m = S.npw;
      co.resize(n * m), si.resize(n * m), rc.assign(m, 0.), rs_.assign(m, 0.);
      for (int i = 0; i < n; i++)
        for (int g = 0; g < m; g++) {
          double f = w.X[2 * i] * S.G[2 * g] + w.X[2 * i + 1] * S.G[2 * g + 1], c = std::cos(f), s = std::sin(f);
          rc[g] += c, rs_[g] += s, co[i * m + g] = c, si[i * m + g] = s;
        }
      for (int g = 0; g < m; g++) {
        double s2 = rc[g] * rc[g] + rs_[g] * rs_[g], g2 = S.G[2 * g] * S.G[2 * g] + S.G[2 * g + 1] * S.G[2 * g + 1];
        U += S.pw[g] * s2, lU += S.pw[g] * g2 * (2 * n - 2 * s2);
        for (int i = 0; i < n; i++) {
          R a = 2 * (co[i * m + g] * rs_[g] - si[i * m + g] * rc[g]) * S.pw[g];
          w.gU[2 * i] += a * S.G[2 * g], w.gU[2 * i + 1] += a * S.G[2 * g + 1];
        }
      }
    }
    const int sv = As + 1, nv = Av + 1, vy = sv + nv, tx = vy + nv, ty = tx + At;
    for (int i = 0; i < n; i++) {
      Tri &F = w.f;
      std::fill(F.v.begin(), F.v.end(), R(0)), std::fill(F.l.begin(), F.l.end(), R(0));
      R *B = w.B.data();
      std::fill(w.B.begin(), w.B.end(), R(0));
      for (int j = 0; j < n; j++) {
        if (j == i) continue;
        const R *b0 = &w.a0[(i * n + j) * NC], *b1 = &w.a1[(i * n + j) * NC], *b2 = &w.a2[(i * n + j) * NC];
        R dx = w.dx[i * n + j], dy = w.dy[i * n + j], x2 = dx * dx, y2 = dy * dy, xy = dx * dy, q1 = x2 - y2, q2 = 2 * xy;
        R pxx = 2, pyy = 2, pxy = 0;
        if (l) {
          const R *Gm = w.G.data();
          int a = 2 * i, b = 2 * j;
          pxx = Gm[a * DS + a] + Gm[b * DS + b] - 2 * Gm[a * DS + b], pyy = Gm[(a + 1) * DS + a + 1] + Gm[(b + 1) * DS + b + 1] - 2 * Gm[(a + 1) * DS + b + 1];
          pxy = 2 * (Gm[a * DS + a + 1] + Gm[b * DS + b + 1] - Gm[a * DS + b + 1] - Gm[(a + 1) * DS + b]);
        }
        auto put = [&](int c, R v, R gx, R gy, R hxx, R hyy, R hxy) {
          F.v[c] += v, F.l[c] += hxx * pxx + hyy * pyy + hxy * pxy;
          B[c * DS + 2 * j] = -gx, B[c * DS + 2 * j + 1] = -gy, B[c * DS + 2 * i] += gx, B[c * DS + 2 * i + 1] += gy;
        };
        for (int c = 0; c <= As; c++) put(c, b0[c], b1[c] * dx, b1[c] * dy, b1[c] + b2[c] * x2, b1[c] + b2[c] * y2, b2[c] * xy);
        for (int c = 0; c < nv; c++) {
          R v0 = b0[sv + c], v1 = b1[sv + c], v2 = b2[sv + c];
          put(sv + c, v0 * dx, v1 * x2 + v0, v1 * xy, v2 * x2 * dx + 3 * v1 * dx, v2 * y2 * dx + v1 * dx, v2 * x2 * dy + v1 * dy);
          put(vy + c, v0 * dy, v1 * xy, v1 * y2 + v0, v2 * x2 * dy + v1 * dy, v2 * y2 * dy + 3 * v1 * dy, v2 * xy * dy + v1 * dx);
        }
        for (int c = 0; c < At; c++) {
          R t0 = b0[sv + nv + c], t1 = b1[sv + nv + c], t2 = b2[sv + nv + c];
          put(tx + c, t0 * q1, t1 * dx * q1 + 2 * t0 * dx, t1 * dy * q1 - 2 * t0 * dy, (t1 + t2 * x2) * q1 + 4 * t1 * x2 + 2 * t0, (t1 + t2 * y2) * q1 - 4 * t1 * y2 - 2 * t0, t2 * xy * q1);
          put(ty + c, t0 * q2, t1 * dx * q2 + 2 * t0 * dy, t1 * dy * q2 + 2 * t0 * dx, (t1 + t2 * x2) * q2 + 4 * t1 * xy, (t1 + t2 * y2) * q2 + 4 * t1 * xy, t2 * xy * q2 + 2 * t1 * (x2 + y2) + 2 * t0);
        }
      }
      if (l == 0)
        F.j = w.B;
      else {
        gemm(C, D, B, DS, w.J.data(), DS, F.j.data(), DS, DS);
        for (int c = 0; c < C; c++) F.l[c] += dot(DS, B + c * DS, w.LXf.data());
      }
      U += F.v[As], lU += F.l[As];
      axpy(DS, 1, &F.j[As * DS], w.gU.data());
      Tri &z = w.z;                                                // features
      z.zero(q.nin);
      std::copy(F.v.begin(), F.v.begin() + As, z.v.begin()), std::copy(F.l.begin(), F.l.begin() + As, z.l.begin()), std::copy(F.j.begin(), F.j.begin() + As * DS, z.j.begin());
      int o = As;
      lin(q.P, S.Mv, Av, F, sv, w.A), lin(q.Q, S.Mv, Av, F, sv, w.Bq), lin(q.P, S.Mv, Av, F, vy, w.Cq), lin(q.Q, S.Mv, Av, F, vy, w.Dq);
      for (int m = 0; m < S.Mv; m++) addmul(1, w.A, m, w.Bq, m, z, o + m), addmul(1, w.Cq, m, w.Dq, m, z, o + m);
      o += S.Mv;
      lin(q.Pt, S.Mt, At, F, tx, w.A), lin(q.Qt, S.Mt, At, F, tx, w.Bq), lin(q.Pt, S.Mt, At, F, ty, w.Cq), lin(q.Qt, S.Mt, At, F, ty, w.Dq);
      for (int m = 0; m < S.Mt; m++) addmul(1, w.A, m, w.Bq, m, z, o + m), addmul(1, w.Cq, m, w.Dq, m, z, o + m);
      o += S.Mt;
      lin(q.X1, S.Mx, Av, F, sv, w.A), lin(q.X1, S.Mx, Av, F, vy, w.Bq), lin(q.X2, S.Mx, Av, F, sv, w.Cq), lin(q.X2, S.Mx, Av, F, vy, w.Dq);
      w.m1.zero(S.Mx), w.m2.zero(S.Mx);
      for (int m = 0; m < S.Mx; m++) {
        addmul(1, w.A, m, w.Cq, m, w.m1, m), addmul(-1, w.Bq, m, w.Dq, m, w.m1, m);
        addmul(1, w.A, m, w.Dq, m, w.m2, m), addmul(1, w.Bq, m, w.Cq, m, w.m2, m);
      }
      lin(q.X3, S.Mx, At, F, tx, w.A), lin(q.X3, S.Mx, At, F, ty, w.Bq);
      for (int m = 0; m < S.Mx; m++) addmul(1, w.A, m, w.m1, m, z, o + m), addmul(1, w.Bq, m, w.m2, m, z, o + m);
      o += S.Mx;
      if (l) std::copy(w.hp[i].v.begin(), w.hp[i].v.end(), z.v.begin() + o), std::copy(w.hp[i].l.begin(), w.hp[i].l.end(), z.l.begin() + o), std::copy(w.hp[i].j.begin(), w.hp[i].j.end(), z.j.begin() + o * DS);
      lin(q.W, H, q.nin, z, 0, w.y);
      Tri &h = w.hn[i];
      for (int m = 0; m < H; m++) {
        R t = std::tanh(w.y.v[m] + q.b[m]), d = 1 - t * t;
        const R *a = &w.y.j[m * DS];
        R *b = &h.j[m * DS];
        for (int k = 0; k < DS; k += VL) st(b + k, d * ld(a + k));
        h.v[m] = t, h.l[m] = d * w.y.l[m] - 2 * t * d * dot(DS, a, a);
        U += q.uh[m] * t, lU += q.uh[m] * h.l[m];
        axpy(DS, q.uh[m], b, w.gU.data());
      }
      lin(q.cv, Av, H, h, 0, w.g), lin(q.ct, Av, At, F, tx, w.t1), lin(q.ct, Av, At, F, ty, w.t2);   // displacement
      Tri &xi = w.xi;
      for (int a = 0; a < 2; a++) {
        int c = a ? vy + Av : sv + Av;
        xi.v[a] = F.v[c], xi.l[a] = F.l[c], std::copy(&F.j[c * DS], &F.j[c * DS] + DS, &xi.j[a * DS]);
      }
      for (int v = 0; v < Av; v++) {
        addmul(1, w.g, v, F, sv + v, xi, 0), addmul(1, w.t1, v, F, sv + v, xi, 0), addmul(1, w.t2, v, F, vy + v, xi, 0);
        addmul(1, w.g, v, F, vy + v, xi, 1), addmul(-1, w.t1, v, F, vy + v, xi, 1), addmul(1, w.t2, v, F, sv + v, xi, 1);
      }
      if (l == 0) {
        int m = S.npw;
        for (int g = 0; g < m; g++) {
          R gx = S.G[2 * g], gy = S.G[2 * g + 1], g2 = gx * gx + gy * gy, bx = gx * S.pwb[g], by = gy * S.pwb[g], ci = co[i * m + g], s = si[i * m + g], u = s * rc[g] - ci * rs_[g], t = ci * rc[g] + s * rs_[g];
          xi.v[0] += u * bx, xi.v[1] += u * by, xi.l[0] -= 2 * u * bx * g2, xi.l[1] -= 2 * u * by * g2;
          for (int j = 0; j < n; j++) {
            R cc = -(ci * co[j * m + g] + s * si[j * m + g]) + (j == i ? t : 0);
            xi.j[2 * j] += cc * bx * gx, xi.j[2 * j + 1] += cc * bx * gy, xi.j[DS + 2 * j] += cc * by * gx, xi.j[DS + 2 * j + 1] += cc * by * gy;
          }
        }
      }
      // smooth cap on the move
      R c2 = XCAP * XCAP, t = (xi.v[0] * xi.v[0] + xi.v[1] * xi.v[1]) / c2, qq = 1 + t * t, f = std::pow(qq, R(-.25)), f1 = R(-.5) * t * std::pow(qq, R(-1.25)), f2 = R(-.5) * std::pow(qq, R(-1.25)) + R(1.25) * t * t * std::pow(qq, R(-2.25));
      const R *ja = &xi.j[0], *jb = &xi.j[DS];
      R *ox = &w.nJ[2 * i * DS], *oy = ox + DS, xa = xi.v[0], xb = xi.v[1];
      V jj{}, d2{}, da{}, db{};
      for (int k = 0; k < DS; k += VL) {
        V a = ld(ja + k), b = ld(jb + k), dt = (2 / c2) * (xa * a + xb * b), df = f1 * dt;
        jj += a * a + b * b, d2 += dt * dt, da += a * df, db += b * df;
        st(ox + k, ld(ox + k) + f * a + xa * df), st(oy + k, ld(oy + k) + f * b + xb * df);
      }
      R lt = 2 * (xa * xi.l[0] + xb * xi.l[1] + hsum(jj)) / c2, lf = f1 * lt + f2 * hsum(d2);
      nX[2 * i] += xa * f, nX[2 * i + 1] += xb * f;
      nL[2 * i] += xi.l[0] * f + xa * lf + 2 * hsum(da), nL[2 * i + 1] += xi.l[1] * f + xb * lf + 2 * hsum(db);
    }
    w.X.swap(nX), w.J.swap(w.nJ), w.LX.swap(nL), std::swap(w.hp, w.hn);
  }
  gram(w.J, w.G, D, DS);
  double logpsi = U, sign = 1, lp = lU;                            // determinants
  vector<double> dY(D, 0.);
  for (int sp = 0; sp < 2; sp++) {
    int lo = sp ? S.nup : 0, m = sp ? n - S.nup : S.nup, nk = (m - 1) / 2;
    if (!m) continue;
    const double *k = S.k[sp].data();
    vector<double> M(m * m), Mx(m * m), My(m * m), Z(m * m, 0.), I, hx(m * m), hy(m * m), hz(m * m);
    for (int i = 0; i < m; i++) {
      M[i * m] = 1;
      for (int o = 0; o < nk; o++) {
        double kx = k[2 * o], ky = k[2 * o + 1], f = w.X[2 * (lo + i)] * kx + w.X[2 * (lo + i) + 1] * ky, c = std::cos(f), s = std::sin(f);
        int a = i * m + 1 + o, b = a + nk;
        M[a] = c, M[b] = s, Mx[a] = -s * kx, Mx[b] = c * kx, My[a] = -s * ky, My[b] = c * ky;
        hx[a] = -c * kx * kx, hx[b] = -s * kx * kx, hy[a] = -c * ky * ky, hy[b] = -s * ky * ky, hz[a] = -c * kx * ky, hz[b] = -s * kx * ky;
      }
    }
    I = M;
    for (int i = 0; i < m; i++) Z[i * m + i] = 1;                 // Gauss-Jordan with row pivots: Z = inverse of M
    for (int c = 0; c < m; c++) {
      int p = c;
      for (int r = c + 1; r < m; r++)
        if (std::fabs(I[r * m + c]) > std::fabs(I[p * m + c])) p = r;
      if (p != c) {
        for (int j = 0; j < m; j++) std::swap(I[p * m + j], I[c * m + j]), std::swap(Z[p * m + j], Z[c * m + j]);
        sign = -sign;
      }
      double v = I[c * m + c], iv = 1 / v;
      logpsi += std::log(std::fabs(v));
      if (v < 0) sign = -sign;
      for (int j = 0; j < m; j++) I[c * m + j] *= iv, Z[c * m + j] *= iv;
      for (int r = 0; r < m; r++) {
        if (r == c) continue;
        double f = I[r * m + c], *a = &I[r * m], *b = &Z[r * m];
        const double *a0 = &I[c * m], *b0 = &Z[c * m];
#pragma omp simd
        for (int j = 0; j < m; j++) a[j] -= f * a0[j], b[j] -= f * b0[j];
      }
    }
    vector<double> d1(m * m, 0.), d2(m * m, 0.);                  // d1[i][j] = sum_o dphi_o(i)/dx A[o][j]
    for (int i = 0; i < m; i++)
      for (int o = 0; o < m; o++) {
        double a = Mx[i * m + o], b = My[i * m + o], *p = &d1[i * m], *r = &d2[i * m];
        const double *zz = &Z[o * m];
#pragma omp simd
        for (int j = 0; j < m; j++) p[j] += a * zz[j], r[j] += b * zz[j];
      }
    for (int i = 0; i < m; i++) {
      int a = 2 * (lo + i);
      dY[a] = d1[i * m + i], dY[a + 1] = d2[i * m + i];
      double sx = 0, sy = 0, sz = 0;
      for (int o = 0; o < m; o++) sx += hx[i * m + o] * Z[o * m + i], sy += hy[i * m + o] * Z[o * m + i], sz += hz[i * m + o] * Z[o * m + i];
      lp += dY[a] * w.LX[a] + dY[a + 1] * w.LX[a + 1] + sx * w.G[a * DS + a] + sy * w.G[(a + 1) * DS + a + 1] + 2 * sz * w.G[a * DS + a + 1];
      for (int j = 0; j < m; j++) {
        int b = 2 * (lo + j);
        lp -= d1[i * m + j] * d1[j * m + i] * w.G[a * DS + b] + d2[i * m + j] * d2[j * m + i] * w.G[(a + 1) * DS + b + 1] + d1[i * m + j] * d2[j * m + i] * w.G[a * DS + b + 1] +
              d2[i * m + j] * d1[j * m + i] * w.G[(a + 1) * DS + b];
      }
    }
  }
  std::fill(w.gD.begin(), w.gD.end(), R(0));
  for (int k = 0; k < D; k++) axpy(DS, R(dY[k]), &w.J[k * DS], w.gD.data());
  double g2 = 0, zz = lp - lU;
  for (int k = 0; k < D; k++) {
    double a = w.gU[k], b = w.gD[k];
    g2 += (a + b) * (a + b), zz += b * (b + 2 * a), grad[k] = (a + b) / S.rs;
    if (gd) gd[k] = b / S.rs;
  }
  if (zn) *zn = -.5 * zz / (S.rs * S.rs);
  *la = logpsi, *sg = sign, *el = -.5 * (lp + g2) / (S.rs * S.rs) + ewald(x);
}

extern "C" void evaluate(int nw, const double *x, double *la, double *sg, double *g, double *e, double *gd, double *zn) {
#pragma omp parallel
  {
    Work w;
#pragma omp for schedule(dynamic, 1)
    for (int i = 0; i < nw; i++) one(w, x + i * S.D, la + i, sg + i, g + i * S.D, e + i, gd ? gd + i * S.D : nullptr, zn ? zn + i : nullptr);
  }
}
