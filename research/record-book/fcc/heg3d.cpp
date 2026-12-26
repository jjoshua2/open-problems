// VMC and fixed-node DMC of the 3D electron gas, periodic or antiperiodic along each cell vector (both keep the state
// real). Trial state: plane-wave determinants (closed shells) times an RPA (Gaskell) pair factor. Purpose: check
// published energies of the same cells, so the nodes are the plain plane-wave nodes. Usage: heg3d lattice(sc|fcc) nu nd
// rs walkers vmc_steps dmc_eq dmc_steps dt_vmc dt_dmc seed [a1 a2 a3] a1 a2 a3: 1 = antiperiodic along that cell
// vector, 0 = periodic (default 0 0 0, the Gamma point)
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <string>
#include <algorithm>
#include <random>
#include <omp.h>
using namespace std;
typedef vector<double> vd;
static const double PI = M_PI;
struct Rng { // xoshiro256+
  unsigned long s[4];
  static unsigned long rotl(unsigned long x, int k) { return (x << k) | (x >> (64 - k)); }
  void seed(unsigned long z) {
    for (int i = 0; i < 4; i++) {
      z += 0x9e3779b97f4a7c15UL;
      unsigned long x = z;
      x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9UL;
      x = (x ^ (x >> 27)) * 0x94d049bb133111ebUL;
      s[i] = x ^ (x >> 31);
    }
  }
  double u() {
    unsigned long r = s[0] + s[3], t = s[1] << 17;
    s[2] ^= s[0];
    s[3] ^= s[1];
    s[1] ^= s[2];
    s[0] ^= s[3];
    s[2] ^= t;
    s[3] = rotl(s[3], 45);
    return (r >> 11) * 0x1.0p-53;
  }
  double g() {
    double a = u(), b = u();
    return sqrt(-2 * log(1 - a)) * cos(2 * PI * b);
  }
};
int N, Ns[2], Nmax;
double rs, V, acell, rc, kapE, kapJ;
bool fcc;
double A[3][3], B[3][3];
struct KS {
  vector<int> n1, n2, n3;
  vd kx, ky, kz, c;
  int m;
}; // half sets of reciprocal vectors
KS ko[2], ke, kj;
int nmax = 0;
int tw[3] = {0, 0, 0}, o0 = 1; // o0=1: orbital 0 is the constant (Gamma), 0: all orbitals are cos,sin pairs
int NT = 6000;
vd uT, duT, luT; // pair factor: u, u'/r, laplacian on a grid of r
void minimg(double &x, double &y, double &z) {
  if (!fcc) {
    x -= acell * rint(x / acell);
    y -= acell * rint(y / acell);
    z -= acell * rint(z / acell);
    return;
  }
  double h = acell / 2, a = x / h, b = y / h, c = z / h;
  double ra = rint(a), rb = rint(b), rcc = rint(c);
  double da = a - ra, db = b - rb, dc = c - rcc;
  if (((long)(ra + rb + rcc)) & 1) {
    double fa = fabs(da), fb = fabs(db), fc = fabs(dc);
    if (fa >= fb && fa >= fc) da -= da > 0 ? 1 : -1;
    else if (fb >= fc) db -= db > 0 ? 1 : -1;
    else dc -= dc > 0 ? 1 : -1;
  }
  x = da * h;
  y = db * h;
  z = dc * h;
}
void addk(KS &S, int i, int j, int k, double c) {
  S.n1.push_back(i);
  S.n2.push_back(j);
  S.n3.push_back(k);
  S.kx.push_back(.5 * (i * B[0][0] + j * B[1][0] + k * B[2][0]));
  S.ky.push_back(.5 * (i * B[0][1] + j * B[1][1] + k * B[2][1]));
  S.kz.push_back(.5 * (i * B[0][2] + j * B[1][2] + k * B[2][2]));
  S.c.push_back(c); // indices count half reciprocal vectors
  nmax = max(nmax, max(abs(i), max(abs(j), abs(k))));
}
double kF(int s) { return cbrt(6 * PI * PI * Ns[s] / V); }
double S0(double k) {
  double t = 0;
  for (int s = 0; s < 2; s++)
    if (Ns[s]) {
      double x = k / (2 * kF(s));
      t += Ns[s] * (x < 1 ? 1.5 * x - 0.5 * x * x * x : 1.0);
    }
  return t / N;
}
double uk(double k) {
  double n = N / V, s = 1 / S0(k);
  return (-s + sqrt(s * s + 16 * PI * n / (k * k * k * k))) / (2 * n);
}
void setup() {
  V = 4 * PI / 3 * rs * rs * rs * N;
  fcc ? acell = cbrt(4 * V) : acell = cbrt(V);
  if (fcc) {
    double h = acell / 2;
    double T[3][3] = {{0, h, h}, {h, 0, h}, {h, h, 0}};
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < 3; j++) A[i][j] = T[i][j];
    rc = acell / (2 * sqrt(2.));
  } else {
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < 3; j++) A[i][j] = i == j ? acell : 0;
    rc = acell / 2;
  }
  auto cr = [&](int i, int j, double *o) {
    o[0] = A[i][1] * A[j][2] - A[i][2] * A[j][1];
    o[1] = A[i][2] * A[j][0] - A[i][0] * A[j][2];
    o[2] = A[i][0] * A[j][1] - A[i][1] * A[j][0];
  };
  double c[3];
  for (int i = 0; i < 3; i++) {
    cr((i + 1) % 3, (i + 2) % 3, c);
    double v = A[i][0] * c[0] + A[i][1] * c[1] + A[i][2] * c[2];
    for (int j = 0; j < 3; j++) B[i][j] = 2 * PI * c[j] / v;
  }
  kapE = 3.7 / rc;
  kapJ = 2.3 / rc;
  double kcE = 2 * kapE * 3.7, kcJ = 2 * kapJ * 2.3;
  int m = 14;
  struct T {
    double k2;
    int a, b, c;
  };
  vector<T> L;
  for (int i = -m; i <= m; i++)
    for (int j = -m; j <= m; j++)
      for (int k = -m; k <= m; k++) {
        if (!(i > 0 || (i == 0 && (j > 0 || (j == 0 && k >= 0))))) continue;
        double x = i * B[0][0] + j * B[1][0] + k * B[2][0], y = i * B[0][1] + j * B[1][1] + k * B[2][1],
               z = i * B[0][2] + j * B[1][2] + k * B[2][2];
        L.push_back({x * x + y * y + z * z, i, j, k});
      }
  sort(L.begin(), L.end(), [](const T &a, const T &b) { return a.k2 < b.k2; });
  vector<T> O;
  for (int i = -2 * m; i <= 2 * m; i++)
    for (int j = -2 * m; j <= 2 * m; j++)
      for (int k = -2 * m; k <= 2 * m; k++) {
        if ((i - tw[0]) % 2 || (j - tw[1]) % 2 || (k - tw[2]) % 2) continue;
        if (!(i > 0 || (i == 0 && (j > 0 || (j == 0 && k >= 0))))) continue;
        double x = .5 * (i * B[0][0] + j * B[1][0] + k * B[2][0]), y = .5 * (i * B[0][1] + j * B[1][1] + k * B[2][1]),
               z = .5 * (i * B[0][2] + j * B[1][2] + k * B[2][2]);
        O.push_back({x * x + y * y + z * z, i, j, k});
      }
  sort(O.begin(), O.end(), [](const T &a, const T &b) { return a.k2 < b.k2; });
  o0 = (tw[0] || tw[1] || tw[2]) ? 0 : 1;
  for (int s = 0; s < 2; s++) {
    int cnt = 0;
    double last = 0;
    for (auto &t : O) {
      if (cnt >= Ns[s]) {
        if (cnt && t.k2 - last < 1e-9 * (1 + last)) {
          fprintf(stderr, "open shell at %d\n", Ns[s]);
          exit(1);
        }
        break;
      }
      addk(ko[s], t.a, t.b, t.c, t.k2);
      last = t.k2;
      cnt += t.k2 < 1e-12 ? 1 : 2;
    }
    if (cnt != Ns[s]) {
      fprintf(stderr, "open shell %d %d\n", Ns[s], cnt);
      exit(1);
    }
    ko[s].m = ko[s].n1.size();
  }
  for (auto &t : L) {
    if (t.k2 < 1e-12) continue;
    double k = sqrt(t.k2);
    if (k < kcE) addk(ke, 2 * t.a, 2 * t.b, 2 * t.c, 4 * PI / V * exp(-t.k2 / 4 / kapE / kapE) / t.k2);
    if (k < kcJ) addk(kj, 2 * t.a, 2 * t.b, 2 * t.c, uk(k) * exp(-t.k2 / 4 / kapJ / kapJ) / V);
  }
  ke.m = ke.n1.size();
  kj.m = kj.n1.size();
  // short-range part of the pair factor by numerical transform; smoothly cut at rc
  uT.assign(NT + 2, 0);
  duT = uT;
  luT = uT;
  double kf = kF(0);
  int nk = 60000;
  double kmx = 300 * kf, dk = kmx / nk;
  vd K(nk), F(nk);
  for (int i = 0; i < nk; i++) {
    K[i] = (i + 0.5) * dk;
    double k = K[i];
    F[i] = dk * k * k * uk(k) * (1 - exp(-k * k / 4 / kapJ / kapJ)) / (2 * PI * PI);
  }
  vd u(NT + 2), d(NT + 2), l(NT + 2);
#pragma omp parallel for
  for (int q = 0; q <= NT; q++) {
    double r = max(q * rc / NT, 1e-4 * rc), a = 0, b = 0, g = 0;
    for (int i = 0; i < nk; i++) {
      double x = K[i] * r, sn = sin(x), cs = cos(x), j = sn / x;
      a += F[i] * j;
      b += F[i] * (cs - j) / r;
      g += -F[i] * K[i] * K[i] * j;
    }
    u[q] = a;
    d[q] = b;
    l[q] = g;
  }
  double uc = u[NT], dc = d[NT];
  for (int q = 0; q <= NT; q++) {
    double r = max(q * rc / NT, 1e-4 * rc);
    uT[q] = u[q] - uc - dc * (r * r - rc * rc) / (2 * rc);
    duT[q] = (d[q] - dc * r / rc) / r;
    luT[q] = l[q] - 3 * dc / rc;
  }
  // the transform is cut at kmax: fix the laplacian near contact with the exact cusp form u'=-1/2
}
struct Ph {
  vector<double> c, s;
};                                                     // phases of the three basis vectors
void phases(const double *r, double *pc, double *ps) { // [3][2*nmax+1]
  int w = 2 * nmax + 1;
  for (int d = 0; d < 3; d++) {
    double t = .5 * (B[d][0] * r[0] + B[d][1] * r[1] + B[d][2] * r[2]);
    double c = cos(t), s = sin(t);
    double *C = pc + d * w + nmax, *S = ps + d * w + nmax;
    C[0] = 1;
    S[0] = 0;
    for (int i = 1; i <= nmax; i++) {
      C[i] = C[i - 1] * c - S[i - 1] * s;
      S[i] = S[i - 1] * c + C[i - 1] * s;
      C[-i] = C[i];
      S[-i] = -S[i];
    }
  }
}
void ek(const KS &K, const double *pc, const double *ps, double *__restrict c, double *__restrict s) {
  int w = 2 * nmax + 1;
  const double *c1 = pc + nmax, *c2 = c1 + w, *c3 = c2 + w, *s1 = ps + nmax, *s2 = s1 + w, *s3 = s2 + w;
  const int *a = K.n1.data(), *b = K.n2.data(), *d = K.n3.data();
#pragma omp simd
  for (int i = 0; i < K.m; i++) {
    double x = c1[a[i]] * c2[b[i]] - s1[a[i]] * s2[b[i]], y = c1[a[i]] * s2[b[i]] + s1[a[i]] * c2[b[i]];
    c[i] = x * c3[d[i]] - y * s3[d[i]];
    s[i] = x * s3[d[i]] + y * c3[d[i]];
  }
}
struct W {
  vd r, Q[2], rc_, rs_;
  vd ec, es;
  double E, T, U, w;
  Rng g;
};
// orbitals and gradients: at Gamma phi_0=1, then cos,sin pairs
void orb(int s, const double *c, const double *sn, double *__restrict f, double *__restrict gx, double *__restrict gy,
         double *__restrict gz) {
  const KS &K = ko[s];
  if (o0) {
    f[0] = 1;
    gx[0] = gy[0] = gz[0] = 0;
  }
#pragma omp simd
  for (int i = o0; i < K.m; i++) {
    int a = 2 * i - o0;
    f[a] = c[i];
    f[a + 1] = sn[i];
    gx[a] = -K.kx[i] * sn[i];
    gy[a] = -K.ky[i] * sn[i];
    gz[a] = -K.kz[i] * sn[i];
    gx[a + 1] = K.kx[i] * c[i];
    gy[a + 1] = K.ky[i] * c[i];
    gz[a + 1] = K.kz[i] * c[i];
  }
}
double inv(vd &M, int n) { // in-place inverse, returns log|det|
  vector<int> p(n);
  double ld = 0;
  vd col(n);
  for (int k = 0; k < n; k++) {
    int q = k;
    double b = fabs(M[k * n + k]);
    for (int i = k + 1; i < n; i++)
      if (fabs(M[i * n + k]) > b) {
        b = fabs(M[i * n + k]);
        q = i;
      }
    p[k] = q;
    if (q != k)
      for (int j = 0; j < n; j++) swap(M[k * n + j], M[q * n + j]);
    double d = M[k * n + k];
    ld += log(fabs(d));
    M[k * n + k] = 1;
    double id = 1 / d;
    for (int j = 0; j < n; j++) M[k * n + j] *= id;
    for (int i = 0; i < n; i++)
      if (i != k) {
        double f = M[i * n + k];
        M[i * n + k] = 0;
        double *a = &M[i * n], *b2 = &M[k * n];
#pragma omp simd
        for (int j = 0; j < n; j++) a[j] -= f * b2[j];
      }
  }
  for (int k = n - 1; k >= 0; k--)
    if (p[k] != k)
      for (int i = 0; i < n; i++) swap(M[i * n + k], M[i * n + p[k]]);
  return ld;
}
struct Tmp {
  vd pc, ps, c, s, f, gx, gy, gz, jc, js, ec, es;
  Tmp() {
    int w = 2 * nmax + 1;
    pc.resize(3 * w);
    ps.resize(3 * w);
    int m = max(max(ko[0].m, ko[1].m), max(ke.m, kj.m));
    c.resize(m);
    s.resize(m);
    f.resize(Nmax + 2);
    gx = gy = gz = f;
    jc.resize(kj.m);
    js.resize(kj.m);
    ec.resize(ke.m);
    es.resize(ke.m);
  }
};
void fresh(W &w, Tmp &t) { // inverse matrices and density waves from scratch
  w.rc_.assign(kj.m, 0);
  w.rs_.assign(kj.m, 0);
  w.ec.resize(N * kj.m);
  w.es.resize(N * kj.m);
  for (int s = 0, o = 0; s < 2; o += Ns[s], s++) {
    int n = Ns[s];
    if (!n) continue;
    vd M(n * n);
    for (int i = 0; i < n; i++) {
      phases(&w.r[3 * (o + i)], t.pc.data(), t.ps.data());
      ek(ko[s], t.pc.data(), t.ps.data(), t.c.data(), t.s.data());
      orb(s, t.c.data(), t.s.data(), t.f.data(), t.gx.data(), t.gy.data(), t.gz.data());
      for (int j = 0; j < n; j++) M[i * n + j] = t.f[j];
      double *c = &w.ec[(o + i) * kj.m], *sn = &w.es[(o + i) * kj.m];
      ek(kj, t.pc.data(), t.ps.data(), c, sn);
      for (int k = 0; k < kj.m; k++) {
        w.rc_[k] += c[k];
        w.rs_[k] += sn[k];
      }
    }
    inv(M, n);
    w.Q[s].resize(n * n);
    for (int i = 0; i < n; i++)
      for (int j = 0; j < n; j++) w.Q[s][i * n + j] = M[j * n + i];
  }
}
void jsr(const W &w, int i, const double *x, double &u, double *g,
         double *lap) { // short-range pair sum of electron i at x
  double uu = 0, gx = 0, gy = 0, gz = 0, ll = 0;
  double h = NT / rc;
  const double *r = w.r.data();
  for (int j = 0; j < N; j++) {
    if (j == i) continue;
    double a = x[0] - r[3 * j], b = x[1] - r[3 * j + 1], c = x[2] - r[3 * j + 2];
    minimg(a, b, c);
    double d2 = a * a + b * b + c * c;
    if (d2 >= rc * rc) continue;
    double q = sqrt(d2) * h;
    int k = (int)q;
    double f = q - k;
    uu += uT[k] + f * (uT[k + 1] - uT[k]);
    double du = duT[k] + f * (duT[k + 1] - duT[k]);
    gx += du * a;
    gy += du * b;
    gz += du * c;
    if (lap) ll += luT[k] + f * (luT[k + 1] - luT[k]);
  }
  u = uu;
  g[0] = -gx;
  g[1] = -gy;
  g[2] = -gz;
  if (lap) *lap = -ll;
}
double energy(W &w, Tmp &t) { // local energy
  double kin = 0;
  double c2 = 0;
  vd RC(ke.m, 0.0), RS(ke.m, 0.0);
  for (int s = 0, o = 0; s < 2; o += Ns[s], s++) {
    int n = Ns[s];
    for (int i = 0; i < n; i++) {
      int e = o + i;
      const double *x = &w.r[3 * e];
      phases(x, t.pc.data(), t.ps.data());
      ek(ko[s], t.pc.data(), t.ps.data(), t.c.data(), t.s.data());
      orb(s, t.c.data(), t.s.data(), t.f.data(), t.gx.data(), t.gy.data(), t.gz.data());
      const double *q = &w.Q[s][i * n];
      double gx = 0, gy = 0, gz = 0, lp = 0;
      const KS &K = ko[s];
      for (int j = 0; j < n; j++) {
        gx += q[j] * t.gx[j];
        gy += q[j] * t.gy[j];
        gz += q[j] * t.gz[j];
      }
      for (int j = o0; j < K.m; j++)
        lp -= K.c[j] * (q[2 * j - o0] * t.f[2 * j - o0] + q[2 * j - o0 + 1] * t.f[2 * j - o0 + 1]);
      double u, g[3], l;
      jsr(w, e, x, u, g, &l);
      const double *c = &w.ec[e * kj.m], *sn = &w.es[e * kj.m];
      for (int k = 0; k < kj.m; k++) {
        double a = 2 * kj.c[k] * (w.rs_[k] * c[k] - w.rc_[k] * sn[k]);
        g[0] -= a * kj.kx[k];
        g[1] -= a * kj.ky[k];
        g[2] -= a * kj.kz[k];
        double k2 = kj.kx[k] * kj.kx[k] + kj.ky[k] * kj.ky[k] + kj.kz[k] * kj.kz[k];
        l -= 2 * kj.c[k] * k2 * (1 - (w.rc_[k] * c[k] + w.rs_[k] * sn[k]));
      }
      kin += -0.5 * (lp + 2 * (gx * g[0] + gy * g[1] + gz * g[2]) + l + g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
      ek(ke, t.pc.data(), t.ps.data(), t.ec.data(), t.es.data());
      for (int k = 0; k < ke.m; k++) {
        RC[k] += t.ec[k];
        RS[k] += t.es[k];
      }
      for (int j = 0; j < e; j++) {
        double a = x[0] - w.r[3 * j], b = x[1] - w.r[3 * j + 1], d = x[2] - w.r[3 * j + 2];
        minimg(a, b, d);
        double r = sqrt(a * a + b * b + d * d);
        if (r < rc) c2 += erfc(kapE * r) / r;
      }
    }
  }
  double kk = 0;
  for (int k = 0; k < ke.m; k++) kk += ke.c[k] * (RC[k] * RC[k] + RS[k] * RS[k]);
  w.U = c2 + kk - kapE * N / sqrt(PI) - PI * N * (double)N / (2 * V * kapE * kapE);
  w.T = kin;
  return w.E = w.U + w.T;
}
// one sweep of single-electron drift-diffusion moves. dmc: reject node crossings. returns acceptance; a2 accumulates
// accepted/proposed diffusion
void sweep(W &w, Tmp &t, double dt, bool dmc, double &acc, double &na, double &d2a, double &d2p) {
  double sd = sqrt(dt);
  for (int s = 0, o = 0; s < 2; o += Ns[s], s++) {
    int n = Ns[s];
    for (int i = 0; i < n; i++) {
      int e = o + i;
      double *x = &w.r[3 * e];
      double *q = &w.Q[s][i * n];
      double *c0 = &w.ec[e * kj.m], *s0 = &w.es[e * kj.m];
      auto lim = [&](const double *v, double *d) {
        double v2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
        double f = v2 * dt > 1e-12 ? (-1 + sqrt(1 + 2 * v2 * dt)) / (v2 * dt) : 1;
        for (int a = 0; a < 3; a++) d[a] = v[a] * f * dt;
      };
      // old gradient
      phases(x, t.pc.data(), t.ps.data());
      ek(ko[s], t.pc.data(), t.ps.data(), t.c.data(), t.s.data());
      orb(s, t.c.data(), t.s.data(), t.f.data(), t.gx.data(), t.gy.data(), t.gz.data());
      double g0[3] = {0, 0, 0};
      {
        double a = 0, b = 0, c = 0;
#pragma omp simd reduction(+ : a, b, c)
        for (int j = 0; j < n; j++) {
          a += q[j] * t.gx[j];
          b += q[j] * t.gy[j];
          c += q[j] * t.gz[j];
        }
        g0[0] = a;
        g0[1] = b;
        g0[2] = c;
      }
      double u0, gj[3];
      jsr(w, e, x, u0, gj, 0);
      for (int k = 0; k < kj.m; k++) {
        double a = 2 * kj.c[k] * (w.rs_[k] * c0[k] - w.rc_[k] * s0[k]);
        gj[0] -= a * kj.kx[k];
        gj[1] -= a * kj.ky[k];
        gj[2] -= a * kj.kz[k];
      }
      for (int a = 0; a < 3; a++) g0[a] += gj[a];
      double d0[3];
      lim(g0, d0);
      double y[3], ch[3];
      double c2 = 0;
      for (int a = 0; a < 3; a++) {
        ch[a] = sd * w.g.g();
        c2 += ch[a] * ch[a];
        y[a] = x[a] + d0[a] + ch[a];
      }
      phases(y, t.pc.data(), t.ps.data());
      ek(ko[s], t.pc.data(), t.ps.data(), t.c.data(), t.s.data());
      orb(s, t.c.data(), t.s.data(), t.f.data(), t.gx.data(), t.gy.data(), t.gz.data());
      double R = 0, a1 = 0, b1 = 0, cc1 = 0;
#pragma omp simd reduction(+ : R, a1, b1, cc1)
      for (int j = 0; j < n; j++) {
        R += q[j] * t.f[j];
        a1 += q[j] * t.gx[j];
        b1 += q[j] * t.gy[j];
        cc1 += q[j] * t.gz[j];
      }
      double dd = 0;
      for (int a = 0; a < 3; a++) dd += (d0[a] + ch[a]) * (d0[a] + ch[a]);
      d2p += dd;
      na += 1;
      if (dmc && R <= 0) continue;
      double g1[3] = {a1 / R, b1 / R, cc1 / R}, u1;
      jsr(w, e, y, u1, gj, 0);
      ek(kj, t.pc.data(), t.ps.data(), t.jc.data(), t.js.data());
      double dJ = -(u1 - u0);
      for (int k = 0; k < kj.m; k++) {
        double nc = w.rc_[k] - c0[k] + t.jc[k], ns = w.rs_[k] - s0[k] + t.js[k];
        dJ -= kj.c[k] * (nc * nc + ns * ns - w.rc_[k] * w.rc_[k] - w.rs_[k] * w.rs_[k]);
        double a = 2 * kj.c[k] * (ns * t.jc[k] - nc * t.js[k]);
        gj[0] -= a * kj.kx[k];
        gj[1] -= a * kj.ky[k];
        gj[2] -= a * kj.kz[k];
      }
      for (int a = 0; a < 3; a++) g1[a] += gj[a];
      double d1[3];
      lim(g1, d1);
      double b2 = 0;
      for (int a = 0; a < 3; a++) {
        double z = x[a] - y[a] - d1[a];
        b2 += z * z;
      }
      double lp = 2 * log(fabs(R)) + 2 * dJ - (b2 - c2) / (2 * dt);
      if (lp < 0 && w.g.u() >= exp(lp)) continue;
      acc += 1;
      d2a += dd;
      for (int a = 0; a < 3; a++) x[a] = y[a];
      for (int k = 0; k < kj.m; k++) {
        w.rc_[k] += t.jc[k] - c0[k];
        w.rs_[k] += t.js[k] - s0[k];
        c0[k] = t.jc[k];
        s0[k] = t.js[k];
      }
      double iR = 1 / R;
      const double *f = t.f.data();
      for (int l = 0; l < n; l++) {
        if (l == i) continue;
        double *z = &w.Q[s][l * n], h = 0;
#pragma omp simd reduction(+ : h)
        for (int j = 0; j < n; j++) h += f[j] * z[j];
        h *= iR;
#pragma omp simd
        for (int j = 0; j < n; j++) z[j] -= h * q[j];
      }
      for (int j = 0; j < n; j++) q[j] *= iR;
    }
  }
}
void blockstat(const vd &x, double &m, double &s) {
  int n = x.size();
  m = 0;
  for (double v : x) m += v;
  m /= n;
  double best = 0;
  for (int b = 1; b <= n / 8; b *= 2) {
    int k = n / b;
    double v = 0;
    for (int i = 0; i < k; i++) {
      double y = 0;
      for (int j = 0; j < b; j++) y += x[i * b + j];
      y /= b;
      v += (y - m) * (y - m);
    }
    best = max(best, sqrt(v / k / (k - 1)));
  }
  s = best;
}
int main(int ac, char **av) {
  fcc = string(av[1]) == "fcc";
  Ns[0] = atoi(av[2]);
  Ns[1] = atoi(av[3]);
  rs = atof(av[4]);
  int M = atoi(av[5]), nv = atoi(av[6]), ne = atoi(av[7]), nd = atoi(av[8]);
  double dv = atof(av[9]), dt = atof(av[10]);
  unsigned long seed = strtoul(av[11], 0, 10);
  if (ac > 14)
    for (int a = 0; a < 3; a++) tw[a] = atoi(av[12 + a]);
  N = Ns[0] + Ns[1];
  Nmax = max(Ns[0], Ns[1]);
  setup();
  double tf = 0;
  for (int s = 0; s < 2; s++)
    for (int i = 0; i < ko[s].m; i++) tf += ko[s].c[i] * (ko[s].c[i] < 1e-12 ? 0 : 1);
  printf("# antiperiodic %d %d %d  free-electron kinetic energy %.3f uHa per electron\n", tw[0], tw[1], tw[2],
         1e6 * tf / N);
  printf("# %s N=%d (%d,%d) rs %g V %.6g rc %.4g kvec orb %d %d ewald %d jast %d\n", av[1], N, Ns[0], Ns[1], rs, V, rc,
         ko[0].m, ko[1].m, ke.m, kj.m);
  vector<W> w(M);
  vector<Tmp> t(omp_get_max_threads());
#pragma omp parallel for schedule(dynamic)
  for (int m = 0; m < M; m++) {
    w[m].g.seed(seed * 1000003UL + m);
    w[m].r.resize(3 * N);
    for (int i = 0; i < N; i++) {
      double f[3] = {w[m].g.u(), w[m].g.u(), w[m].g.u()};
      for (int a = 0; a < 3; a++) w[m].r[3 * i + a] = f[0] * A[0][a] + f[1] * A[1][a] + f[2] * A[2][a];
    }
    fresh(w[m], t[omp_get_thread_num()]);
    w[m].w = 1;
  }
  double t0 = omp_get_wtime();
  vd ev;
  double s2 = 0, m1 = 0;
  long cnt = 0;
  double acc = 0, na = 0, da = 0, dp = 0;
  int warm = nv / 3;
  for (int k = 0; k < nv; k++) {
    double e = 0;
    double A1 = 0, N1 = 0, D1 = 0, P1 = 0;
    vd en(M);
#pragma omp parallel for schedule(dynamic) reduction(+ : e, A1, N1, D1, P1)
    for (int m = 0; m < M; m++) {
      Tmp &T = t[omp_get_thread_num()];
      if (k % 40 == 39) fresh(w[m], T);
      sweep(w[m], T, dv, false, A1, N1, D1, P1);
      en[m] = energy(w[m], T);
      e += en[m];
    }
    if (k >= warm) {
      ev.push_back(e / M / N);
      for (double x : en) {
        m1 += x;
        s2 += x * x;
        cnt++;
      }
      acc += A1;
      na += N1;
    }
    if (k % std::max(1, nv / 10) == 0) {
      printf("vmc %d E/N %.3f uHa\n", k, 1e6 * e / M / N);
      fflush(stdout);
    }
  }
  double mv, sv;
  blockstat(ev, mv, sv);
  m1 /= cnt;
  double var = s2 / cnt - m1 * m1;
  printf("VMC E/N %.3f +- %.3f uHa  var/N %.4g Ha^2  acc %.4f  time %.0f s\n", 1e6 * mv, 1e6 * sv, var / N, acc / na,
         omp_get_wtime() - t0);
  fflush(stdout);
#pragma omp parallel for schedule(dynamic)
  for (int m = 0; m < M; m++) {
    Tmp &T = t[omp_get_thread_num()];
    fresh(w[m], T);
    energy(w[m], T);
  }
  double Eb = mv * N, ET = Eb;
  vd ed;
  vector<double> lw;
  acc = na = da = dp = 0;
  const int L = 12;
  vd hist;
  double cut = 0.2 * sqrt(N / dt);
  vd pure;
  double teff = dt;
  for (int k = 0; k < ne + nd; k++) {
    double A1 = 0, N1 = 0, D1 = 0, P1 = 0;
    vector<double> ww(M);
#pragma omp parallel for schedule(dynamic) reduction(+ : A1, N1, D1, P1)
    for (int m = 0; m < M; m++) {
      Tmp &T = t[omp_get_thread_num()];
      if (k % 40 == 39) fresh(w[m], T);
      double E0 = w[m].E;
      double a = 0, b = 0, c = 0, d = 0;
      sweep(w[m], T, dt, true, a, b, c, d);
      double E1 = energy(w[m], T);
      A1 += a;
      N1 += b;
      D1 += c;
      P1 += d;
      auto cl = [&](double E) {
        double x = E - Eb;
        return x > cut ? cut : (x < -cut ? -cut : x);
      };
      ww[m] = exp(-teff * (0.5 * (cl(E0) + cl(E1)) + Eb - ET));
    }
    da += D1;
    dp += P1;
    acc += A1;
    na += N1;
    teff = dt * da / dp;
    double sw = 0, se = 0;
    for (int m = 0; m < M; m++) {
      sw += ww[m];
      se += ww[m] * w[m].E;
    }
    double Em = se / sw;
    lw.push_back(log(sw / M));
    // global weight over the last L steps removes the population-control bias
    double g = 0;
    for (int j = max(0, (int)lw.size() - L); j < (int)lw.size(); j++) g += lw[j];
    if (k >= ne) {
      ed.push_back(Em / N);
      hist.push_back(g);
    }
    if (k < ne) {
      Eb = 0.9 * Eb + 0.1 * Em;
      ET = Eb;
    }
    if (k % std::max(1, (ne + nd) / 12) == 0) {
      printf("dmc %d E/N %.3f uHa  W %.4f\n", k, 1e6 * Em / N, sw / M);
      fflush(stdout);
    }
    // systematic resampling to M equal walkers
    vector<int> pick(M);
    double u = w[0].g.u(), cum = 0;
    int j = 0;
    for (int m = 0; m < M; m++) {
      cum += ww[m] * M / sw;
      while (j < M && u + j < cum) {
        pick[j] = m;
        j++;
      }
    }
    while (j < M) pick[j++] = M - 1;
    vector<int> cnt2(M, 0);
    for (int m : pick) cnt2[m]++;
    vector<int> freeS;
    for (int m = 0; m < M; m++)
      if (!cnt2[m]) freeS.push_back(m);
    int q = 0;
    vector<pair<int, int>> cp;
    for (int m = 0; m < M; m++)
      while (cnt2[m] > 1) {
        cp.push_back({m, freeS[q++]});
        cnt2[m]--;
      }
#pragma omp parallel for schedule(dynamic)
    for (int x = 0; x < (int)cp.size(); x++) {
      int a = cp[x].first, b = cp[x].second;
      Rng g = w[b].g;
      w[b] = w[a];
      w[b].g = g;
    }
  }
  double md, sd;
  blockstat(ed, md, sd);
  double num = 0, den = 0;
  double hm = 0;
  for (double h : hist) hm += h;
  hm /= hist.size();
  for (size_t i = 0; i < ed.size(); i++) {
    double g = exp(hist[i] - hm);
    num += g * ed[i];
    den += g;
  }
  printf("DMC E/N %.3f +- %.3f uHa  (global-weighted %.3f)  acc %.5f teff/dt %.4f  dt %g walkers %d steps %d  time "
         "%.0f s\n",
         1e6 * md, 1e6 * sd, 1e6 * num / den, acc / na, teff / dt, dt, M, nd, omp_get_wtime() - t0);
}
