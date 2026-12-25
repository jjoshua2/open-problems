#pragma once
// Homogeneous electron gas in a cell of cubic symmetry (sc, bcc, fcc) at the Gamma point, closed shells.
// Lengths in units of rs, H = -lap/(2 rs^2) + V/rs (Hartree). a: edge of the cube that holds 1, 2 or 4 cells; wave vectors: 2 pi/a (h,k,l).
#include <vector>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <algorithm>
#include <array>
#include <random>
#include <string>
typedef double D;
typedef std::vector<D> V;
const D PI = 3.14159265358979323846;
typedef std::array<int, 3> I3;
struct Group {
  std::string name;
  int types, stars, off;
};  // parameters: name, types (0 like, 1 unlike spins), stars
struct Gas {
  int n[2], o[2], N;
  D rs, L, l0, kap, vself;
  int gmax, cn = 1;
  std::string lat;  // L: edge a of the cube, l0: cube root of the volume, cn: cells in the cube
  std::vector<int> gx, gy, gz, st, first;
  V Gx, Gy, Gz, G2;
  int nst;  // half of the reciprocal vectors, sorted into stars
  std::vector<int> ex, ey, ez;
  V ew;
  int emax;
  std::vector<int> okx[2], oky[2], okz[2];  // Ewald; orbitals (half set without k=0)
  struct Lift {
    int K, k, L, l, cL, c, t1, t2;
    D w;
  };  // k -> K in determinant t1, l -> L in determinant t2; c: place of its number; w: weight
  std::vector<Lift> lifts;
  std::vector<std::array<int, 6>> cls, clm;  // classes for unlike and for like spins
  std::vector<I3> occ, emp;  // lifts over the Fermi surface
  int sJ, sB, sS, sT, s3, nf;
  D F[2], Lc;
  std::vector<Group> gr;
  int np;
  std::vector<std::array<D, 3>> cen;  // cen: centring translations in units of a
  int off(const std::string& s) const {
    for (auto& x : gr)
      if (x.name == s) return x.off;
    return -1;
  }
  static int q2(const I3& v) { return v[0] * v[0] + v[1] * v[1] + v[2] * v[2]; }
  bool allowed(int h, int k, int l) const {
    if (cn == 2) return ((h + k + l) & 1) == 0;
    if (cn == 4) return ((h ^ k) & 1) == 0 && ((h ^ l) & 1) == 0;
    return true;
  }
  D unit() const { return std::pow((D)cn, 2.0 / 3); }  // ranges |G|^2 are given in units of (2 pi/l0)^2; this many units of (2 pi/a)^2
  int count(int q) const {
    int k = 0;
    while (k < nst && G2[k] <= q * 4 * PI * PI / l0 / l0 * (1 + 1e-9)) k++;
    return k;
  }
  void mic(D* d) const {
    for (int c = 0; c < 3; c++) d[c] -= L * std::round(d[c] / L);
    if (cn == 1) return;
    D b = d[0] * d[0] + d[1] * d[1] + d[2] * d[2], e[3];
    for (int c = 0; c < 3; c++) e[c] = d[c] - (d[c] > 0 ? .5 : -.5) * L;
    if (cn == 2) {
      if (e[0] * e[0] + e[1] * e[1] + e[2] * e[2] < b)
        for (int c = 0; c < 3; c++) d[c] = e[c];
    } else {
      int m = -1;
      for (int s = 0; s < 3; s++) {
        D w = 0;
        for (int c = 0; c < 3; c++) w += c == s ? d[c] * d[c] : e[c] * e[c];
        if (w < b) {
          b = w;
          m = s;
        }
      }
      if (m >= 0)
        for (int c = 0; c < 3; c++)
          if (c != m) d[c] = e[c];
    }
  }
  std::vector<std::array<int, 4>> waves(int m) const {
    std::vector<std::array<int, 4>> w;
    for (int x = -m; x <= m; x++)
      for (int y = -m; y <= m; y++)
        for (int z = -m; z <= m; z++)
          if (allowed(x, y, z)) w.push_back({x * x + y * y + z * z, x, y, z});
    std::sort(w.begin(), w.end());
    return w;
  }
  // Two electrons lifted from k,l (occupied) to K,L (empty), K+L=k+l, by at most dL (unlike spins) or dM (like spins) = K^2+L^2-k^2-l^2 (units of (2 pi/l0)^2).
  // One number per class (k^2, l^2, K^2, L^2, |K-k|^2, |L-k|^2). Stored with K in the positive half; cL: L stands for minus an entry of that half.
  // Like spins: the amplitude changes sign when K and L change places. The class then names the order with the smallest numbers, the other one has weight -1/2, and
  // a lift that is its own mirror image is left out.
  void makelifts(D dL, D dM) {
    if ((n[0] != n[1] && n[1]) || (dL <= 0 && dM <= 0)) return;
    if (!n[1]) dL = 0;
    dL = dL * unit() * (1 + 1e-9);
    dM = dM * unit() * (1 + 1e-9);
    auto w0 = waves(9);
    auto pos = [](const I3& v) { return v[0] > 0 || (v[0] == 0 && (v[1] > 0 || (v[1] == 0 && v[2] > 0))); };
    int N1 = n[0], kf = w0[N1 - 1][0];
    for (size_t i = 0; i < w0.size(); i++) {
      I3 v{w0[i][1], w0[i][2], w0[i][3]};
      if ((int)i < N1) occ.push_back(v);
      else if (w0[i][0] < std::max(dL, dM) + kf && pos(v)) emp.push_back(v);
    }
    auto fnd = [&](const I3& v, int& c) {
      I3 m{-v[0], -v[1], -v[2]};
      c = !pos(v);
      const I3& t = c ? m : v;
      for (int j = 0; j < (int)emp.size(); j++)
        if (emp[j] == t) return j;
      return -1;
    };
    typedef std::array<int, 6> A6;
    auto place = [](std::vector<A6>& C, const A6& key) {
      for (int j = 0; j < (int)C.size(); j++)
        if (C[j] == key) return j;
      C.push_back(key);
      return (int)C.size() - 1;
    };
    for (int like = 0; like < 2; like++) {
      const D top = like ? dM : dL;
      std::vector<A6>& C = like ? clm : cls;
      const size_t from = lifts.size();
      for (int k = 0; k < N1; k++)
        for (int l = 0; l < N1; l++)
          for (int K = 0; K < (int)emp.size(); K++) {
            I3 v, q, x;
            for (int c = 0; c < 3; c++) {
              v[c] = occ[k][c] + occ[l][c] - emp[K][c];
              q[c] = emp[K][c] - occ[k][c];
              x[c] = v[c] - occ[k][c];
            }
            int a1 = q2(occ[k]), a2 = q2(occ[l]), b1 = q2(emp[K]), b2 = q2(v), d = q2(q), e = q2(x);
            if (b1 + b2 - a1 - a2 > top) continue;
            int cL, L = fnd(v, cL);
            if (L < 0) continue;
            if (!like) {
              if (a1 > a2 || (a1 == a2 && b1 > b2)) {
                std::swap(a1, a2);
                std::swap(b1, b2);
              }
              lifts.push_back({K, k, L, l, cL, place(C, {a1, a2, b1, b2, d, e}), 0, 1, 1.0});
            } else {
              A6 u = std::min(A6{a1, a2, d, e, b1, b2}, A6{a2, a1, d, e, b2, b1}), m = std::min(A6{a1, a2, e, d, b2, b1}, A6{a2, a1, e, d, b1, b2});
              if (u == m) continue;
              const A6& z = std::min(u, m);
              int c = place(C, {z[0], z[1], z[4], z[5], z[2], z[3]});
              for (int t = 0; t < (n[1] ? 2 : 1); t++) lifts.push_back({K, k, L, l, cL, c, t, t, u < m ? .5 : -.5});
            }
          }
      std::vector<int> o(C.size()), r(C.size());
      for (size_t i = 0; i < o.size(); i++) o[i] = i;
      std::sort(o.begin(), o.end(), [&](int x, int y) {
        auto d = [&](int i) { return C[i][2] + C[i][3] - C[i][0] - C[i][1]; };
        return d(x) != d(y) ? d(x) < d(y) : C[x] < C[y];
      });
      auto c2 = C;
      for (size_t i = 0; i < o.size(); i++) {
        C[i] = c2[o[i]];
        r[o[i]] = i;
      }
      for (size_t i = from; i < lifts.size(); i++) lifts[i].c = r[lifts[i].c];
    }
    std::vector<int> id(emp.size(), -1);
    std::vector<I3> e2;
    for (auto& f : lifts)
      for (int* x : {&f.K, &f.L})
        if (id[*x] < 0) {
          id[*x] = e2.size();
          e2.push_back(emp[*x]);
        }
    for (auto& f : lifts) {
      f.K = id[f.K];
      f.L = id[f.L];
    }
    emp = e2;
  }  // only the empty orbitals in use
  // qJ,qB,qS,qT,q3: largest |G|^2 (units of (2pi/l0)^2) for pair function, backflow, higher orbital terms, pair motion, three-electron terms;
  // top: highest lift of two unlike spins, and after a comma that of two like spins (none: 0)
  void setup(const std::string& lat_, int nu, int nd, D rs_, int qJ, int qB, int qS, int qT, int q3, const char* top) {
    lat = lat_;
    cn = lat == "bcc" ? 2 : lat == "fcc" ? 4 : 1;
    if (cn == 2) cen = {{0, 0, 0}, {.5, .5, .5}};
    else if (cn == 4) cen = {{0, 0, 0}, {0, .5, .5}, {.5, 0, .5}, {.5, .5, 0}};
    else cen = {{0, 0, 0}};
    n[0] = nu;
    n[1] = nd;
    o[0] = 0;
    o[1] = nu;
    N = nu + nd;
    rs = rs_;
    l0 = std::cbrt(4 * PI * N / 3);
    L = l0 * std::cbrt((D)cn);
    Lc = L * (cn == 1 ? .5 : cn == 2 ? std::sqrt(3.0) / 4 : std::sqrt(2.0) / 4);
    int Q = std::max(std::max(qJ, qB), std::max(std::max(qS, qT), q3));
    D Qa = Q * unit() * (1 + 1e-9);
    gmax = (int)std::sqrt(Qa);
    struct T {
      int a, b, c, q, s;
    };
    std::vector<T> v;
    for (int a = -gmax; a <= gmax; a++)
      for (int b = -gmax; b <= gmax; b++)
        for (int c = -gmax; c <= gmax; c++) {
          int q = a * a + b * b + c * c;
          if (q == 0 || q > Qa || !allowed(a, b, c) || !(a > 0 || (a == 0 && (b > 0 || (b == 0 && c > 0))))) continue;
          int p[3] = {abs(a), abs(b), abs(c)};
          std::sort(p, p + 3);
          v.push_back({a, b, c, q, p[2] * 10000 + p[1] * 100 + p[0]});
        }
    std::stable_sort(v.begin(), v.end(), [](const T& x, const T& y) { return x.q != y.q ? x.q < y.q : x.s < y.s; });
    nst = 0;
    for (size_t i = 0; i < v.size(); i++) {
      if (i == 0 || v[i].s != v[i - 1].s || v[i].q != v[i - 1].q) {
        first.push_back(i);
        G2.push_back(v[i].q * 4 * PI * PI / L / L);
        nst++;
      }
      gx.push_back(v[i].a);
      gy.push_back(v[i].b);
      gz.push_back(v[i].c);
      st.push_back(nst - 1);
      Gx.push_back(2 * PI / L * v[i].a);
      Gy.push_back(2 * PI / L * v[i].b);
      Gz.push_back(2 * PI / L * v[i].c);
    }
    first.push_back(v.size());
    sJ = count(qJ);
    sB = count(qB);
    sS = count(qS);
    sT = count(qT);
    s3 = count(q3);
    F[0] = F[1] = 0.4;
    nf = 2 * s3;
    np = 0;
    auto add = [&](const char* s, int t, int k) {
      gr.push_back({s, t, k, np});
      np += t * k;
    };
    add("U", 2, sJ);
    add("Y", 2, sB);
    add("S", 2, sS);
    add("T", 2, sT);
    add("3v", 1, nf * (nf + 1) / 2);
    add("3a", 1, nf * (nf + 1) / 2);
    const char* comma = strchr(top, ',');
    makelifts(atof(top), comma ? atof(comma + 1) : 0);
    add("L", 1, cls.size());
    add("3c", 1, s3 ? 1 : 0);
    add("M", 1, clm.size());
    add("3r", 1, nf * nf);
    add("3d", 1, nf * nf);
    add("3z", 1, nf * (nf + 1) / 2);
    for (auto& f : lifts) f.c += off(f.t1 == f.t2 ? "M" : "L");
    kap = 7.5 / l0;
    D vol = l0 * l0 * l0;
    emax = (int)std::ceil(10 * std::sqrt(unit()));
    for (int a = 0; a <= emax; a++)
      for (int b = -emax; b <= emax; b++)
        for (int c = -emax; c <= emax; c++) {
          int q = a * a + b * b + c * c;
          if (q == 0 || q > 100 * unit() * (1 + 1e-9) || !allowed(a, b, c) || !(a > 0 || b > 0 || (b == 0 && c > 0))) continue;
          D g = q * 4 * PI * PI / L / L;
          ex.push_back(a);
          ey.push_back(b);
          ez.push_back(c);
          ew.push_back(2 * 4 * PI / vol / g * std::exp(-g / 4 / kap / kap));
        }
    D s = 0;
    for (D w : ew) s += w;
    vself = 0.5 * N * (s - 2 * kap / std::sqrt(PI)) - 0.5 * N * N * PI / vol / kap / kap;
    for (int a = -2; a <= 2; a++)
      for (int b = -2; b <= 2; b++)
        for (int c = -2; c <= 2; c++)
          for (auto& e : cen) {
            D x = a + e[0], y = b + e[1], z = c + e[2], r = L * std::sqrt(x * x + y * y + z * z);
            if (r < 1e-9) continue;
            vself += 0.5 * N * std::erfc(kap * r) / r;
          }
    for (int k = 0; k < 2; k++) {
      if (!n[k]) continue;
      auto w = waves(8);
      if (w[n[k]][0] == w[n[k] - 1][0]) {
        fprintf(stderr, "open shell\n");
        exit(1);
      }
      for (int i = 0; i < n[k]; i++) {
        int a = w[i][1], b = w[i][2], c = w[i][3];
        if (a > 0 || (a == 0 && (b > 0 || (b == 0 && c > 0)))) {
          okx[k].push_back(a);
          oky[k].push_back(b);
          okz[k].push_back(c);
        }
      }
    }
  }
  D potential(const D* r) const {  // times rs
    D e = vself;
    for (int i = 0; i < N; i++)
      for (int j = 0; j < i; j++) {
        D d[3];
        for (int c = 0; c < 3; c++) {
          d[c] = r[3 * i + c] - r[3 * j + c];
          d[c] -= L * std::round(d[c] / L);
        }
        for (auto& t : cen)
          for (int a = -1; a <= 1; a++) {
            D x = d[0] + (a + t[0]) * L;
            if (kap * kap * x * x > 30) continue;
            for (int b = -1; b <= 1; b++) {
              D y = d[1] + (b + t[1]) * L;
              if (kap * kap * (x * x + y * y) > 30) continue;
              for (int c = -1; c <= 1; c++) {
                D z = d[2] + (c + t[2]) * L, r2 = x * x + y * y + z * z, q = kap * kap * r2;
                if (q < 30) {
                  D s = std::sqrt(r2);
                  e += std::erfc(kap * s) / s;
                }
              }
            }
          }
      }
    int M = emax;
    static thread_local V C, S;
    C.resize(3 * N * (M + 1));
    S.resize(3 * N * (M + 1));
    for (int i = 0; i < 3 * N; i++) {
      D t = 2 * PI / L * r[i], c = std::cos(t), s = std::sin(t);
      C[i * (M + 1)] = 1;
      S[i * (M + 1)] = 0;
      for (int m = 1; m <= M; m++) {
        C[i * (M + 1) + m] = C[i * (M + 1) + m - 1] * c - S[i * (M + 1) + m - 1] * s;
        S[i * (M + 1) + m] = S[i * (M + 1) + m - 1] * c + C[i * (M + 1) + m - 1] * s;
      }
    }
    for (size_t g = 0; g < ew.size(); g++) {
      D a = 0, b = 0;
      int x = ex[g], y = abs(ey[g]), z = abs(ez[g]);
      D sy = ey[g] < 0 ? -1 : 1, sz = ez[g] < 0 ? -1 : 1;
      for (int i = 0; i < N; i++) {
        const D *c = &C[3 * i * (M + 1)], *s = &S[3 * i * (M + 1)];
        D c1 = c[x], s1 = s[x], c2 = c[M + 1 + y], s2 = sy * s[M + 1 + y], c3 = c[2 * (M + 1) + z], s3_ = sz * s[2 * (M + 1) + z];
        D u = c1 * c2 - s1 * s2, v = s1 * c2 + c1 * s2;
        a += u * c3 - v * s3_;
        b += v * c3 + u * s3_;
      }
      e += 0.5 * ew[g] * (a * a + b * b - N);
    }
    return e;
  }
};
inline D gap(const Gas& g) {  // smallest kinetic energy of an excitation, Ha
  auto a = g.waves(8);
  int n = g.n[0];
  D b = 2 * PI / g.L;
  return b * b * (a[n][0] - a[n - 1][0]) / g.rs / g.rs;
}
