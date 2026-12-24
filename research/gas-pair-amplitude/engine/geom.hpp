#pragma once
// Homogeneous electron gas in a cubic cell at the Gamma point, closed shells. Lengths in units of rs, H = -lap/(2 rs^2) + V/rs (Hartree).
#include <vector>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <array>
#include <random>
#include <string>
typedef double D;
typedef std::vector<D> V;
const D PI = 3.14159265358979323846;
struct Group {
  std::string name;
  int types, stars, off;
};  // parameters: name, types (0 like, 1 unlike spins), stars
struct Gas {
  int n[2], o[2], N;
  D rs, L, kap, vself;
  int gmax;
  std::vector<int> gx, gy, gz, st, first;
  V Gx, Gy, Gz, G2;
  int nst;  // half of the reciprocal vectors, sorted into stars
  std::vector<int> ex, ey, ez;
  V ew;
  int emax;
  std::vector<int> okx[2], oky[2], okz[2];  // Ewald; orbitals (half set without k=0)
  struct Lift {
    int K, k, L, l, cL, c;
  };
  std::vector<Lift> lifts;
  std::vector<std::array<int, 6>> cls;
  std::vector<std::array<int, 3>> occ, emp;  // lifts over the Fermi surface
  int sJ, sB, sS, sT, s3, nf;
  D F[2], Lc;
  std::vector<Group> gr;
  int np;
  int off(const std::string& s) const {
    for (auto& x : gr)
      if (x.name == s) return x.off;
    return -1;
  }
  int count(int q) const {
    int k = 0;
    while (k < nst && G2[k] <= q * 4 * PI * PI / L / L * (1 + 1e-9)) k++;
    return k;
  }
  static int q2(const std::array<int, 3>& v) { return v[0] * v[0] + v[1] * v[1] + v[2] * v[2]; }
  // Two unlike electrons lifted from k,l (occupied) to K,L (empty, |K|^2 <= KL), K+L=k+l, by at most dL = K^2+L^2-k^2-l^2.
  // One number per class (k^2, l^2, K^2, L^2, |K-k|^2, |L-k|^2). Stored with K in the positive half; cL: L stands for minus an entry of that half.
  void makelifts(int dL, int KL) {
    if (n[0] != n[1] || dL <= 0) return;
    std::vector<std::array<int, 4>> a;
    for (int x = -5; x <= 5; x++)
      for (int y = -5; y <= 5; y++)
        for (int z = -5; z <= 5; z++) a.push_back({x * x + y * y + z * z, x, y, z});
    std::sort(a.begin(), a.end());
    auto pos = [](const std::array<int, 3>& v) { return v[0] > 0 || (v[0] == 0 && (v[1] > 0 || (v[1] == 0 && v[2] > 0))); };
    int N1 = n[0];
    for (size_t i = 0; i < a.size(); i++) {
      std::array<int, 3> v{a[i][1], a[i][2], a[i][3]};
      if ((int)i < N1) occ.push_back(v);
      else if (a[i][0] <= KL && pos(v)) emp.push_back(v);
    }
    auto fnd = [&](const std::array<int, 3>& v, int& c) {
      std::array<int, 3> m{-v[0], -v[1], -v[2]};
      c = !pos(v);
      for (int j = 0; j < (int)emp.size(); j++)
        if (emp[j] == (c ? m : v)) return j;
      return -1;
    };
    std::vector<Lift> w;
    for (int k = 0; k < N1; k++)
      for (int l = 0; l < N1; l++)
        for (int K = 0; K < (int)emp.size(); K++) {
          std::array<int, 3> v, q, x;
          for (int c = 0; c < 3; c++) {
            v[c] = occ[k][c] + occ[l][c] - emp[K][c];
            q[c] = emp[K][c] - occ[k][c];
            x[c] = v[c] - occ[k][c];
          }
          int cL, L = fnd(v, cL);
          if (L < 0) continue;
          int a1 = q2(occ[k]), a2 = q2(occ[l]), b1 = q2(emp[K]), b2 = q2(v);
          if (b1 + b2 - a1 - a2 > dL) continue;
          if (a1 > a2 || (a1 == a2 && b1 > b2)) {
            std::swap(a1, a2);
            std::swap(b1, b2);
          }
          std::array<int, 6> key{a1, a2, b1, b2, q2(q), q2(x)};
          if (a1 == a2 && b1 == b2) {}
          int c = -1;
          for (int j = 0; j < (int)cls.size(); j++)
            if (cls[j] == key) c = j;
          if (c < 0) {
            c = cls.size();
            cls.push_back(key);
          }
          lifts.push_back({K, k, L, l, cL, c});
        }
    std::vector<int> o(cls.size()), r(cls.size());
    for (size_t i = 0; i < o.size(); i++) o[i] = i;
    std::sort(o.begin(), o.end(), [&](int x, int y) {
      auto d = [&](int i) { return cls[i][2] + cls[i][3] - cls[i][0] - cls[i][1]; };
      return d(x) != d(y) ? d(x) < d(y) : cls[x] < cls[y];
    });
    auto c2 = cls;
    for (size_t i = 0; i < o.size(); i++) {
      cls[i] = c2[o[i]];
      r[o[i]] = i;
    }
    for (auto& f : lifts) f.c = r[f.c];
    std::vector<int> id(emp.size(), -1);
    std::vector<std::array<int, 3>> e2;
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
  // qJ,qB,qS,qT,q3: largest |G|^2 (units of (2pi/L)^2) for pair function, backflow, higher orbital terms, pair motion, three-electron terms
  void setup(int nu, int nd, D rs_, int qJ, int qB, int qS, int qT, int q3, int dL, int KL) {
    n[0] = nu;
    n[1] = nd;
    o[0] = 0;
    o[1] = nu;
    N = nu + nd;
    rs = rs_;
    L = std::cbrt(4 * PI * N / 3);
    Lc = L / 2;
    int Q = std::max(std::max(qJ, qB), std::max(std::max(qS, qT), q3));
    gmax = (int)std::sqrt((D)Q);
    struct T {
      int a, b, c, q, s;
    };
    std::vector<T> v;
    for (int a = -gmax; a <= gmax; a++)
      for (int b = -gmax; b <= gmax; b++)
        for (int c = -gmax; c <= gmax; c++) {
          int q = a * a + b * b + c * c;
          if (q == 0 || q > Q || !(a > 0 || (a == 0 && (b > 0 || (b == 0 && c > 0))))) continue;
          int p[3] = {abs(a), abs(b), abs(c)};
          std::sort(p, p + 3);
          v.push_back({a, b, c, q, p[2] * 100 + p[1] * 10 + p[0]});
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
    makelifts(dL, KL);
    add("L", 1, cls.size());
    kap = 7.5 / L;
    emax = 10;
    D vol = L * L * L;
    for (int a = 0; a <= emax; a++)
      for (int b = -emax; b <= emax; b++)
        for (int c = -emax; c <= emax; c++) {
          int q = a * a + b * b + c * c;
          if (q == 0 || q > 100 || !(a > 0 || b > 0 || (b == 0 && c > 0))) continue;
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
        for (int c = -2; c <= 2; c++) {
          if (!a && !b && !c) continue;
          D r = L * std::sqrt(a * a + b * b + c * c);
          vself += 0.5 * N * std::erfc(kap * r) / r;
        }
    for (int k = 0; k < 2; k++) {
      if (!n[k]) continue;
      std::vector<std::array<int, 4>> w;
      for (int a = -4; a <= 4; a++)
        for (int b = -4; b <= 4; b++)
          for (int c = -4; c <= 4; c++) w.push_back({a * a + b * b + c * c, a, b, c});
      std::sort(w.begin(), w.end());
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
        for (int a = -1; a <= 1; a++)
          for (int b = -1; b <= 1; b++)
            for (int c = -1; c <= 1; c++) {
              D x = d[0] + a * L, y = d[1] + b * L, z = d[2] + c * L, r2 = x * x + y * y + z * z, q = kap * kap * r2;
              if (q < 30) {
                D s = std::sqrt(r2);
                e += std::erfc(kap * s) / s;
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
