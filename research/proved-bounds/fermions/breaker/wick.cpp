// Referee's Wick evaluation of products of c', c in Slater determinants on a REAL cell (no normal ordering, no tables).
// State: number-conserving Gaussian state with real matrix g[p][q] = <c'_p c_q>, p = site + V * spin (spin mixing allowed).
// <A_1 ... A_2m> = sign * det K, K_kl = g(a_k, b_l) if c'_{a_k} stands left of c_{b_l}, else g(a_k, b_l) - delta(a_k, b_l);
// sign = parity of the permutation from the given order to c'_{a_1} c_{b_1} c'_{a_2} c_{b_2} ...
// Averages over all translations of the cell are taken by shifting g (antiperiodic signs included).
// Input file (binary int32 / double) written by wick_run.py; output: means of all products (doubles).
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <cmath>
using namespace std;
struct Op { int x, y, s, d; };
struct W { double c; int n; Op o[16]; };
int main(int argc, char **argv) {
  FILE *f = fopen(argv[1], "rb");
  auto I = [&]() { int v; if (fread(&v, 4, 1, f) != 1) exit(3); return v; };
  auto F = [&]() { double v; if (fread(&v, 8, 1, f) != 1) exit(3); return v; };
  int Lx = I(), Ly = I(), anti = I(), V = Lx * Ly, nst = I(), trans = I();
  int np = I();
  vector<vector<W>> P(np);
  for (auto &p : P) { int n = I(); p.resize(n); for (auto &w : p) { w.c = F(); w.n = I(); for (int i = 0; i < w.n; i++) { w.o[i].x = I(); w.o[i].y = I(); w.o[i].s = I(); w.o[i].d = I(); } } }
  int ne = I();                                  // entries: left, right, rx, ry; left = -1: mean of the polynomial `right`
  vector<int> E(size_t(ne) * 4);
  if (fread(E.data(), 4, E.size(), f) != E.size()) return 3;
  vector<double> res(ne, 0.0), g(4 * V * V), h(4 * V * V);
  const int off = 10 * Lx * Ly;
  auto modx = [&](int x) { return ((x % Lx) + Lx) % Lx; };
  auto mody = [&](int y) { return ((y % Ly) + Ly) % Ly; };
  auto sgn = [&](int y) { int w = (y - mody(y)) / Ly; return anti && (w & 1) ? -1.0 : 1.0; };
  (void)off;
  for (int st = 0; st < nst; st++) {
    double weight = F();
    if (fread(g.data(), 8, g.size(), f) != g.size()) return 3;
    for (int R = 0; R < (trans ? V : 1); R++) {
      int RX = R / Ly, RY = R % Ly;
      for (int a = 0; a < V; a++) for (int b = 0; b < V; b++) {
        int ax = a / Ly + RX, ay = a % Ly + RY, bx = b / Ly + RX, by = b % Ly + RY;
        double s = sgn(ay) * sgn(by);
        int A = modx(ax) * Ly + mody(ay), B = modx(bx) * Ly + mody(by);
        for (int p = 0; p < 2; p++) for (int q = 0; q < 2; q++) h[(a + V * p) * 2 * V + b + V * q] = s * g[(A + V * p) * 2 * V + B + V * q];
      }
      double wt = weight / (trans ? V : 1);
      static const vector<W> unit(1, W{1.0, 0, {}});
      #define SITE(o) (modx((o).x) * Ly + mody((o).y) + V * (o).s)
      for (int e = 0; e < ne; e++) {
        int l = E[4 * e], r = E[4 * e + 1], rx = E[4 * e + 2], ry = E[4 * e + 3];
        const vector<W> &A = l < 0 ? unit : P[l], &B = P[r];
        double total = 0;
        for (const W &u : A) for (const W &v : B) {
          int a[8], b[8], pa[8], pb[8], m = 0, k = 0, pos = 0;
          double sg = 1;
          bool bad = false;
          for (int i = u.n - 1; i >= 0; i--, pos++) {      // hermitian conjugate of the left word
            const Op &o = u.o[i];
            sg *= sgn(o.y);
            if (!o.d) { if (m == 8) { bad = true; break; } a[m] = SITE(o); pa[m++] = pos; } else { if (k == 8) { bad = true; break; } b[k] = SITE(o); pb[k++] = pos; }
          }
          for (int i = 0; i < v.n && !bad; i++, pos++) {
            Op o = v.o[i]; o.x += rx; o.y += ry;
            sg *= sgn(o.y);
            if (o.d) { if (m == 8) { bad = true; break; } a[m] = SITE(o); pa[m++] = pos; } else { if (k == 8) { bad = true; break; } b[k] = SITE(o); pb[k++] = pos; }
          }
          if (bad) { fprintf(stderr, "too many operators\n"); return 4; }
          if (m != k) continue;                            // mean is zero
          // parity of the order pa0 pb0 pa1 pb1 ...
          int seq[16];
          for (int i = 0; i < m; i++) { seq[2 * i] = pa[i]; seq[2 * i + 1] = pb[i]; }
          for (int i = 0; i < 2 * m; i++) for (int j = i + 1; j < 2 * m; j++) if (seq[i] > seq[j]) sg = -sg;
          double K[8][8], det = 1;
          for (int i = 0; i < m; i++) for (int j = 0; j < m; j++) K[i][j] = h[size_t(a[i]) * 2 * V + b[j]] - (pa[i] > pb[j] && a[i] == b[j] ? 1.0 : 0.0);
          for (int c = 0; c < m; c++) {
            int p = c;
            for (int i = c + 1; i < m; i++) if (fabs(K[i][c]) > fabs(K[p][c])) p = i;
            if (K[p][c] == 0) { det = 0; break; }
            if (p != c) { for (int j = c; j < m; j++) swap(K[p][j], K[c][j]); det = -det; }
            det *= K[c][c];
            for (int i = c + 1; i < m; i++) { double q = K[i][c] / K[c][c]; for (int j = c + 1; j < m; j++) K[i][j] -= q * K[c][j]; }
          }
          total += sg * u.c * v.c * det;
        }
        res[e] += wt * total;
      }
    }
  }
  FILE *o = fopen(argv[2], "wb");
  fwrite(res.data(), 8, res.size(), o);
  fclose(o);
}
