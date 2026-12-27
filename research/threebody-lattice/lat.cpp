// Exact Hubbard ground states and trial states on small tori, in the symmetric subspace.
// State: sum psi(U,D) c+_U c+_D |0>, U and D sorted. A symmetry g gives psi(gU,gD) sgn_U sgn_D = chi(g) psi(U,D);
// spin exchange gives psi(D,U) = psi(U,D) (singlet, even).
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>
#include <algorithm>
#include <omp.h>
typedef int64_t I; typedef uint32_t u32;
struct Comb { int L, n; std::vector<u32> st; std::vector<int> idx;
  void init(int L_, int n_) { L = L_; n = n_; idx.assign(1u << L, -1); st.clear(); for (u32 s = 0; s < (1u << L); s++) if (__builtin_popcount(s) == n) { idx[s] = st.size(); st.push_back(s); } } };
static Comb C; static int L, N, nG; static std::vector<int> img; static std::vector<int8_t> sg; static std::vector<int> minU, urep; static std::vector<std::vector<int>> toMin;
static std::vector<double> chi; static std::vector<int> loc; static std::vector<int> RU, RD; static std::vector<double> W;
// spatial representative of (iu,id): (minimal U, minimal D) and the sign psi(state) = sign * psi(rep)
static inline void canon(int iu, int id, int& ru, int& rd, double& s) { ru = minU[iu]; rd = 1 << 30; s = 1;
  for (int g : toMin[iu]) { int d = img[(size_t)g * C.st.size() + id]; if (d < rd) { rd = d; s = chi[g] * sg[(size_t)g * C.st.size() + iu] * sg[(size_t)g * C.st.size() + id]; } } }
static inline void rep(int iu, int id, int& ru, int& rd, double& s) { int a, b, c, d; double s1, s2; canon(iu, id, a, b, s1); canon(id, iu, c, d, s2); if (c < a || (c == a && d < b)) { ru = c; rd = d; s = s2; } else { ru = a; rd = b; s = s1; } }
extern "C" {
I build(int L_, int N_, int nG_, const int* perm, const double* chi_) {
  L = L_; N = N_; nG = nG_; C.init(L, N); size_t n = C.st.size(); chi.assign(chi_, chi_ + nG); img.assign(nG * n, 0); sg.assign(nG * n, 0);
  #pragma omp parallel for
  for (int g = 0; g < nG; g++) for (size_t i = 0; i < n; i++) { int p[32], k = 0; u32 m = 0; for (int a = 0; a < L; a++) if (C.st[i] >> a & 1) { p[k] = perm[g * L + a]; m |= 1u << p[k]; k++; } int inv = 0; for (int a = 0; a < k; a++) for (int b = 0; b < a; b++) inv += p[b] > p[a]; img[g * n + i] = C.idx[m]; sg[g * n + i] = inv & 1 ? -1 : 1; }
  minU.assign(n, 1 << 30); toMin.assign(n, {}); for (size_t i = 0; i < n; i++) { for (int g = 0; g < nG; g++) minU[i] = std::min(minU[i], img[g * n + i]); for (int g = 0; g < nG; g++) if (img[g * n + i] == minU[i]) toMin[i].push_back(g); }
  urep.clear(); std::vector<int> pos(n, -1); for (size_t i = 0; i < n; i++) if (minU[i] == (int)i) { pos[i] = urep.size(); urep.push_back(i); }
  loc.assign(urep.size() * n, -1); std::vector<std::vector<int>> dl(urep.size()); std::vector<std::vector<double>> wl(urep.size());
  #pragma omp parallel for schedule(dynamic)
  for (size_t a = 0; a < urep.size(); a++) { int iu = urep[a]; for (size_t id = 0; id < n; id++) { int ru, rd; double s; canon(iu, id, ru, rd, s); if (rd != (int)id) continue; rep(iu, id, ru, rd, s); if (ru != iu || rd != (int)id) continue;
      // stabiliser: any element fixing the state must have sign +1
      int cnt = 0; bool ok = true; for (int g : toMin[iu]) if (img[g * n + id] == (int)id) { cnt++; if (chi[g] * sg[g * n + iu] * sg[g * n + id] < 0) ok = false; }
      for (int g : toMin[id]) if (minU[id] == iu && img[g * n + iu] == (int)id) { cnt++; if (chi[g] * sg[g * n + id] * sg[g * n + iu] < 0) ok = false; }
      if (!ok) continue; dl[a].push_back(id); wl[a].push_back(2.0 * nG / cnt); } }
  RU.clear(); RD.clear(); W.clear(); for (size_t a = 0; a < urep.size(); a++) for (size_t z = 0; z < dl[a].size(); z++) { loc[a * n + dl[a][z]] = RU.size(); RU.push_back(urep[a]); RD.push_back(dl[a][z]); W.push_back(wl[a][z]); }
  return RU.size(); }
void states(u32* u, u32* d, double* w) { for (size_t i = 0; i < RU.size(); i++) { u[i] = C.st[RU[i]]; d[i] = C.st[RD[i]]; w[i] = W[i]; } }
// hops: bonds (a,b) with multiplicity; writes up to mx entries per row
void ham(int nb, const int* bonds, int mx, int* cnt, int* col, float* val) { size_t n = C.st.size(); std::vector<int> pos(n, -1); for (size_t a = 0; a < urep.size(); a++) pos[urep[a]] = a;
  #pragma omp parallel for schedule(dynamic, 1024)
  for (size_t r = 0; r < RU.size(); r++) { int k = 0; int* c = col + r * mx; float* v = val + r * mx;
    for (int sp = 0; sp < 2; sp++) { u32 s = C.st[sp ? RD[r] : RU[r]]; for (int z = 0; z < 2 * nb; z++) { int a = bonds[z], b = bonds[z ^ 1]; if (!(s >> a & 1) || (s >> b & 1)) continue;
        u32 t = (s ^ (1u << a)) | (1u << b); int lo = std::min(a, b), hi = std::max(a, b); double sn = __builtin_popcount(s & ((1u << hi) - 1) & ~((2u << lo) - 1)) & 1 ? -1 : 1; int ru, rd; double q; int it = C.idx[t];
        if (sp) rep(RU[r], it, ru, rd, q); else rep(it, RD[r], ru, rd, q);
        int j = loc[(size_t)pos[ru] * n + rd]; if (j < 0) continue; sn *= -q; int e = 0; while (e < k && c[e] != j) e++; if (e == k) { c[k] = j; v[k++] = 0; } v[e] += sn; } }
    cnt[r] = k; } }
// psi and derivatives without the Jastrow. F = X f Y^T, psi = det(A+B) + sB det(A-B) (B: d-wave part; use sB = 0 for A alone).
// f = sum_k th[k] over sites with cls[a*L+b] = k (sign cs), kind[k] = 0 (A) or 1 (B). Backflow tables eta[sh][own][state], neighbour lists nbr[sh][i][..].
void trial(I R, const u32* u, const u32* d, int nf, const double* th, const int* cls, const double* cs, const int* kind, double sB, int nsh, const int* nnb, const int* nbr, const double* eta, double* psi, double* dp) {
  int ne = nsh * 8; double fA[2][1024]; for (int q = 0; q < 2; q++) for (int x = 0; x < L * L; x++) { double z = 0; for (int k = 0; k < 2; k++) { int c = cls[k * L * L + x]; if (c >= 0) z += th[c] * cs[k * L * L + x] * (kind[c] && q ? -1 : 1); } fA[q][x] = z; }
  #pragma omp parallel for schedule(static, 256)
  for (I r = 0; r < R; r++) { int st[32], iu[16], id[16], nu = 0, nd = 0; for (int a = 0; a < L; a++) { int x = u[r] >> a & 1, y = d[r] >> a & 1; st[a] = x + 2 * y; if (x) iu[nu++] = a; if (y) id[nd++] = a; }
    double X[16 * 32] = {0}, Y[16 * 32] = {0}; static const int fl[4] = {0, 2, 1, 3};
    for (int i = 0; i < N; i++) { int a = iu[i], o = st[a] == 3; X[i * L + a] += 1; int off = 0; for (int h = 0; h < nsh; h++) { for (int z = 0; z < nnb[h]; z++) { int b = nbr[off + a * nnb[h] + z]; X[i * L + b] += eta[h * 8 + o * 4 + st[b]]; } off += L * nnb[h]; }
      a = id[i]; o = st[a] == 3; Y[i * L + a] += 1; off = 0; for (int h = 0; h < nsh; h++) { for (int z = 0; z < nnb[h]; z++) { int b = nbr[off + a * nnb[h] + z]; Y[i * L + b] += eta[h * 8 + o * 4 + fl[st[b]]]; } off += L * nnb[h]; } }
    double tot = 0, *o = dp ? dp + r * (nf + ne) : nullptr; if (o) for (int k = 0; k < nf + ne; k++) o[k] = 0;
    for (int q = 0; q < (sB != 0 ? 2 : 1); q++) { double Xf[16 * 32], Yf[16 * 32], M[256], V[256]; const double* f = fA[q];
      for (int i = 0; i < N; i++) for (int b = 0; b < L; b++) Xf[i * L + b] = 0;
      if (nsh) { for (int i = 0; i < N; i++) for (int a = 0; a < L; a++) { double x = X[i * L + a]; if (x != 0) for (int b = 0; b < L; b++) Xf[i * L + b] += x * f[a * L + b]; } } else for (int i = 0; i < N; i++) memcpy(Xf + i * L, f + iu[i] * L, L * sizeof(double));
      for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) { double z = 0; if (nsh) for (int b = 0; b < L; b++) z += Xf[i * L + b] * Y[j * L + b]; else z = Xf[i * L + id[j]]; M[i * N + j] = z; }
      double det = 1; for (int i = 0; i < N * N; i++) V[i] = 0; for (int i = 0; i < N; i++) V[i * N + i] = 1; bool bad = false;
      for (int c = 0; c < N; c++) { int p = c; for (int i = c + 1; i < N; i++) if (fabs(M[i * N + c]) > fabs(M[p * N + c])) p = i; double pv = M[p * N + c]; if (fabs(pv) < 1e-14) { bad = true; det = 0; break; } if (p != c) { det = -det; for (int j = 0; j < N; j++) { std::swap(M[p * N + j], M[c * N + j]); std::swap(V[p * N + j], V[c * N + j]); } }
        det *= pv; double ip = 1 / pv; for (int j = 0; j < N; j++) { M[c * N + j] *= ip; V[c * N + j] *= ip; } for (int i = 0; i < N; i++) if (i != c) { double z = M[i * N + c]; if (z != 0) for (int j = 0; j < N; j++) { M[i * N + j] -= z * M[c * N + j]; V[i * N + j] -= z * V[c * N + j]; } } }
      double cf = q ? sB : 1; tot += cf * det; if (!o || bad) continue; cf *= det;
      // P[b,a] = sum Y[j,b] V[j,i] X[i,a]
      double VX[16 * 32] = {0}, P[1024], Pt[1024] = {0};
      if (!nsh) { for (int j = 0; j < N; j++) for (int i = 0; i < N; i++) VX[j * L + iu[i]] = V[j * N + i]; for (int j = 0; j < N; j++) memcpy(Pt + id[j] * L, VX + j * L, L * sizeof(double)); }
      else { for (int j = 0; j < N; j++) for (int i = 0; i < N; i++) { double z = V[j * N + i]; for (int a = 0; a < L; a++) VX[j * L + a] += z * X[i * L + a]; }
        for (int j = 0; j < N; j++) for (int b = 0; b < L; b++) { double z = Y[j * L + b]; if (z != 0) for (int a = 0; a < L; a++) Pt[b * L + a] += z * VX[j * L + a]; } }
      for (int b = 0; b < L; b++) for (int a = 0; a < L; a++) P[a * L + b] = Pt[b * L + a];
      for (int k = 0; k < 2; k++) for (int x = 0; x < L * L; x++) { int c = cls[k * L * L + x]; if (c >= 0) o[c] += cf * P[x] * cs[k * L * L + x] * (kind[c] && q ? -1 : 1); }
      if (nsh) { double VY[16 * 32] = {0}; for (int j = 0; j < N; j++) for (int i = 0; i < N; i++) { double z = V[j * N + i]; for (int b = 0; b < L; b++) VY[i * L + b] += z * Y[j * L + b]; }
        for (int i = 0; i < N; i++) { for (int a = 0; a < L; a++) Yf[i * L + a] = 0; for (int b = 0; b < L; b++) { double z = VY[i * L + b]; for (int a = 0; a < L; a++) Yf[i * L + a] += z * f[b * L + a]; } }   // f is symmetric; dlog det / dX[i,a]
        double Zf[16 * 32] = {0}; for (int j = 0; j < N; j++) for (int i = 0; i < N; i++) { double z = V[j * N + i]; for (int b = 0; b < L; b++) Zf[j * L + b] += z * Xf[i * L + b]; }   // dlog det / dY[j,b]
        for (int i = 0; i < N; i++) { int a = iu[i], w = st[a] == 3, off = 0; for (int h = 0; h < nsh; h++) { for (int z = 0; z < nnb[h]; z++) { int b = nbr[off + a * nnb[h] + z]; o[nf + h * 8 + w * 4 + st[b]] += cf * Yf[i * L + b]; } off += L * nnb[h]; }
          a = id[i]; w = st[a] == 3; off = 0; for (int h = 0; h < nsh; h++) { for (int z = 0; z < nnb[h]; z++) { int b = nbr[off + a * nnb[h] + z]; o[nf + h * 8 + w * 4 + fl[st[b]]] += cf * Zf[i * L + b]; } off += L * nnb[h]; } } } }
    psi[r] = tot; } }
}
extern "C" void spmm(I R, const int* ptr, const int* col, const float* val, const double* sw, const double* diag, int K, const double* X, double* Y) { // Y = H X for the symmetric form
  #pragma omp parallel for schedule(static, 512)
  for (I r = 0; r < R; r++) { double* y = Y + r * K; const double* x = X + r * K; for (int k = 0; k < K; k++) y[k] = diag[r] * x[k]; for (int z = ptr[r]; z < ptr[r + 1]; z++) { double c = val[z] * sw[r] / sw[col[z]]; const double* q = X + (I)col[z] * K; for (int k = 0; k < K; k++) y[k] += c * q[k]; } } }
