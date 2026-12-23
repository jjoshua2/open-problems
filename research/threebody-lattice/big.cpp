// Extra amplitude factors exp(sum_k lam_k O_k(x)) on top of a sampled Hubbard state (engine: ../hubbard-backflow/hubbf.cpp).
// ratios_*: every term of the kinetic local energy. dvec / rew: what a factor does to the local energy, without touching the determinant again.
#include "../hubbard-backflow/hubbf.cpp"
template <class R> int rat_(int L, int N, int K, const int* nn, const int* nb, double U, const R* W, const double* w, const double* u, const double* v, int n, const int8_t* conf, double* ol, float* out) {
  Model<R> m; m.g = makelat(L, K, nn, nb, U); m.g.N = N; m.W = W; m.w = w; m.u = u; m.v = v; scipy_openblas_set_num_threads64_(1); int bad = 0;
  #pragma omp parallel reduction(+ : bad)
  { Chain<R> c; c.init(&m);
    #pragma omp for schedule(dynamic, 1)
    for (int z = 0; z < n; z++) { memcpy(c.s.data(), conf + (size_t)z * L, L); float* o = out + (size_t)z * 8 * L; memset(o, 0, 32 * L); if (!c.refresh()) { bad++; ol[z] = NAN; continue; } ol[z] = c.ld + c.lj; int8_t* s = c.s.data();
      for (int i = 0; i < L; i++) for (int d = 0; d < 4; d++) { int j = m.g.nn[4 * i + d]; for (int bit = 1; bit <= 2; bit++) if ((s[i] & bit) && !(s[j] & bit)) { double x = c.prepare(i, j, s[i] ^ bit, s[j] ^ bit); o[8 * i + 2 * d + bit - 1] = bit == 1 ? -x : x; } } } }
  return bad; }
// Features. Pair: for shells sh (list of displacement site maps) types qq ss pp qp. Local: DH counts and nearest-neighbour triples around each centre.
struct F { int L, npl; const int *nn, *dg, *pl, *psh; int nsh; int K;   // pl[i*npl + z] = partner, psh[z] = shell
  static constexpr int LOC = 16 + 40;  // DH 16, then Ex 10, Ey 10, M 10, Q 10
  void local(const int8_t* s, int i, double sg, double* o) const { int st = s[i]; double q = Q(st), sz = Sz(st), p = Pd(st);
    for (int sh = 0; sh < 2; sh++) { const int* n = (sh ? dg : nn) + 4 * i; int nh = 0, nd = 0; for (int d = 0; d < 4; d++) { nh += s[n[d]] == 0; nd += s[n[d]] == 3; } if (st == 3 && nh) o[sh * 8 + 2 * (nh - 1)] += sg; if (st == 0 && nd) o[sh * 8 + 2 * (nd - 1) + 1] += sg; }
    double v[4][3]; const int* n = nn + 4 * i; double A[4][3]; for (int d = 0; d < 4; d++) { int t = s[n[d]]; A[d][0] = Q(t); A[d][1] = Sz(t); A[d][2] = Pd(t); }  // order +y -y +x -x
    for (int a = 0; a < 3; a++) { v[0][a] = A[2][a] - A[3][a]; v[1][a] = A[0][a] - A[1][a]; v[2][a] = A[0][a] + A[1][a] + A[2][a] + A[3][a]; v[3][a] = A[2][a] + A[3][a] - A[0][a] - A[1][a]; }
    for (int c = 0; c < 4; c++) { double* z = o + 16 + 10 * c; const double* V = v[c]; double qq = V[0] * V[0], ss = V[1] * V[1], pp = V[2] * V[2], qp = V[0] * V[2]; z[0] += sg * q * qq; z[1] += sg * q * ss; z[2] += sg * q * pp; z[3] += sg * q * qp; z[4] += sg * p * qq; z[5] += sg * p * ss; z[6] += sg * p * pp; z[7] += sg * p * qp; z[8] += sg * sz * V[1] * V[0]; z[9] += sg * sz * V[1] * V[2]; } }
  // pair part of the change when site a goes from state x to y (other sites as in s)
  void dpair(const int8_t* s, int a, int x, int y, double* o) const { double dq = Q(y) - Q(x), ds = Sz(y) - Sz(x), dp = Pd(y) - Pd(x); o[0] += dp; for (int z = 0; z < npl; z++) { int t = s[pl[(size_t)a * npl + z]]; double* e = o + 1 + 4 * psh[z]; e[0] += dq * Q(t); e[1] += ds * Sz(t); e[2] += dp * Pd(t); e[3] += dq * Pd(t) + dp * Q(t); } }
  void full(const int8_t* s, double* o) const { memset(o, 0, 8 * K); int np = 1 + 4 * nsh; for (int i = 0; i < L; i++) { int x = s[i]; o[0] += Pd(x); for (int z = 0; z < npl; z++) { int t = s[pl[(size_t)i * npl + z]]; double* e = o + 1 + 4 * psh[z]; e[0] += .5 * Q(x) * Q(t); e[1] += .5 * Sz(x) * Sz(t); e[2] += .5 * Pd(x) * Pd(t); e[3] += Q(x) * Pd(t); } local(s, i, 1, o + np); } }
  void delta(int8_t* s, int a, int b, int na, int nb, double* o) const { memset(o, 0, 8 * K); int np = 1 + 4 * nsh, oa = s[a], ob = s[b]; dpair(s, a, oa, na, o); s[a] = na; dpair(s, b, ob, nb, o); s[a] = oa;
    int c[18], k = 0; auto add = [&](int j) { for (int z = 0; z < k; z++) if (c[z] == j) return; c[k++] = j; }; add(a); add(b); for (int d = 0; d < 4; d++) { add(nn[4 * a + d]); add(nn[4 * b + d]); add(dg[4 * a + d]); add(dg[4 * b + d]); }
    for (int z = 0; z < k; z++) local(s, c[z], -1, o + np); s[a] = na; s[b] = nb; for (int z = 0; z < k; z++) local(s, c[z], 1, o + np); s[a] = oa; s[b] = ob; } };
extern "C" {
int rat_f(int L, int N, int K, const int* nn, const int* nb, double U, const float* W, const double* w, const double* u, const double* v, int n, const int8_t* conf, double* ol, float* out) { return rat_<float>(L, N, K, nn, nb, U, W, w, u, v, n, conf, ol, out); }
int rat_d(int L, int N, int K, const int* nn, const int* nb, double U, const double* W, const double* w, const double* u, const double* v, int n, const int8_t* conf, double* ol, float* out) { return rat_<double>(L, N, K, nn, nb, U, W, w, u, v, n, conf, ol, out); }
int nfeat(int nsh) { return 1 + 4 * nsh + F::LOC; }
// O[n][K] and D[n][K] = sum over hops of term * (O(x') - O(x)); e[n] = local energy
void dvec(int L, const int* nn, const int* dg, int npl, const int* pl, const int* psh, int nsh, double U, int n, const int8_t* conf, const float* r, double* e, double* O, double* D) { F f{L, npl, nn, dg, pl, psh, nsh, nfeat(nsh)};
  #pragma omp parallel for schedule(dynamic, 4)
  for (int z = 0; z < n; z++) { std::vector<int8_t> s(conf + (size_t)z * L, conf + (size_t)(z + 1) * L); std::vector<double> d(f.K); double* o = D + (size_t)z * f.K; memset(o, 0, 8 * f.K); f.full(s.data(), O + (size_t)z * f.K); double E = 0; for (int i = 0; i < L; i++) E += U * (s[i] == 3);
    for (int i = 0; i < L; i++) for (int k = 0; k < 8; k++) { double x = r[(size_t)z * 8 * L + 8 * i + k]; int j = nn[4 * i + k / 2], bit = 1 + k % 2; if (!(s[i] & bit) || (s[j] & bit)) continue; E += x; f.delta(s.data(), i, j, s[i] ^ bit, s[j] ^ bit, d.data()); for (int q = 0; q < f.K; q++) o[q] += x * d[q]; } e[z] = E; } }
// local energies of the state times exp(lam . O), for nl parameter vectors
void rew(int L, const int* nn, const int* dg, int npl, const int* pl, const int* psh, int nsh, double U, int n, const int8_t* conf, const float* r, int nl, const double* lam, double* e) { F f{L, npl, nn, dg, pl, psh, nsh, nfeat(nsh)};
  #pragma omp parallel for schedule(dynamic, 4)
  for (int z = 0; z < n; z++) { std::vector<int8_t> s(conf + (size_t)z * L, conf + (size_t)(z + 1) * L); std::vector<double> d(f.K); double* o = e + (size_t)z * nl; double E = 0; for (int i = 0; i < L; i++) E += U * (s[i] == 3); for (int q = 0; q < nl; q++) o[q] = E;
    for (int i = 0; i < L; i++) for (int k = 0; k < 8; k++) { double x = r[(size_t)z * 8 * L + 8 * i + k]; int j = nn[4 * i + k / 2], bit = 1 + k % 2; if (!(s[i] & bit) || (s[j] & bit)) continue; f.delta(s.data(), i, j, s[i] ^ bit, s[j] ^ bit, d.data()); for (int q = 0; q < nl; q++) { double a = 0; for (int y = 0; y < f.K; y++) a += lam[q * f.K + y] * d[y]; o[q] += x * exp(a); } } } }
// lam . (feature change) for every allowed hop, in the same hop order as ext.cpp
void hopj(int L, const int* nn, const int* dg, int npl, const int* pl, const int* psh, int nsh, double U, int n, const int8_t* conf, int nl, const double* lam, float* out, const int64_t* ptr) { F f{L, npl, nn, dg, pl, psh, nsh, nfeat(nsh)};
  #pragma omp parallel for schedule(dynamic, 4)
  for (int z = 0; z < n; z++) { std::vector<int8_t> s(conf + (size_t)z * L, conf + (size_t)(z + 1) * L); std::vector<double> d(f.K); int64_t h = ptr[z];
    for (int i = 0; i < L; i++) for (int k = 0; k < 8; k++) { int j = nn[4 * i + k / 2], bit = 1 + k % 2; if (!(s[i] & bit) || (s[j] & bit)) continue; f.delta(s.data(), i, j, s[i] ^ bit, s[j] ^ bit, d.data()); for (int l = 0; l < nl; l++) { double a = 0; for (int y = 0; y < f.K; y++) a += lam[l * f.K + y] * d[y]; out[h * nl + l] = a; } h++; } } }
}
