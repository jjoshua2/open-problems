// Off-diagonal observables of conditioned circuits (cbf.cpp): spin exchange, bond energies, one-body and pair density matrices, all as psi(x')/psi(x).
// One move replaces rows of the determinant in place, so it stands for c+_{new} c_{old} without a further sign.
#include "cbf.cpp"
template <class F> static int each(const Pars* p, int n, const int8_t* conf, F f) {
  Model m; *(Pars*)&m = *p; m.prep(); scipy_openblas_set_num_threads64_(1); int bad = 0;
  #pragma omp parallel reduction(+ : bad)
  { Chain<double> c, d; c.init(&m); d.init(&m);
    #pragma omp for schedule(dynamic, 1)
    for (int z = 0; z < n; z++) { memcpy(c.s.data(), conf + (size_t)z * m.L, m.L); if (!c.refresh()) { bad++; continue; } f(z, m, c, d); } }
  return bad; }
extern "C" {
// o[n][np]: S+_a S-_b + S-_a S+_b over 2 = Sx Sx + Sy Sy for a != b; exchanging the spins of a and b carries a factor -1
int oflip(const Pars* p, int n, const int8_t* conf, int np, const int* pr, float* o) {
  return each(p, n, conf, [&](int z, Model& m, Chain<double>& c, Chain<double>&) { c.cache(); for (int q = 0; q < np; q++) { int a = pr[2 * q], b = pr[2 * q + 1], x = c.s[a], y = c.s[b]; o[(size_t)z * np + q] = (x == 1 && y == 2) || (x == 2 && y == 1) ? (float)(-0.5 * c.prepare(a, b, y, x)) : 0.f; } }); }
// o[n][L][2]: sum over spins and both directions of c+_i c_j on the bonds i -> +y and i -> +x
int obond(const Pars* p, int n, const int8_t* conf, float* o) {
  return each(p, n, conf, [&](int z, Model& m, Chain<double>& c, Chain<double>&) { c.cache(); for (int i = 0; i < m.L; i++) for (int d = 0; d < 2; d++) { int j = m.nn[4 * i + 2 * d]; double v = 0; for (int bit = 1; bit <= 2; bit++) if ((c.s[i] ^ c.s[j]) & bit) v += c.prepare(i, j, c.s[i] ^ bit, c.s[j] ^ bit); o[((size_t)z * m.L + i) * 2 + d] = (float)v; } }); }
// o[n][np]: c+_{b up} c_{a up} for given pairs a != b (spin 1: the same for down)
int ogreen(const Pars* p, int n, const int8_t* conf, int np, const int* pr, float* o) {
  return each(p, n, conf, [&](int z, Model& m, Chain<double>& c, Chain<double>&) { c.cache(); for (int q = 0; q < np; q++) for (int t = 0; t < 2; t++) { int a = pr[2 * q], b = pr[2 * q + 1], bit = 1 << t; o[((size_t)z * np + q) * 2 + t] = (c.s[a] & bit) && !(c.s[b] & bit) ? (float)c.prepare(a, b, c.s[a] ^ bit, c.s[b] ^ bit) : 0.f; } }); }
// Pair transfer: up k -> i, down l -> m with l = k + beta and m = i + alpha. nref random (k, beta, i) per sample among the possible ones with dist(i, k) in the mask;
// id[n][nref][3] = k, beta, i; o[n][nref][4] = weight * c+_{i up} c_{k up} c+_{m down} c_{l down} for the four alpha. The mean over references is the sum over all (k, beta, i).
int opair(const Pars* p, int n, const int8_t* conf, uint64_t* rng, int nref, const int8_t* mask, int* id, float* o) {
  return each(p, n, conf, [&](int z, Model& m, Chain<double>& c, Chain<double>& d) {
    Rng r; memcpy(r.s, rng + 4 * (size_t)z, 32); std::vector<int> kb, to; for (int k = 0; k < m.L; k++) if (c.s[k] & 1) for (int e = 0; e < 4; e++) if (c.s[m.nn[4 * k + e]] & 2) kb.push_back(4 * k + e);
    for (int q = 0; q < nref; q++) {
      size_t u = (size_t)z * nref + q; for (int a = 0; a < 4; a++) o[4 * u + a] = 0; int x = kb[r.below(kb.size())], k = x / 4, l = m.nn[x]; to.clear(); for (int i = 0; i < m.L; i++) if (!(c.s[i] & 1) && mask[(size_t)k * m.L + i]) to.push_back(i);
      id[3 * u] = k; id[3 * u + 1] = x % 4; id[3 * u + 2] = 0; if (to.empty()) continue; int i = to[r.below(to.size())]; id[3 * u + 2] = i; double w = (double)kb.size() * to.size();
      d = c; double v = d.prepare(k, i, d.s[k] ^ 1, d.s[i] ^ 1); if (fabs(v) < 1e-12) continue; d.accept();
      for (int a = 0; a < 4; a++) { int y = m.nn[4 * i + a]; double g = y == l ? 1.0 : (d.s[y] & 2) ? 0.0 : d.prepare(l, y, d.s[l] ^ 2, d.s[y] ^ 2); o[4 * u + a] = (float)(w * v * g); }
    } memcpy(rng + 4 * (size_t)z, r.s, 32); }); }
}
