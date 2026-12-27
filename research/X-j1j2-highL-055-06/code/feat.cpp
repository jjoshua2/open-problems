// Extra local quantities, for finding out which further terms would help (features.py).  Not part of the entry.
#include "pair.cpp"
extern "C" int nfeat() { return 14; }
// per configuration and neighbour: E(J1 part), E(J2 part), pairs of bonds sharing a site 11, 12, 22, their diagonal part, R1, R2, szsz 1st 2nd 3rd neighbours, exchange of 3rd neighbours, sum r^3, sum |r| ; cl[b] = 0, 1, 2 for the neighbour class (class 2 bonds follow the nb bonds of H)
static void feats(const State &S, int nb, int nall, const int *bi, const int *bj, const double *J, const int *cl, const Near &nr, double *q) {
  const int N = S.N; std::fill(q, q + 14, 0.); vector<double> &sz = *new vector<double>(N); for (int i = 0; i < N; i++) sz[i] = .5 * S.spin[i];
  for (int b = 0; b < nall; b++) { int i = bi[b], j = bj[b]; double z = sz[i] * sz[j]; q[8 + cl[b]] += z; double r = 0; if (S.spin[i] != S.spin[j]) { if (S.spin[i] < 0) std::swap(i, j); r = S.ratio(i, j); }
    if (cl[b] == 2) { q[11] += .5 * r + z; continue; } q[cl[b]] += .5 * r + z; q[6 + cl[b]] += r * r; q[12] += r * r * r; q[13] += std::fabs(r); if (r == 0) continue; double diag = 0;
    for (int k = nr.ptr[b]; k < nr.ptr[b + 1]; k++) { int c = nr.idx[k], p = bi[c], l = bj[c]; int sp = p == i ? -1 : p == j ? 1 : S.spin[p], sq = l == i ? -1 : l == j ? 1 : S.spin[l]; diag += (sp == sq ? J[c] / 4 : -J[c] / 4) - (S.spin[p] == S.spin[l] ? J[c] / 4 : -J[c] / 4);
      if (sp == sq) continue; if (sp < 0) std::swap(p, l); double e; if (p == j && l == i) e = 1; else if (l == i) e = S.ratio(p, j); else if (p == j) e = S.ratio(i, l); else continue; q[2 + cl[b] + cl[c]] += .25 * e; }
    q[5] += .5 * J[b] * r * diag; }
  delete &sz; }
extern "C" void table_f(int N, int nb, int nall, const int *bi, const int *bj, const double *J, const int *cl, const double *f, const int *ptr, const int *idx, int ns, const int *x, double *o) {
  Lat L{N, N / 2, nb, bi, bj, J, f}; Near nr{ptr, idx};
#pragma omp parallel for schedule(dynamic, 1)
  for (int s = 0; s < ns; s++) { State S(L), A(L); S.set(x + size_t(s) * N); double *q = o + size_t(s) * (nb + 1) * 14; feats(S, nb, nall, bi, bj, J, cl, nr, q + size_t(nb) * 14);
    for (int b = 0; b < nb; b++) { double *p = q + size_t(b) * 14; std::fill(p, p + 14, 0.); int i = bi[b], j = bj[b]; if (S.spin[i] == S.spin[j]) continue; if (S.spin[i] < 0) std::swap(i, j); A.assign(S); A.swap(i, j); feats(A, nb, nall, bi, bj, J, cl, nr, p); } }
}
