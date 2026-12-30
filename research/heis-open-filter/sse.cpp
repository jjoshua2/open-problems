// stochastic series expansion for the open L x L spin-1/2 Heisenberg model (Sandvik's basic scheme), ground-state energy per site from low temperature.
// sse L beta equilibration measurements seed
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <cstdint>
#include <algorithm>
using namespace std; static uint64_t s; static inline uint64_t rn() { s ^= s << 13; s ^= s >> 7; s ^= s << 17; return s * 2685821657736338717ULL; } static inline double r01() { return (rn() >> 11) * 0x1.0p-53; }
int main(int c, char **v) { int L = atoi(v[1]); double B = atof(v[2]); int eq = atoi(v[3]), ms = atoi(v[4]); s = 88172645463325252ull ^ (atoll(v[5]) * 0x9E3779B97F4A7C15ull); for (int i = 0; i < 100; i++) rn();
    int N = L * L; vector<int> b; for (int x = 0; x < L; x++) for (int y = 0; y < L; y++) { if (x + 1 < L) { b.push_back(x * L + y); b.push_back((x + 1) * L + y); } if (y + 1 < L) { b.push_back(x * L + y); b.push_back(x * L + y + 1); } }
    int nb = b.size() / 2, M = 100, n = 0; vector<int8_t> sp(N); for (int i = 0; i < N; i++) sp[i] = (i / L + i % L) & 1 ? 1 : -1; vector<int> op(M, 0), X, fr(N), la(N); double M2 = 0, M4 = 0, bn = 0, bs = 0, ss = 0; int blk = max(1, ms / 40); vector<double> bl;
    for (int it = -eq; it < ms; it++) {
        double pa = .5 * B * nb, pr = 1 / pa;
        for (int i = 0; i < M; i++) { int o = op[i]; if (!o) { int e = (rn() >> 32) % nb; if (sp[b[2 * e]] != sp[b[2 * e + 1]]) if (r01() * (M - n) < pa) { op[i] = 2 * (e + 1); n++; } } else if (!(o & 1)) { if (r01() < pr * (M - n + 1)) { op[i] = 0; n--; } } else { int e = o / 2 - 1; sp[b[2 * e]] = -sp[b[2 * e]]; sp[b[2 * e + 1]] = -sp[b[2 * e + 1]]; } }
        X.assign(4 * M, -1); fill(fr.begin(), fr.end(), -1); fill(la.begin(), la.end(), -1);
        for (int i = 0; i < M; i++) if (op[i]) { int e = op[i] / 2 - 1; for (int k = 0; k < 2; k++) { int q = b[2 * e + k], w = 4 * i + k; if (la[q] >= 0) { X[la[q]] = w; X[w] = la[q]; } else fr[q] = w; la[q] = w + 2; } }
        for (int q = 0; q < N; q++) if (fr[q] >= 0) { X[fr[q]] = la[q]; X[la[q]] = fr[q]; }
        for (int w0 = 0; w0 < 4 * M; w0 += 2) { if (X[w0] < 0) continue; int w = w0; if (rn() >> 63) { do { X[w] = -2; int u = w ^ 1; op[u / 4] ^= 1; w = X[u]; X[u] = -2; } while (w != w0); } else do { X[w] = -1; int u = w ^ 1; w = X[u]; X[u] = -1; } while (w != w0); }
        for (int q = 0; q < N; q++) { if (fr[q] >= 0) { if (X[fr[q]] == -2) sp[q] = -sp[q]; } else if (rn() >> 63) sp[q] = -sp[q]; }
        if (it < 0) { int m = n + n / 3; if (m > M) { op.resize(m, 0); M = m; } } else { double a = 0; for (int i = 0; i < N; i++) a += ((i / L + i % L) & 1 ? .5 : -.5) * sp[i]; a /= N; M2 += a * a / ms; M4 += a * a * a * a / ms; bs += n; if (it % blk == blk - 1) { bl.push_back(bs / blk); bs = 0; } } }
    { double a = 0; for (int i = 0; i < N; i++) a += ((i / L + i % L) & 1 ? .5 : -.5) * sp[i]; } double m = 0, q = 0; for (double z : bl) m += z; m /= bl.size(); for (double z : bl) q += (z - m) * (z - m); q = sqrt(q / bl.size() / (bl.size() - 1)); printf("L %d beta %g E/N %.7f +- %.7f  mz2 %.5f  mz4/mz2^2 %.4f\n", L, B, (-m / B + nb * .25) / N, q / B / N, M2, M4 / M2 / M2); }
