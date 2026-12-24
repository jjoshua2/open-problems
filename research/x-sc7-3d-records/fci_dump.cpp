// Full configuration interaction for 7 electrons with parallel spins in a periodic cube, plane waves |n|^2 <= cut, total momentum 0, and the one-dimensional
// cubic symmetry of the closed-shell determinant. H = T/rs^2 + W/rs + Madelung/rs. All densities are solved together, since they share W.
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>
#include <algorithm>
#include <array>
#include <immintrin.h>
#include <omp.h>
using namespace std;
typedef uint64_t u64; typedef unsigned char u8;
const int N = 7;
int M; vector<array<int,3>> K; vector<int> n2; int R;
alignas(64) static u8 PERM[256][64]; static u8 CHI[64];           // PERM[orbital][op], CHI = 0xff where the character is -1
static int IDX[41][41][41];
static inline void canon(const u8 *o, u64 &best, int &sign, int &count) {   // o: 7 distinct orbitals in ascending order
    __m512i v[7]; for (int i = 0; i < 7; i++) v[i] = _mm512_load_si512(PERM[o[i]]);
    __mmask64 par = 0;
#define CE(a,b) { __m512i lo = _mm512_min_epu8(v[a], v[b]); par ^= _mm512_cmpeq_epu8_mask(lo, v[b]); v[b] = _mm512_max_epu8(v[a], v[b]); v[a] = lo; }
    CE(0,6) CE(2,3) CE(4,5) CE(0,2) CE(1,4) CE(3,6) CE(0,1) CE(2,5) CE(3,4) CE(1,2) CE(4,6) CE(2,3) CE(4,5) CE(1,2) CE(3,4) CE(5,6)
    __mmask64 live = (1ULL << 48) - 1; best = 0;
    for (int i = 0; i < 7; i++) {
        u8 m;
        __m512i x = _mm512_mask_blend_epi8(live, _mm512_set1_epi8((char)0xff), v[i]);
        __m256i y = _mm256_min_epu8(_mm512_castsi512_si256(x), _mm512_extracti64x4_epi64(x, 1));
        __m128i z = _mm_min_epu8(_mm256_castsi256_si128(y), _mm256_extracti128_si256(y, 1));
        z = _mm_min_epu8(z, _mm_srli_si128(z, 8)); z = _mm_min_epu8(z, _mm_srli_si128(z, 4)); z = _mm_min_epu8(z, _mm_srli_si128(z, 2)); z = _mm_min_epu8(z, _mm_srli_si128(z, 1));
        m = (u8)_mm_extract_epi8(z, 0);
        live &= _mm512_cmpeq_epu8_mask(v[i], _mm512_set1_epi8((char)m)); best = best << 8 | m;
    }
    static const __mmask64 chi = _mm512_cmpeq_epu8_mask(_mm512_loadu_si512(CHI), _mm512_set1_epi8((char)0xff));
    __mmask64 s = (par ^ chi) & live; count = __builtin_popcountll(live);
    if (s == 0) sign = 1; else if (s == live) sign = -1; else sign = 0;
}
int main(int argc, char **argv) {
    int cut = atoi(argv[1]); double tol = argc > 2 ? atof(argv[2]) : 1e-9; vector<double> RS; for (int i = 3; i < argc; i++) RS.push_back(atof(argv[i])); if (RS.empty()) RS = {1, 2, 5, 10, 20, 50, 100};
    int nr = RS.size(); R = (int)floor(sqrt(cut + .01));
    vector<array<int,4>> tmp; for (int x = -R; x <= R; x++) for (int y = -R; y <= R; y++) for (int z = -R; z <= R; z++) { int s = x*x + y*y + z*z; if (s <= cut) tmp.push_back({s, x, y, z}); }
    sort(tmp.begin(), tmp.end()); M = tmp.size(); if (M > 255) { puts("too many"); return 1; }
    memset(IDX, -1, sizeof IDX); for (auto &t : tmp) { IDX[t[1]+20][t[2]+20][t[3]+20] = K.size(); K.push_back({t[1], t[2], t[3]}); n2.push_back(t[0]); }
    // symmetry operations
    int g = 0, P[6][3] = {{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
    for (int p = 0; p < 6; p++) for (int s = 0; s < 8; s++, g++) {
        auto img = [&](int o) { int a[3]; for (int d = 0; d < 3; d++) a[d] = K[o][P[p][d]] * ((s >> d & 1) ? -1 : 1); return IDX[a[0]+20][a[1]+20][a[2]+20]; };
        for (int o = 0; o < M; o++) PERM[o][g] = img(o);
        int inv = 0; for (int a = 0; a < 7; a++) for (int b = a + 1; b < 7; b++) inv += PERM[a][g] > PERM[b][g];
        CHI[g] = inv & 1 ? 0xff : 0;
    }
    // units: cube with rs = 1
    double V = 4 * M_PI / 3 * N, L = cbrt(V), G = 2 * M_PI / L, mad = -2.8372974794806 / L; double c0 = 4 * M_PI / V / (G * G);
    vector<double> v(13 * R * R * 4 + 10); for (size_t i = 1; i < v.size(); i++) v[i] = c0 / i;
    auto d2 = [&](int a, int b) { int x = K[a][0]-K[b][0], y = K[a][1]-K[b][1], z = K[a][2]-K[b][2]; return x*x + y*y + z*z; };
    vector<float> VV(M * M); vector<double> VD(M * M); for (int a = 0; a < M; a++) for (int b = 0; b < M; b++) VD[a*M+b] = a == b ? 0 : v[d2(a, b)];
    // pairs by total momentum
    int S = 4 * R + 1; vector<vector<array<u8,2>>> pairs(S * S * S); auto pk = [&](int x, int y, int z) { return ((x + 2*R) * S + y + 2*R) * S + z + 2*R; };
    for (int a = 0; a < M; a++) for (int b = a + 1; b < M; b++) pairs[pk(K[a][0]+K[b][0], K[a][1]+K[b][1], K[a][2]+K[b][2])].push_back({(u8)a, (u8)b});
    // enumerate canonical states
    vector<vector<u64>> part(omp_get_max_threads()); double t0 = omp_get_wtime();
    #pragma omp parallel for schedule(dynamic,1) collapse(2)
    for (int a = 0; a < M; a++) for (int b = 0; b < M; b++) { if (b <= a) continue; auto &out = part[omp_get_thread_num()];
        for (int c = b + 1; c < M; c++) for (int d = c + 1; d < M; d++) for (int e = d + 1; e < M; e++) {
            int x = -(K[a][0]+K[b][0]+K[c][0]+K[d][0]+K[e][0]), y = -(K[a][1]+K[b][1]+K[c][1]+K[d][1]+K[e][1]), z = -(K[a][2]+K[b][2]+K[c][2]+K[d][2]+K[e][2]);
            if (abs(x) > 2*R || abs(y) > 2*R || abs(z) > 2*R) continue;
            for (auto &q : pairs[pk(x, y, z)]) if (q[0] > e) { u8 o[7] = {(u8)a,(u8)b,(u8)c,(u8)d,(u8)e,q[0],q[1]}; u64 code = 0; for (int i = 0; i < 7; i++) code = code << 8 | o[i];
                u64 best; int s, cnt; canon(o, best, s, cnt); if (best == code && s) out.push_back(code); }
        } }
    vector<u64> st; for (auto &p : part) { st.insert(st.end(), p.begin(), p.end()); vector<u64>().swap(p); } sort(st.begin(), st.end()); size_t n = st.size();
    printf("cut %d M %d states %zu  (%.1f s)\n", cut, M, n, omp_get_wtime() - t0); fflush(stdout);
    // hash
    size_t H = 1; while (H < 2 * n) H <<= 1; vector<u64> hk(H, ~0ULL); vector<uint32_t> hv(H); auto h = [&](u64 c) { c ^= c >> 29; c *= 0x9E3779B97F4A7C15ULL; return (c ^ c >> 32) & (H - 1); };
    for (size_t i = 0; i < n; i++) { size_t p = h(st[i]); while (hk[p] != ~0ULL) p = (p + 1) & (H - 1); hk[p] = st[i]; hv[p] = i; }
    vector<double> T(n), D(n), rt(n);
    #pragma omp parallel for
    for (size_t i = 0; i < n; i++) { u8 o[7]; for (int k = 0; k < 7; k++) o[k] = st[i] >> (8 * (6 - k)) & 255; double t = 0, w = 0; for (int a = 0; a < 7; a++) { t += .5 * G * G * n2[o[a]]; for (int b = a + 1; b < 7; b++) w -= VD[o[a]*M+o[b]]; }
        u64 best; int s, c; canon(o, best, s, c); T[i] = t; D[i] = w; rt[i] = sqrt(48. / c); }
    // W on a block of nr vectors, without the diagonal of the pair itself (added from D)
    auto apply = [&](const vector<double> &x, vector<double> &y) {   // x, y: n * nr, interleaved
        #pragma omp parallel for schedule(dynamic,512)
        for (size_t i = 0; i < n; i++) {
            u8 o[7]; for (int k = 0; k < 7; k++) o[k] = st[i] >> (8 * (6 - k)) & 255; double acc[16] = {0}; bool occ[256] = {0}; for (int k = 0; k < 7; k++) occ[o[k]] = 1;
            for (int a = 0; a < 7; a++) for (int b = a + 1; b < 7; b++) { int ia = o[a], ib = o[b]; const double *va = &VD[ia*M], *vb = &VD[ib*M];
                for (auto &q : pairs[pk(K[ia][0]+K[ib][0], K[ia][1]+K[ib][1], K[ia][2]+K[ib][2])]) { if (occ[q[0]] || occ[q[1]]) continue;
                    double m = va[q[0]] - vb[q[0]]; if (m == 0) continue;
                    u8 w[7]; int k = 0, par = a + b - 1; // remove a and b, then insert q0 < q1 in order
                    u8 rest[5]; for (int c = 0; c < 7; c++) if (c != a && c != b) rest[k++] = o[c];
                    int r = 0, t = 0; bool f0 = 0, f1 = 0; while (t < 7) { if (!f0 && (r == 5 || q[0] < rest[r])) { par += t; w[t++] = q[0]; f0 = 1; } else if (f0 && !f1 && (r == 5 || q[1] < rest[r])) { par += t - 1; w[t++] = q[1]; f1 = 1; } else w[t++] = rest[r++]; }
                    u64 best; int s, c; canon(w, best, s, c); if (!s) continue;
                    size_t p = h(best); while (hk[p] != best) { if (hk[p] == ~0ULL) { p = ~0ULL; break; } p = (p + 1) & (H - 1); } if (p == ~0ULL) continue;
                    size_t j = hv[p]; double z = (par & 1 ? -m : m) * s * rt[i] / rt[j]; const double *xj = &x[j * nr]; for (int l = 0; l < nr; l++) acc[l] += z * xj[l]; } }
            for (int l = 0; l < nr; l++) y[i * nr + l] = acc[l] + D[i] * x[i * nr + l]; }
    };
    // Davidson for each density, with shared products
    vector<vector<double>> B, WB; vector<vector<vector<double>>> Hm(nr), Sm(nr); vector<double> E(nr, 0), res(nr, 1), last(nr, 9);
    vector<double> x(n * nr, 0.); size_t hf = lower_bound(st.begin(), st.end(), 0x00010203040506ULL >> 0) - st.begin(); hf = 0; for (int l = 0; l < nr; l++) x[hf * nr + l] = 1;
    printf("reference state %014llx, energy per electron at rs 1: %.6f\n", (unsigned long long)st[hf], (T[hf] + D[hf]) / N + mad / 2);
    for (int it = 0; it < 40; it++) {
        // orthonormalize the new block against the old ones, density by density
        for (int pass = 0; pass < 2; pass++) for (auto &b : B) { vector<double> s(nr, 0.); for (size_t i = 0; i < n; i++) for (int l = 0; l < nr; l++) s[l] += b[i*nr+l] * x[i*nr+l]; for (size_t i = 0; i < n; i++) for (int l = 0; l < nr; l++) x[i*nr+l] -= s[l] * b[i*nr+l]; }
        vector<double> s(nr, 0.); for (size_t i = 0; i < n; i++) for (int l = 0; l < nr; l++) s[l] += x[i*nr+l] * x[i*nr+l]; for (size_t i = 0; i < n; i++) for (int l = 0; l < nr; l++) x[i*nr+l] /= sqrt(s[l] + 1e-300);
        vector<double> y(n * nr); apply(x, y); B.push_back(x); WB.push_back(y); int m = B.size();
        double worst = 0; vector<double> nx(n * nr, 0.);
        for (int l = 0; l < nr; l++) { double r1 = 1 / RS[l]; vector<double> col(m, 0.);
            for (int k = 0; k < m; k++) { double q = 0; const double *b = B[k].data(), *w = WB[m-1].data(), *c = B[m-1].data(); 
                #pragma omp parallel for reduction(+:q)
                for (size_t i = 0; i < n; i++) q += b[i*nr+l] * (r1 * r1 * T[i] * c[i*nr+l] + r1 * w[i*nr+l]); col[k] = q; }
            auto &Hl = Hm[l]; for (auto &r : Hl) r.push_back(0); Hl.push_back(vector<double>(m)); for (int k = 0; k < m; k++) Hl[k][m-1] = Hl[m-1][k] = col[k];
            // lowest eigenpair by Jacobi
            vector<vector<double>> A = Hl, U(m, vector<double>(m, 0.)); for (int k = 0; k < m; k++) U[k][k] = 1;
            for (int sw = 0; sw < 60; sw++) { double off = 0; for (int p = 0; p < m; p++) for (int q = p + 1; q < m; q++) { off += A[p][q] * A[p][q]; if (fabs(A[p][q]) < 1e-300) continue; double th = (A[q][q] - A[p][p]) / (2 * A[p][q]), t = (th >= 0 ? 1 : -1) / (fabs(th) + sqrt(th * th + 1)), c = 1 / sqrt(t * t + 1), sn = t * c;
                for (int k = 0; k < m; k++) { double a = A[k][p], b = A[k][q]; A[k][p] = c * a - sn * b; A[k][q] = sn * a + c * b; } for (int k = 0; k < m; k++) { double a = A[p][k], b = A[q][k]; A[p][k] = c * a - sn * b; A[q][k] = sn * a + c * b; }
                for (int k = 0; k < m; k++) { double a = U[k][p], b = U[k][q]; U[k][p] = c * a - sn * b; U[k][q] = sn * a + c * b; } } if (off < 1e-30) break; }
            int lo = 0; for (int k = 1; k < m; k++) if (A[k][k] < A[lo][lo]) lo = k; double e = A[lo][lo]; double rr = 0; E[l] = e;
            #pragma omp parallel for reduction(+:rr)
            for (size_t i = 0; i < n; i++) { double a = 0, b = 0; for (int k = 0; k < m; k++) { a += U[k][lo] * B[k][i*nr+l]; b += U[k][lo] * WB[k][i*nr+l]; } double r = r1 * r1 * T[i] * a + r1 * b - e * a; rr += r * r; double den = r1 * r1 * T[i] + r1 * D[i] - e; if (fabs(den) < 1e-3 * r1 * r1) den = 1e-3 * r1 * r1; nx[i*nr+l] = -r / den; }
            res[l] = sqrt(rr) * RS[l] * RS[l]; worst = max(worst, res[l]); }
        printf("it %d (%.0f s)", it, omp_get_wtime() - t0); for (int l = 0; l < nr; l++) printf("  %.9f", E[l] / N + mad / 2 / RS[l]); printf("  res %.1e\n", worst); fflush(stdout);
        double move = 0; for (int l = 0; l < nr; l++) { move = max(move, fabs(E[l] - last[l]) / N * RS[l]); last[l] = E[l]; }
        if (move < tol) break; x = nx;
        // zero residual blocks stay harmless: they are normalized noise, removed by the projection
    }
    // dump: argv after rs list not used; write states and eigenvectors
    if (getenv("DUMP")) {
        FILE *f = fopen(getenv("DUMP"), "wb"); int mi = M, ni = (int)n; fwrite(&mi, 4, 1, f); fwrite(&ni, 4, 1, f); fwrite(&nr, 4, 1, f);
        for (auto &kk : K) { int a[3] = {kk[0], kk[1], kk[2]}; fwrite(a, 4, 3, f); }
        fwrite(st.data(), 8, n, f);
        for (int l = 0; l < nr; l++) { int m = B.size(); auto &Hl = Hm[l];
            vector<vector<double>> A = Hl, U(m, vector<double>(m, 0.)); for (int k = 0; k < m; k++) U[k][k] = 1;
            for (int sw = 0; sw < 60; sw++) { double off = 0; for (int p = 0; p < m; p++) for (int q = p + 1; q < m; q++) { off += A[p][q] * A[p][q]; if (fabs(A[p][q]) < 1e-300) continue; double th = (A[q][q] - A[p][p]) / (2 * A[p][q]), t = (th >= 0 ? 1 : -1) / (fabs(th) + sqrt(th * th + 1)), c = 1 / sqrt(t * t + 1), sn = t * c;
                for (int k = 0; k < m; k++) { double a = A[k][p], b = A[k][q]; A[k][p] = c * a - sn * b; A[k][q] = sn * a + c * b; } for (int k = 0; k < m; k++) { double a = A[p][k], b = A[q][k]; A[p][k] = c * a - sn * b; A[q][k] = sn * a + c * b; }
                for (int k = 0; k < m; k++) { double a = U[k][p], b = U[k][q]; U[k][p] = c * a - sn * b; U[k][q] = sn * a + c * b; } } if (off < 1e-30) break; }
            int lo = 0; for (int k = 1; k < m; k++) if (A[k][k] < A[lo][lo]) lo = k;
            vector<double> vec(n, 0.); for (size_t i = 0; i < n; i++) for (int k = 0; k < m; k++) vec[i] += U[k][lo] * B[k][i*nr+l];
            fwrite(&RS[l], 8, 1, f); fwrite(vec.data(), 8, n, f); }
        fclose(f);
    }
    for (int l = 0; l < nr; l++) printf("FCI cut %d M %d rs %g E/N %.10f\n", cut, M, RS[l], E[l] / N + mad / 2 / RS[l]);
}
