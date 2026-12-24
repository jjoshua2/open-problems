// Coupled cluster doubles and perturbative triples for closed shells of the electron gas in a periodic cube at the Gamma point. No singles by momentum conservation.
// Spin is a fourth conserved label: v(p - q) vanishes between orbitals of different spin.
//   ./ccdt N_up N_dn rs cut [triples: 0/1] [damping] [kx ky kz: twist in units of 2 pi / L]
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <array>
#include <algorithm>
#include <omp.h>
using namespace std;
typedef vector<double> Vec;
int main(int argc, char **argv) {
    int nu = atoi(argv[1]), nd = atoi(argv[2]), no = nu + nd; double rs = atof(argv[3]); int cut = atoi(argv[4]), want = argc > 5 ? atoi(argv[5]) : 1; double mix = argc > 6 ? atof(argv[6]) : 0, t0 = omp_get_wtime(), tw[3] = {0, 0, 0}; if (argc > 9) for (int d = 0; d < 3; d++) tw[d] = atof(argv[7+d]);
    int R = floor(sqrt(cut + .01)) + (tw[0] != 0), S = 6 * R + 3; vector<array<int,4>> q; auto k2 = [&](int x, int y, int z) { return (x+tw[0])*(x+tw[0]) + (y+tw[1])*(y+tw[1]) + (z+tw[2])*(z+tw[2]); };
    for (int x = -R; x <= R; x++) for (int y = -R; y <= R; y++) for (int z = -R; z <= R; z++) { double s = k2(x, y, z); if (s <= cut + 1e-9) q.push_back({(int)lround(s * 1e6), x, y, z}); }
    sort(q.begin(), q.end()); int B = q.size(); bool two = nd > 0;
    // orbitals: occupied up, occupied down, then virtual up, virtual down
    vector<array<int,4>> k; for (int a = 0; a < nu; a++) k.push_back({q[a][1], q[a][2], q[a][3], 1}); for (int a = 0; a < nd; a++) k.push_back({q[a][1], q[a][2], q[a][3], -1});
    for (int a = nu; a < B; a++) k.push_back({q[a][1], q[a][2], q[a][3], 1}); if (two) for (int a = nd; a < B; a++) k.push_back({q[a][1], q[a][2], q[a][3], -1});
    int M = k.size(); if (q[nu][0] == q[nu-1][0] || (two && q[nd][0] == q[nd-1][0])) { puts("open shell"); return 1; }
    int H = 3 * R + 1; vector<int> look[2]; for (int s = 0; s < 2; s++) look[s].assign(S * S * S, -1); auto cell = [&](int x, int y, int z) { return ((x + H) * S + y + H) * S + z + H; };
    for (int a = 0; a < M; a++) look[k[a][3] > 0 ? 0 : 1][cell(k[a][0], k[a][1], k[a][2])] = a;
    auto find = [&](int x, int y, int z, int s) { if (abs(s) != 1 || abs(x) > R || abs(y) > R || abs(z) > R) return -1; return look[s > 0 ? 0 : 1][cell(x, y, z)]; };
    double N = no, V = 4 * M_PI / 3 * N, L = cbrt(V), G = 2 * M_PI / L, c0 = 4 * M_PI / V / (G * G) / rs, mad = -2.8372974794806 / L;
    vector<double> inv(12 * R * R * 4 + 100); for (size_t i = 1; i < inv.size(); i++) inv[i] = c0 / i;
    auto v = [&](int a, int b) { if (k[a][3] != k[b][3]) return 0.; int x = k[a][0]-k[b][0], y = k[a][1]-k[b][1], z = k[a][2]-k[b][2]; return inv[x*x+y*y+z*z]; };
    vector<double> vo(no * M), f(M); for (int m = 0; m < no; m++) for (int a = 0; a < M; a++) vo[m*M+a] = v(m, a);
    double hf = 0; for (int a = 0; a < M; a++) { double t = .5 * G * G * k2(k[a][0], k[a][1], k[a][2]) / rs / rs, x = 0; for (int m = 0; m < no; m++) x += vo[m*M+a]; f[a] = t - x; if (a < no) hf += t - .5 * x; }
    hf = hf / N + mad / 2 / rs;
    vector<int> pr((size_t)no * no * M, -1);
    for (int i = 0; i < no; i++) for (int j = 0; j < no; j++) for (int a = no; a < M; a++) { int b = i == j ? -1 : find(k[i][0]+k[j][0]-k[a][0], k[i][1]+k[j][1]-k[a][1], k[i][2]+k[j][2]-k[a][2], k[i][3]+k[j][3]-k[a][3]); if (b >= no && b != a) pr[(i*no+j)*(size_t)M+a] = b; }
    size_t D = (size_t)no * no * M; Vec T(D, 0.), W(D), X(D), Z(D), Q(D), TS(no * M), Fa(M), Fi(no);
    #define I3(i,j,a) (((size_t)(i) * no + (j)) * M + (a))
    double mp2 = 0; for (int i = 0; i < no; i++) for (int j = 0; j < no; j++) for (int a = no; a < M; a++) { int b = pr[I3(i,j,a)]; if (b < 0) continue; T[I3(i,j,a)] = (vo[i*M+a] - vo[j*M+a]) / (f[i] + f[j] - f[a] - f[b]); mp2 += .5 * vo[i*M+a] * T[I3(i,j,a)]; }
    // grid of the interaction as a dense table for each spin block: virtual-virtual and occupied-virtual
    vector<int> sb[2]; for (int a = no; a < M; a++) sb[k[a][3] > 0 ? 0 : 1].push_back(a);
    vector<Vec> hT, hE; double E = 0, old = 0; int it;
    for (it = 0; it < 300; it++) {
        #pragma omp parallel for schedule(dynamic,1) collapse(2)
        for (int i = 0; i < no; i++) for (int j = 0; j < no; j++) {                      // ladder, also at occupied a
            double *x = &X[I3(i,j,0)]; const double *t = &T[I3(i,j,0)]; for (int a = 0; a < M; a++) x[a] = 0; if (i <= j) continue;
            for (int s = 0; s < 2; s++) { vector<int> e; for (int a : sb[s]) if (pr[I3(i,j,a)] >= 0) e.push_back(a); if (e.empty()) continue;
                int n = e.size(); vector<float> ex(n), ey(n), ez(n); vector<double> et(n); for (int c = 0; c < n; c++) { ex[c] = k[e[c]][0]; ey[c] = k[e[c]][1]; ez[c] = k[e[c]][2]; et[c] = t[e[c]]; }
                auto one = [&](int a) { double r = 0; float ax = k[a][0], ay = k[a][1], az = k[a][2]; 
                    #pragma omp simd reduction(+:r)
                    for (int c = 0; c < n; c++) { float dx = ax - ex[c], dy = ay - ey[c], dz = az - ez[c], d = dx*dx + dy*dy + dz*dz; r += d > .5f ? et[c] / (double)d : 0.; } return r * c0; };
                for (int a : e) x[a] = one(a); for (int a = 0; a < no; a++) if ((k[a][3] > 0) == (s == 0)) x[a] = one(a); }
        }
        for (int i = 0; i < no; i++) for (int j = i + 1; j < no; j++) for (int a = 0; a < M; a++) X[I3(i,j,a)] = -X[I3(j,i,a)];
        fill(Fa.begin(), Fa.end(), 0.); for (int m = 0; m < no; m++) for (int n = 0; n < no; n++) for (int a = no; a < M; a++) Fa[a] -= T[I3(m,n,a)] * vo[m*M+a];
        for (int i = 0; i < no; i++) { Fi[i] = 0; for (int n = 0; n < no; n++) Fi[i] += X[I3(i,n,i)]; }
        for (int j = 0; j < no; j++) for (int a = 0; a < M; a++) { double s = 0; for (int n = 0; n < no; n++) s += T[I3(j,n,a)]; TS[j*M+a] = s; }
        #pragma omp parallel for schedule(dynamic,1) collapse(2)
        for (int m = 0; m < no; m++) for (int j = 0; j < no; j++) { double *z = &Q[I3(m,j,0)]; for (int a = 0; a < M; a++) z[a] = 0; for (int n = 0; n < no; n++) if (n != j) for (int b = no; b < M; b++) { int g = pr[I3(j,n,b)]; if (g >= 0) z[b] += T[I3(j,n,b)] * vo[m*M+g]; } }
        // with spin the factor v(m-e) in the quadratic ring needs the same treatment as TS: sum over n of T_jn^b with v(m-e) only where e = m+n-f is allowed; e does not depend on n
        #pragma omp parallel for schedule(dynamic,1) collapse(2)
        for (int i = 0; i < no; i++) for (int j = 0; j < no; j++) { double *z = &Z[I3(i,j,0)]; for (int a = 0; a < M; a++) z[a] = 0; if (i == j) continue;
            for (int m = 0; m < no; m++) { if (m == i) continue; double vmj = v(m, j);
                for (int a = no; a < M; a++) { int b = pr[I3(i,j,a)], e = pr[I3(i,m,a)]; if (b < 0 || e < 0) continue; double ve = vo[m*M+e]; 
                    // <mb||ej> = v(m-e) - v(m-j), each only between equal spins
                    z[a] += T[I3(i,m,a)] * (ve - vmj + .5 * (TS[j*M+b] * ve - Q[I3(m,j,b)])); } } }
        #pragma omp parallel for schedule(dynamic,1) collapse(2)
        for (int i = 0; i < no; i++) for (int j = 0; j < no; j++) { double *w = &W[I3(i,j,0)]; for (int a = 0; a < M; a++) w[a] = 0; if (i == j) continue;
            for (int a = no; a < M; a++) { int b = pr[I3(i,j,a)]; if (b < 0) continue; w[a] = vo[i*M+a] - vo[j*M+a] + X[I3(i,j,a)] + T[I3(i,j,a)] * (Fa[a] + Fa[b] - Fi[i] - Fi[j]) + Z[I3(i,j,a)] - Z[I3(j,i,a)] - Z[I3(i,j,b)] + Z[I3(j,i,b)]; }
            for (int m = 0; m < no; m++) { int n = find(k[i][0]+k[j][0]-k[m][0], k[i][1]+k[j][1]-k[m][1], k[i][2]+k[j][2]-k[m][2], k[i][3]+k[j][3]-k[m][3]); if (n < 0 || n >= no || n == m) continue; double g = .5 * (v(m, i) - v(m, j) + X[I3(i,j,m)]); for (int a = no; a < M; a++) w[a] += g * T[I3(m,n,a)]; }
            for (int a = no; a < M; a++) { int b = pr[I3(i,j,a)]; if (b < 0) { w[a] = 0; continue; } double den = f[i] + f[j] - f[a] - f[b]; w[a] = (w[a] + mix * den * T[I3(i,j,a)]) / (den * (1 + mix)); } }
        Vec err(D); for (size_t p = 0; p < D; p++) err[p] = W[p] - T[p]; hT.push_back(W); hE.push_back(err); if (hT.size() > 8) { hT.erase(hT.begin()); hE.erase(hE.begin()); }
        int m = hT.size(); if (m > 2) { vector<Vec> A(m + 1, Vec(m + 2, 0.)); double s = 0; for (int a = 0; a < m; a++) for (int b = 0; b <= a; b++) { double r = 0; const double *u = hE[a].data(), *w = hE[b].data();
                #pragma omp parallel for reduction(+:r)
                for (size_t p = 0; p < D; p++) r += u[p] * w[p]; A[a][b] = A[b][a] = r; s = max(s, r); } for (int a = 0; a < m; a++) { for (int b = 0; b < m; b++) A[a][b] /= s; A[a][a] *= 1 + 1e-13; A[a][m] = A[m][a] = -1; } A[m][m+1] = -1;
            for (int c = 0; c <= m; c++) { int p = c; for (int r = c; r <= m; r++) if (fabs(A[r][c]) > fabs(A[p][c])) p = r; swap(A[c], A[p]); for (int r = 0; r <= m; r++) if (r != c) { double g = A[r][c] / A[c][c]; for (int u = c; u <= m + 1; u++) A[r][u] -= g * A[c][u]; } }
            fill(T.begin(), T.end(), 0.); for (int c = 0; c < m; c++) { double g = A[c][m+1] / A[c][c]; for (size_t p = 0; p < D; p++) T[p] += g * hT[c][p]; } }
        else T = W;
        E = 0; for (int i = 0; i < no; i++) for (int j = 0; j < no; j++) for (int a = no; a < M; a++) E += .5 * vo[i*M+a] * T[I3(i,j,a)];
        if (fabs(E - old) < 1e-11 * N) break; if (!(fabs(E) < 1e4)) { puts("diverged"); return 1; } old = E;
    }
    if (const char *dump = getenv("DUMP")) { // amplitudes T(i j -> a b), i < j: k_i, k_j, k_a, 1 for unlike spins, N T
        FILE *o = fopen(dump, "w"); for (int i = 0; i < no; i++) for (int j = i + 1; j < no; j++) for (int a = no; a < M; a++) if (pr[I3(i,j,a)] >= 0 && T[I3(i,j,a)] != 0 && k[a][3] == k[i][3])
            fprintf(o, "%d %d %d  %d %d %d  %d %d %d  %d  %.10g\n", k[i][0], k[i][1], k[i][2], k[j][0], k[j][1], k[j][2], k[a][0], k[a][1], k[a][2], k[i][3] != k[j][3], N * T[I3(i,j,a)]);
        fclose(o); }
    double t3 = 0;
    if (want) for (int i = 0; i < no; i++) for (int j = i + 1; j < no; j++) {
        #pragma omp parallel for schedule(dynamic,4) reduction(+:t3)
        for (int a = no; a < M; a++) for (int l = j + 1; l < no; l++) { int P[4]; for (int d = 0; d < 4; d++) P[d] = k[i][d] + k[j][d] + k[l][d] - k[a][d]; int O[3] = {i, j, l};
            for (int b = a + 1; b < M; b++) { int c = find(P[0]-k[b][0], P[1]-k[b][1], P[2]-k[b][2], P[3]-k[b][3]); if (c <= b) continue; int A[3] = {a, b, c}; double w = 0;
                for (int x = 0; x < 3; x++) { int I = O[x], J = O[(x+1)%3], U = O[(x+2)%3]; for (int y = 0; y < 3; y++) { int a1 = A[y], b1 = A[(y+1)%3], c1 = A[(y+2)%3];
                    int e = pr[I3(J,U,a1)]; if (e >= 0) w += T[I3(J,U,a1)] * (v(e, b1) - v(e, c1));
                    int m = find(k[b1][0]+k[c1][0]-k[I][0], k[b1][1]+k[c1][1]-k[I][1], k[b1][2]+k[c1][2]-k[I][2], k[b1][3]+k[c1][3]-k[I][3]); if (m >= 0 && m < no && m != I) w -= T[I3(I,m,b1)] * (v(m, J) - v(m, U)); } }
                t3 += w * w / (f[i] + f[j] + f[l] - f[a] - f[b] - f[c]); } } }
    printf("N %d %d rs %g cut %d M %d HF %.9f MP2 %.9f CCD %.9f T %.4e its %d time %.1f\n", nu, nd, rs, cut, B, hf, mp2 / N, E / N, t3 / N, it, omp_get_wtime() - t0);
}
