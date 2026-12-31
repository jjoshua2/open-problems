// Terms of the "vibrations about the present positions" family with exact gradients.
// Forces f and stiffness D of a rounded pair potential w_ij/sqrt(t+a^2), w = 1 (charge, letters f D) or sigma_i sigma_j (spin, letters s S).
// A term is a word: "f DD f" -> f.D.D.f, "tr DDS" -> Tr DDS; on-site terms use the 2x2 diagonal blocks of D only.
#include <cmath>
#include <cstring>
#include <string>
#include <vector>
#include <sstream>
#include <omp.h>
constexpr int N = 26, U = 13, H = 52; using V = double[H]; struct M { double a[H][H]; };
static const double L = std::sqrt(N * M_PI), k = 2 * M_PI / L;
struct Geo {
    double w[2][N][N], p1[N][N][2], p2[N][N][3], p3[N][N][4], f[2][H]; M D[2];
    void make(const double* x, double a) {
        for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) {
            w[0][i][j] = i != j; w[1][i][j] = i == j ? 0 : ((i < U) == (j < U) ? 1 : -1); double t = 0, d[2][3];
            for (int c = 0; c < 2; ++c) { double z = k * (x[2*i+c] - x[2*j+c]), C = std::cos(z), S = std::sin(z), v = 1 - C, g0 = v*(1+v/6+2*v*v/45), g1 = 1+v/3+2*v*v/15, g2 = 1./3+4*v/15, g3 = 4./15;
                t += 2*g0/(k*k); d[c][0] = 2/k*g1*S; d[c][1] = 2*(g2*S*S + g1*C); d[c][2] = 2*k*(g3*S*S*S + 3*g2*S*C - g1*S); }
            double q = 1/(t + a*a), h = std::sqrt(q), h1 = -.5*h*q, h2 = .75*h*q*q, h3 = -1.875*h*q*q*q, A = d[0][0], B = d[1][0];
            p1[i][j][0] = h1*A; p1[i][j][1] = h1*B; p2[i][j][0] = h2*A*A + h1*d[0][1]; p2[i][j][1] = h2*A*B; p2[i][j][2] = h2*B*B + h1*d[1][1];
            p3[i][j][0] = h3*A*A*A + 3*h2*A*d[0][1] + h1*d[0][2]; p3[i][j][1] = h3*A*A*B + h2*d[0][1]*B; p3[i][j][2] = h3*A*B*B + h2*d[1][1]*A; p3[i][j][3] = h3*B*B*B + 3*h2*B*d[1][1] + h1*d[1][2]; }
        for (int s = 0; s < 2; ++s) { std::memset(&D[s], 0, sizeof(M)); std::memset(f[s], 0, sizeof(V));
            for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) if (i != j) { double q = w[s][i][j]; for (int c = 0; c < 2; ++c) { f[s][2*i+c] += q*p1[i][j][c]; for (int e = 0; e < 2; ++e) { double z = q*p2[i][j][c+e]; D[s].a[2*i+c][2*j+e] = -z; D[s].a[2*i+c][2*i+e] += z; } } } }
    }
    void third(int s, int i, int j, double a, double b, double c, double* o) const { const double* p = p3[i][j]; double q = w[s][i][j]; o[2*i] += q*(a*p[0] + b*p[1] + c*p[2]); o[2*i+1] += q*(a*p[1] + b*p[2] + c*p[3]); }  // a,b,c = xx, xy+yx, yy
    void cub(int s, const double* l, const double* r, double m, double* o) const { for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) if (i != j) { double lx = l[2*i]-l[2*j], ly = l[2*i+1]-l[2*j+1], rx = r[2*i]-r[2*j], ry = r[2*i+1]-r[2*j+1]; third(s, i, j, m*lx*rx, m*(lx*ry+ly*rx), m*ly*ry, o); } }
    void tr(int s, const M& Q, double m, double* o) const { auto e = [&](int i, int j, int c, int d) { return Q.a[2*i+c][2*i+d] + Q.a[2*j+c][2*j+d] - Q.a[2*i+c][2*j+d] - Q.a[2*j+c][2*i+d]; };
        for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) if (i != j) third(s, i, j, m*e(i,j,0,0), m*(e(i,j,0,1)+e(i,j,1,0)), m*e(i,j,1,1), o); }
};
static void mv(const M& A, const double* x, double* y) { for (int i = 0; i < H; ++i) { double t = 0; for (int j = 0; j < H; ++j) t += A.a[i][j]*x[j]; y[i] = t; } }
static void mm(const M& A, const M& B, M& C) { std::memset(&C, 0, sizeof(M)); for (int i = 0; i < H; ++i) for (int l = 0; l < H; ++l) { double q = A.a[i][l]; for (int j = 0; j < H; ++j) C.a[i][j] += q*B.a[l][j]; } }
static double chain(const Geo& g, int u, const std::string& W, int v, double* o) {
    int n = W.size(); V l[8], r[8], t; std::memcpy(l[0], g.f[u], sizeof(V)); std::memcpy(r[n], g.f[v], sizeof(V)); auto ty = [&](int i) { return W[i] == 'S'; };
    for (int i = 0; i < n; ++i) mv(g.D[ty(i)], l[i], l[i+1]); for (int i = n; i > 0; --i) mv(g.D[ty(i-1)], r[i], r[i-1]);
    double e = 0; for (int i = 0; i < H; ++i) e += l[0][i]*r[0][i];
    mv(g.D[u], r[0], t); for (int i = 0; i < H; ++i) o[i] += t[i]; mv(g.D[v], l[n], t); for (int i = 0; i < H; ++i) o[i] += t[i];
    for (int i = 0; i < n; ++i) g.cub(ty(i), l[i], r[i+1], 1, o); return e;
}
static double trace(const Geo& g, const std::string& W, double* o) {
    int n = W.size(); double e = 0; bool uni = W.find(W[0] == 'D' ? 'S' : 'D') == std::string::npos; M a, b;
    for (int s = 0; s < (uni ? 1 : n); ++s) { std::memcpy(&a, &g.D[W[(s+1)%n] == 'S'], sizeof(M)); for (int i = 2; i < n; ++i) { mm(a, g.D[W[(s+i)%n] == 'S'], b); std::memcpy(&a, &b, sizeof(M)); }
        int c = W[s] == 'S'; if (!s) for (int i = 0; i < H; ++i) for (int j = 0; j < H; ++j) e += a.a[i][j]*g.D[c].a[j][i]; g.tr(c, a, uni ? n : 1, o); }
    return e;
}
static double site(const Geo& g, const std::string& W, double* o) {
    M Q; std::memset(&Q, 0, sizeof(M)); V t{}, y; double e = 0; const double* f = g.f[0]; bool two = false;
    for (int i = 0; i < N; ++i) { double a = g.D[0].a[2*i][2*i], b = g.D[0].a[2*i][2*i+1], c = g.D[0].a[2*i+1][2*i+1], X = f[2*i], Y = f[2*i+1], q[3];
        if (W == "e2") { e += a*a+2*b*b+c*c; q[0] = 2*a; q[1] = 2*b; q[2] = 2*c; }
        else if (W == "e3") { double A = a*a+b*b, B = b*(a+c), C = b*b+c*c; e += A*a+2*B*b+C*c; q[0] = 3*A; q[1] = 3*B; q[2] = 3*C; }
        else if (W == "d2") { double T = a+c; e += T*T; q[0] = q[2] = 2*T; q[1] = 0; }
        else if (W == "fdf") { e += X*X*a+2*X*Y*b+Y*Y*c; t[2*i] = 2*(a*X+b*Y); t[2*i+1] = 2*(b*X+c*Y); q[0] = X*X; q[1] = X*Y; q[2] = Y*Y; two = true; }
        else { double F = X*X+Y*Y; e += F*F; t[2*i] = 4*F*X; t[2*i+1] = 4*F*Y; q[0] = q[1] = q[2] = 0; two = true; }
        Q.a[2*i][2*i] = q[0]; Q.a[2*i][2*i+1] = Q.a[2*i+1][2*i] = q[1]; Q.a[2*i+1][2*i+1] = q[2]; }
    if (two) { mv(g.D[0], t, y); for (int i = 0; i < H; ++i) o[i] += y[i]; } if (W != "f4") g.tr(0, Q, 1, o); return e;
}
extern "C" void terms(const double* x, int m, const double* widths, int nw, const char* words, int nt, float* F, float* G) {
    std::vector<std::vector<std::string>> w; std::stringstream ss(words); std::string line; while (std::getline(ss, line, ';')) { std::stringstream q(line); std::vector<std::string> v; std::string z; while (q >> z) v.push_back(z); w.push_back(v); }
#pragma omp parallel for schedule(dynamic, 16)
    for (int s = 0; s < m; ++s) { static thread_local Geo g; for (int a = 0; a < nw; ++a) { g.make(x + H*s, widths[a]); for (int i = 0; i < nt; ++i) { V o{}; auto& v = w[i]; double e = v[0] == "tr" ? trace(g, v[1], o) : v[0] == "site" ? site(g, v[1], o) : chain(g, v[0] == "s", v.size() == 3 ? v[1] : "", v.back() == "s", o);
        long q = (long)s*nw*nt + a*nt + i; F[q] = e; for (int j = 0; j < H; ++j) G[q*H + j] = o[j]; } } }
}
// raw pieces for spectral functions: f (H), D (H x H) for charge, and the contraction grad = Tr(Q dD) for nq matrices Q per configuration
extern "C" void pieces(const double* x, int m, double a, int s, double* f, double* D) {
#pragma omp parallel for
    for (int i = 0; i < m; ++i) { static thread_local Geo g; g.make(x + H*i, a); std::memcpy(f + H*i, g.f[s], sizeof(V)); std::memcpy(D + (long)H*H*i, &g.D[s], sizeof(M)); }
}
extern "C" void contract(const double* x, int m, double a, int s, int nq, const double* Q, double* o) {
#pragma omp parallel for
    for (int i = 0; i < m; ++i) { static thread_local Geo g; g.make(x + H*i, a); for (int q = 0; q < nq; ++q) { double* t = o + (long)H*(i*nq + q); std::memset(t, 0, sizeof(V)); g.tr(s, *(const M*)(Q + (long)H*H*(i*nq + q)), 1, t); } }
}
