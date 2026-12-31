// Ground-state energies of the 3D electron gas in a periodic cube (closed shells, Gamma point), from random walks without fixed nodes. Their guide
// P = exp(J) sqrt(D^2 + soft^2), D the determinants of plane waves in units of their typical size, has no zeros.
//
//   walk fit   N_up N_dn rs params [iterations step rate]                      fit J by its energy; written to the file params
//   walk exact N_up N_dn rs params minutes step stride lags soft seed blocks out    imaginary-time correlation functions of a family of trial states. No fixed nodes
//   walk floor N_up N_dn rs params minutes step walkers                        lowest energy of the Hamiltonian whatever the symmetry: a floor under every state
//   walk fixed N_up N_dn rs params minutes step walkers                        fixed-node energy with the zeros of plane waves
//   walk check N_up N_dn rs params                                            derivatives, potential and speed
//
// `exact` is the correlation-function method of D. M. Ceperley and B. Bernu, J. Chem. Phys. 89, 6316 (1988). With f_a the trial states divided by P,
// H = -1/2 sum lap + V, E_P the local energy of P and W = exp(-int (E_P - E_0) dt) along the walk,
//     N_ab(t) = < f_a(0) W(0,t) f_b(t) >,     H_a(t) = < f_a(0) W(0,t) h(t) >,   h P = H (f_0 P)
// hold only states with the symmetry of the f_a. walk_fit.py takes the best mixture and the energy from them. It works in the dilute gas, where fermions
// and bosons have almost the same energy, so that the signal outlives the excited states.
// Units: lengths rs, energies divided by rs^2.
//
//   g++ -O3 -march=native -ffast-math -fopenmp -o walk walk.cpp
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <omp.h>
#include <random>
#include <string>
#include <vector>
using namespace std;
typedef vector<double> Vec;

const int NP = 128, DEG = 8, WD = 9;                  // most electrons; powers in the pair function of J and in the potential
const int WAVES = 128, TOP = 14, TOPJ = 6, MM = 3;    // density waves |n|^2 <= TOP carry the potential, |n|^2 <= TOPJ also enter J; largest component
int N, nu, nd, nwave, njwave, nshell, npar;
double rs, L, Li, rc, G0, volume, madelung, kinetic;
int wn[WAVES][3], wshell[WAVES], worbit[WAVES];       // half space of wave vectors, sorted by length
double wk2[WAVES], wpot[WAVES];                       // squared length; share of the potential
double pairpot[WD + 1], constant;                     // pair potential = (1 - r/rc)^3 (1/r + polynomial) inside rc + waves + constant
double pairj[DEG + 1], wavej[16];                     // J = sum_pairs (r - rc)^3 polynomial - sum_waves c |rho|^2
struct Orbital { int w; };                            // 1, then cos and sin of each density wave w
vector<Orbital> orbital[2];

// ---------------------------------------------------------------- potential
double ewald(const double *p) {
    double k = 5 / L, s = -M_PI / (k * k * volume);
    for (int a = -3; a <= 3; a++) for (int b = -3; b <= 3; b++) for (int c = -3; c <= 3; c++) {
        double x = p[0] + a * L, y = p[1] + b * L, z = p[2] + c * L, r = sqrt(x * x + y * y + z * z);
        s += erfc(k * r) / r;
    }
    for (int a = -8; a <= 8; a++) for (int b = -8; b <= 8; b++) for (int c = -8; c <= 8; c++) {
        int n = a * a + b * b + c * c; if (!n || n > 64) continue;
        double q = n * G0 * G0; s += 4 * M_PI / volume * exp(-q / (4 * k * k)) / q * cos(G0 * (a * p[0] + b * p[1] + c * p[2]));
    }
    return s;
}
// least squares by Gram-Schmidt, done twice for accuracy; rows of A are the basis functions
Vec least_squares(vector<Vec> A, Vec y) {
    int n = A.size(), m = y.size(); vector<Vec> R(n, Vec(n, 0.)); Vec c(n);
    auto dot = [m](const Vec &a, const Vec &b) { double s = 0; for (int i = 0; i < m; i++) s += a[i] * b[i]; return s; };
    for (int i = 0; i < n; i++) {
        for (int twice = 0; twice < 2; twice++) for (int j = 0; j < i; j++) { double q = dot(A[j], A[i]); R[j][i] += q; for (int k = 0; k < m; k++) A[i][k] -= q * A[j][k]; }
        R[i][i] = sqrt(dot(A[i], A[i])); for (double &x : A[i]) x /= R[i][i];
        c[i] = dot(A[i], y); for (int k = 0; k < m; k++) y[k] -= c[i] * A[i][k];
    }
    for (int i = n - 1; i >= 0; i--) { for (int j = i + 1; j < n; j++) c[i] -= R[i][j] * c[j]; c[i] /= R[i][i]; }
    return c;
}
void split_potential() {
    int orbits = worbit[nwave - 1] + 1, n = WD + 2 + orbits, m = 4000; vector<Vec> A(n, Vec(m)); Vec y(m); mt19937_64 g(1); uniform_real_distribution<double> U(-L / 2, L / 2);
    vector<array<double, 3>> P(m); for (auto &p : P) p = {U(g), U(g), U(g)};
    #pragma omp parallel for
    for (int k = 0; k < m; k++) {
        const double *p = P[k].data(); double r = sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]), t = r < rc ? pow(1 - r / rc, 3) : 0; y[k] = ewald(p) - t / r;
        for (int l = 0; l <= WD; l++) A[l][k] = t * pow(r / rc, l);
        A[WD + 1][k] = 1; for (int o = 0; o < orbits; o++) A[WD + 2 + o][k] = 0;
        for (int w = 0; w < nwave; w++) A[WD + 2 + worbit[w]][k] += cos(G0 * (wn[w][0] * p[0] + wn[w][1] * p[1] + wn[w][2] * p[2]));
    }
    Vec c = least_squares(A, y); double worst = 0, sum = 0;
    for (int k = 0; k < m; k++) { double e = y[k]; for (int i = 0; i < n; i++) e -= c[i] * A[i][k]; worst = max(worst, fabs(e)); sum += e * e; }
    if (sqrt(sum / m) * L > 1e-5) { printf("potential: error %.1e / L, too large\n", sqrt(sum / m) * L); exit(1); }
    for (int l = 0; l <= WD; l++) pairpot[l] = c[l] / pow(rc, l);
    constant = c[WD + 1]; for (int w = 0; w < nwave; w++) wpot[w] = c[WD + 2 + worbit[w]] / 2;          // cos sums over pairs: (|rho|^2 - N) / 2
}

// ---------------------------------------------------------------- guiding function
struct State {
    alignas(64) double x[3][NP] = {}, g[3][NP] = {}, c[3][MM + 1][NP] = {}, s[3][MM + 1][NP] = {}; double lnp = 0, E = 0;      // positions, gradient of J, cos and sin of m G0 x; J, local energy
    State() { for (auto &a : c) fill(a[0], a[0] + NP, 1.); }
};
inline void wave(const State &S, int w, double *re, double *im) {
    const int *n = wn[w]; const double *a = S.c[0][n[0]], *b = S.s[0][n[0]], *c = S.c[1][abs(n[1])], *d = S.s[1][abs(n[1])], *e = S.c[2][abs(n[2])], *f = S.s[2][abs(n[2])]; double p = n[1] < 0 ? -1 : 1, q = n[2] < 0 ? -1 : 1;
    #pragma omp simd aligned(re, im, a, b, c, d, e, f : 64)
    for (int i = 0; i < N; i++) { double u = a[i] * c[i] - p * b[i] * d[i], v = p * a[i] * d[i] + b[i] * c[i]; re[i] = u * e[i] - q * v * f[i]; im[i] = q * u * f[i] + v * e[i]; }
}
void eval(State &S) {                                 // J, its gradient and the local energy of exp(J)
    double lap = 0, J = 0, pot = 0; for (int d = 0; d < 3; d++) memset(S.g[d], 0, N * sizeof(double));
    const double w3 = -1 / (rc * rc * rc); double *Gx = S.g[0], *Gy = S.g[1], *Gz = S.g[2]; const double *X = S.x[0], *Y = S.x[1], *Z = S.x[2];
    for (int i = 0; i < N - 1; i++) {
        double x = X[i], y = Y[i], z = Z[i], gx = 0, gy = 0, gz = 0;
        #pragma omp simd reduction(+ : lap, J, pot, gx, gy, gz)
        for (int j = i + 1; j < N; j++) {
            double dx = x - X[j], dy = y - Y[j], dz = z - Z[j]; dx -= L * nearbyint(dx * Li); dy -= L * nearbyint(dy * Li); dz -= L * nearbyint(dz * Li);
            double r = sqrt(dx * dx + dy * dy + dz * dz), ri = 1 / r, in = r < rc ? 1. : 0., t = r - rc, t2 = t * t * in, t3 = t2 * t;
            double p = pairj[DEG], p1 = 0, p2 = 0, v = pairpot[WD];                                       // p2: half the second derivative
            #define HORNER(l) p2 = p2 * r + p1; p1 = p1 * r + p; p = p * r + pairj[l];
            HORNER(7) HORNER(6) HORNER(5) HORNER(4) HORNER(3) HORNER(2) HORNER(1) HORNER(0)
            #define POWER(l) v = v * r + pairpot[l];
            POWER(8) POWER(7) POWER(6) POWER(5) POWER(4) POWER(3) POWER(2) POWER(1) POWER(0)
            double u1 = 3 * t2 * p + t3 * p1, u2 = 6 * t * in * p + 6 * t2 * p1 + 2 * t3 * p2, f = u1 * ri;
            pot += w3 * t3 * (ri + v); J += t3 * p; lap += 2 * (u2 + 2 * f);
            gx += f * dx; gy += f * dy; gz += f * dz; Gx[j] -= f * dx; Gy[j] -= f * dy; Gz[j] -= f * dz;
        }
        Gx[i] += gx; Gy[i] += gy; Gz[i] += gz;
    }
    for (int d = 0; d < 3; d++) {
        double *c1 = S.c[d][1], *s1 = S.s[d][1]; const double *x = S.x[d];
        #pragma omp simd
        for (int i = 0; i < N; i++) { c1[i] = cos(G0 * x[i]); s1[i] = sin(G0 * x[i]); }
        for (int m = 2; m <= MM; m++) {
            double *c = S.c[d][m], *s = S.s[d][m], *c0 = S.c[d][m - 1], *s0 = S.s[d][m - 1];
            #pragma omp simd
            for (int i = 0; i < N; i++) { c[i] = c0[i] * c1[i] - s0[i] * s1[i]; s[i] = s0[i] * c1[i] + c0[i] * s1[i]; }
        }
    }
    alignas(64) double re[NP], im[NP];
    for (int w = 0; w < nwave; w++) {
        wave(S, w, re, im); double a = 0, b = 0;
        #pragma omp simd reduction(+ : a, b)
        for (int i = 0; i < N; i++) { a += re[i]; b += im[i]; }
        double m = a * a + b * b; pot += wpot[w] * (m - N); if (w >= njwave) continue;
        double y = wavej[wshell[w]], f = 2 * y * G0, fx = f * wn[w][0], fy = f * wn[w][1], fz = f * wn[w][2]; J -= y * m; lap += 2 * y * wk2[w] * (m - N);
        #pragma omp simd
        for (int i = 0; i < N; i++) { double q = im[i] * a - re[i] * b; Gx[i] += fx * q; Gy[i] += fy * q; Gz[i] += fz * q; }
    }
    double gg = 0;
    #pragma omp simd reduction(+ : gg)
    for (int i = 0; i < N; i++) gg += Gx[i] * Gx[i] + Gy[i] * Gy[i] + Gz[i] * Gz[i];
    S.lnp = J; S.E = -.5 * (lap + gg) + rs * (pot + .5 * N * (N - 1) * constant + .5 * N * madelung);
}
void derivatives(const State &S, double *O) {         // of J with respect to the parameters
    memset(O, 0, npar * sizeof(double)); alignas(64) double re[NP], im[NP];
    for (int i = 0; i < N; i++) for (int j = i + 1; j < N; j++) {
        double r2 = 0; for (int q = 0; q < 3; q++) { double d = S.x[q][i] - S.x[q][j]; d -= L * nearbyint(d * Li); r2 += d * d; }
        double r = sqrt(r2), t = pow(r - rc, 3); if (r >= rc) continue;
        O[0] += t * (1 + 3 * r / rc); double q = t * r; for (int l = 2; l <= DEG; l++) O[l - 1] += q *= r;
    }
    for (int w = 0; w < njwave; w++) { wave(S, w, re, im); double a = 0, b = 0; for (int i = 0; i < N; i++) { a += re[i]; b += im[i]; } O[DEG + wshell[w]] -= a * a + b * b; }
}
void set_parameters(const Vec &p) {                   // the linear coefficient carries the cusp of two unlike particles
    pairj[0] = p[0]; pairj[1] = 3 * p[0] / rc - rs / (2 * rc * rc * rc); for (int l = 2; l <= DEG; l++) pairj[l] = p[l - 1]; for (int s = 0; s < nshell; s++) wavej[s] = p[DEG + s];
}

// ---------------------------------------------------------------- determinants and trial states
// determinant of plane waves for the electrons lo .. lo+n-1; its logarithmic gradient, and that gradient dotted into the one of J
double determinant(const State &S, int lo, int n, const vector<Orbital> &o, double (*grad)[NP], double &cross) {
    alignas(64) static thread_local double B[NP][NP], F[NP][NP]; alignas(64) double re[NP], im[NP]; double value = 1; int from[NP];
    for (int i = 0; i < n; i++) B[i][0] = 1;                                           // rows: electrons; F: the derivative along the wave vector
    for (int a = 1; a < n; a += 2) { wave(S, o[a].w, re, im); for (int i = 0; i < n; i++) { B[i][a] = F[a + 1][i] = re[lo + i]; B[i][a + 1] = im[lo + i]; F[a][i] = -im[lo + i]; } }
    for (int c = 0; c < n; c++) {                                                      // inverse in place
        int p = c; for (int i = c + 1; i < n; i++) if (fabs(B[i][c]) > fabs(B[p][c])) p = i;
        from[c] = p; if (p != c) { swap_ranges(B[p], B[p] + n, B[c]); value = -value; }
        double v = B[c][c]; if (fabs(v) < 1e-14) v = 1e-14; value *= v; v = 1 / v; B[c][c] = 1; double *r = B[c]; for (int k = 0; k < n; k++) r[k] *= v;
        for (int i = 0; i < n; i++) if (i != c) {
            double f = B[i][c], *q = B[i]; q[c] = 0;
            #pragma omp simd
            for (int k = 0; k < n; k++) q[k] -= f * r[k];
        }
    }
    for (int c = n - 1; c >= 0; c--) if (from[c] != c) for (int i = 0; i < n; i++) swap(B[i][c], B[i][from[c]]);
    for (int d = 0; d < 3; d++) {
        double *g = grad[d] + lo; memset(g, 0, n * sizeof(double));
        for (int a = 1; a < n; a++) {
            double k = G0 * wn[o[a].w][d]; const double *b = B[a], *f = F[a]; if (k == 0) continue;
            #pragma omp simd
            for (int i = 0; i < n; i++) g[i] += k * f[i] * b[i];
        }
        for (int i = 0; i < n; i++) cross += g[i] * S.g[d][lo + i];
    }
    return value;
}
// f_0 = D, the determinants. Then D times pair functions and density waves (equal and unlike spins apart), and D with the electrons displaced to first order by
// backflow, sum_i F_i . grad_i D. All have the symmetry of D. gd: gradient of ln|D|; D comes in divided by the guide
const int NB = 5, KS = 4, BF = 4, MF = 40; int nf; double middle[MF], width[MF];
void trial(const State &S, const double (*gd)[NP], double D, double cross, double *f, double &h) {
    static thread_local double F[2 * BF][3][NP]; alignas(64) double re[NP], im[NP];
    double p[2][NB] = {{0}}, w[2][KS] = {{0}}; int spins = nd ? 2 : 1, at = 1; f[0] = D; h = D * (S.E + kinetic - cross); if (nf == 1) return;
    memset(F, 0, sizeof F);
    for (int i = 0; i < N; i++) for (int j = i + 1; j < N; j++) {
        double d[3], r2 = 0; for (int q = 0; q < 3; q++) { d[q] = S.x[q][i] - S.x[q][j]; d[q] -= L * nearbyint(d[q] * Li); r2 += d[q] * d[q]; }
        if (r2 >= rc * rc) continue; double y = sqrt(r2) / rc, v = pow(1 - y, 3); int c = (i < nu) != (j < nu);
        for (int l = 0; l < NB; l++, v *= y) { p[c][l] += v; if (l < BF) for (int q = 0; q < 3; q++) { F[c * BF + l][q][i] += v * d[q]; F[c * BF + l][q][j] -= v * d[q]; } }
    }
    for (int k = 0; k < njwave && wshell[k] < KS; k++) {
        wave(S, k, re, im); double x[2] = {0, 0}, y[2] = {0, 0}; for (int i = 0; i < N; i++) { x[i >= nu] += re[i]; y[i >= nu] += im[i]; }
        for (int c = 0; c < 2; c++) { double q = c ? -1 : 1, u = x[0] + q * x[1], v = y[0] + q * y[1]; w[c][wshell[k]] += u * u + v * v; }
    }
    for (int c = 0; c < spins; c++) for (int l = 0; l < NB; l++) f[at++] = p[c][l];
    for (int c = 0; c < spins; c++) for (int l = 0; l < KS; l++) f[at++] = w[c][l];
    for (int c = 0; c < spins; c++) for (int l = 0; l < BF; l++) { double z = 0; for (int q = 0; q < 3; q++) for (int i = 0; i < N; i++) z += F[c * BF + l][q][i] * gd[q][i]; f[at++] = z; }
    for (int k = 1; k < at; k++) f[k] = D * (f[k] - middle[k]) / width[k];
}

// ---------------------------------------------------------------- walk
// The guide is exp(J) times 1 (BOSE), |D| (FIXED, whose zeros may not be crossed) or sqrt(D^2 + soft^2) (OPEN: it follows |D| but has no zeros)
enum Guide { BOSE, FIXED, OPEN }; double lnnorm = 0, soft = 1;                         // D is counted in units of exp(lnnorm), its typical size
struct Walker {
    State state[2]; int now = 0; double E[2], gd[2][3][NP], lnD[2], sign[2], cross[2], share[2] = {1, 1};     // two copies, the current one and the proposed one; share = D^2 / (D^2 + soft^2)
    Guide guide = BOSE; mt19937_64 rng; long accepted = 0, tried = 0; double pace = 1;                  // pace: share of the steps that are accepted, the speed of the walk's clock
    State &S() { return state[now]; }
    double uniform() { return (rng() >> 11) * 0x1p-53 + 0x1p-54; }
    void normals(double *z, int n) {
        alignas(64) double u[3 * NP + 8], v[3 * NP + 8]; int m = (n + 1) / 2; for (int i = 0; i < m; i++) u[i] = uniform(), v[i] = uniform();
        #pragma omp simd
        for (int i = 0; i < m; i++) { double r = sqrt(-2 * log(u[i])), a = 2 * M_PI * v[i]; u[i] = r * cos(a); v[i] = r * sin(a); }
        for (int i = 0; i < n; i++) z[i] = i < m ? u[i] : v[i - m];
    }
    void update(int k) {                              // everything that belongs to the positions of copy k
        State &T = state[k]; eval(T); E[k] = T.E; if (guide == BOSE) return;
        cross[k] = 0; double D = determinant(T, 0, nu, orbital[0], gd[k], cross[k]); if (nd) D *= determinant(T, nu, nd, orbital[1], gd[k], cross[k]);
        lnD[k] = log(fabs(D)) - lnnorm; sign[k] = D < 0 ? -1 : 1; E[k] += kinetic - cross[k]; if (guide == FIXED) return;
        double x = exp(2 * lnD[k]), y = x / (x + soft * soft), g2 = 0; for (int d = 0; d < 3; d++) for (int i = 0; i < N; i++) g2 += gd[k][d][i] * gd[k][d][i];
        share[k] = y; E[k] = T.E + y * (kinetic - cross[k]) - .5 * y * (1 - y) * g2;
    }
    double log_guide(int k) { return state[k].lnp + (guide == BOSE ? 0 : guide == FIXED ? lnD[k] : lnD[k] - .5 * log(share[k])); }
    // one step of all electrons, accepted or not; returns the exponent of the weight. A rejected step takes no time, so all of them count as pace * dt
    double step(double dt) {
        State &A = state[now], &B = state[1 - now]; int o = now, n = 1 - now; alignas(64) double z[3 * NP + 8]; normals(z, 3 * N); double sd = sqrt(dt), q = 0;
        auto drift = [&](int k, int i, double *v) {                                    // cut off near the zeros after C. J. Umrigar et al., J. Chem. Phys. 99, 2865 (1993)
            double v2 = 0; for (int d = 0; d < 3; d++) { v[d] = state[k].g[d][i] + (guide ? share[k] * gd[k][d][i] : 0); v2 += v[d] * v[d]; }
            double c = guide && v2 > 0 ? (sqrt(1 + 2 * v2 * dt) - 1) / (v2 * dt) : 1; for (int d = 0; d < 3; d++) v[d] *= c * dt;
        };
        for (int i = 0; i < N; i++) { double v[3]; drift(o, i, v); for (int d = 0; d < 3; d++) B.x[d][i] = A.x[d][i] + v[d] + sd * z[d * N + i]; }
        update(n); tried++; if (guide == FIXED && sign[n] != sign[o]) return pace * dt * E[o];
        for (int i = 0; i < N; i++) { double v[3]; drift(n, i, v); for (int d = 0; d < 3; d++) { double b = A.x[d][i] - B.x[d][i] - v[d]; q += z[d * N + i] * z[d * N + i] - b * b / dt; } }
        double la = 2 * (log_guide(n) - log_guide(o)) + .5 * q; if (la < 0 && uniform() >= exp(la)) return pace * dt * E[o];
        now = n; accepted++; return .5 * pace * dt * (E[o] + E[n]);
    }
    void trials(double *f, double &h) { trial(S(), gd[now], sign[now] * (guide == OPEN ? sqrt(share[now]) : 1), cross[now], f, h); }       // divided by the guide
    void start(uint64_t seed, int steps, Guide which) {
        rng.seed(seed); for (int d = 0; d < 3; d++) for (int i = 0; i < N; i++) S().x[d][i] = L * uniform();
        guide = BOSE; update(now); double dt = .15 / sqrt(3 * rs); for (int t = 0; t < steps; t++) step(dt * min(1., .02 + t / 300.));
        guide = which; update(now); if (which) for (int t = 0; t < steps / 2; t++) step(.5 * dt);
    }
};
double set_pace(vector<Walker> &w, double dt, int steps) {                             // measures the pace; returns the mean energy of the guide
    double E = 0; long a = 0, n = 0;
    #pragma omp parallel for reduction(+ : E, a, n)
    for (int k = 0; k < (int)w.size(); k++) { Walker &x = w[k]; x.accepted = x.tried = 0; x.pace = 1; for (int t = 0; t < steps; t++) E += x.step(dt) / dt; a += x.accepted; n += x.tried; x.accepted = x.tried = 0; }
    for (auto &x : w) x.pace = (double)a / n;
    return E / n;
}

// ---------------------------------------------------------------- the modes
void setup(bool need_closed_shells) {
    volume = 4 * M_PI / 3 * N; L = cbrt(volume); Li = 1 / L; rc = L / 2; G0 = 2 * M_PI / L; madelung = -2.8372974794806 / L; vector<array<int, 6>> all;
    for (int x = 0; x <= 3; x++) for (int y = -3; y <= 3; y++) for (int z = -3; z <= 3; z++) {
        int n = x * x + y * y + z * z; if (!n || n > TOP || (x == 0 && (y < 0 || (y == 0 && z < 0)))) continue;
        int a[3] = {x, abs(y), abs(z)}; sort(a, a + 3); all.push_back({n, a[2], a[1], x, y, z});
    }
    sort(all.begin(), all.end()); nwave = all.size(); njwave = nshell = 0; int orbits = -1;
    for (int w = 0; w < nwave; w++) {
        auto &a = all[w]; bool longer = !w || a[0] != all[w - 1][0]; orbits += longer || a[1] != all[w - 1][1] || a[2] != all[w - 1][2]; worbit[w] = orbits;
        if (a[0] <= TOPJ) { nshell += longer; wshell[w] = nshell - 1; njwave++; }
        for (int d = 0; d < 3; d++) wn[w][d] = a[3 + d]; wk2[w] = a[0] * G0 * G0;
    }
    npar = DEG + nshell; split_potential(); kinetic = 0; if (!need_closed_shells) return;
    for (int s = 0; s < 2; s++) {
        int n = s ? nd : nu; if (!n) continue; orbital[s].push_back({-1});
        for (int w = 0; w < nwave && (int)orbital[s].size() < n; w++) for (int twice = 0; twice < 2; twice++) orbital[s].push_back({w}), kinetic += .5 * wk2[w];
        int last = (int)orbital[s].size() / 2; if ((int)orbital[s].size() != n || wk2[last - 1] == wk2[last]) { puts("open shell"); exit(1); }
    }
}
Vec load(const char *file) {                          // parameters from the file, or the pair function of charged bosons in the random-phase approximation
    Vec p(npar); if (FILE *h = fopen(file, "r")) { int got = 0; for (double &x : p) got += fscanf(h, "%lf", &x); fclose(h); if (got == npar) return p; }
    int m = 1000; vector<Vec> A(npar + 1, Vec(m + npar + 1, 0.)); Vec y(m + npar + 1, 0.); mt19937_64 g(1); uniform_real_distribution<double> U(0, L / 2);
    for (int k = 0; k < m; k++) {
        double f = k < 200 ? .3 + .5 * k / 200 : 1, q[3] = {f * U(g), f * U(g), f * U(g)}, r = sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2]), t = r < rc ? pow(r - rc, 3) : 0;
        for (int a = -12; a <= 12; a++) for (int b = -12; b <= 12; b++) for (int c = -12; c <= 12; c++) {
            int n = a * a + b * b + c * c; if (!n || n > 144) continue; double k2 = n * G0 * G0; y[k] -= (sqrt(1 + 12 * rs / (k2 * k2)) - 1) * cos(G0 * (a * q[0] + b * q[1] + c * q[2])) / (2 * N);
        }
        y[k] += t * r * rs / (2 * rc * rc * rc); A[0][k] = t * (1 + 3 * r / rc); for (int l = 2; l <= DEG; l++) A[l - 1][k] = t * pow(r, l); A[npar][k] = 1;
        for (int w = 0; w < njwave; w++) A[DEG + wshell[w]][k] -= 2 * cos(G0 * (wn[w][0] * q[0] + wn[w][1] * q[1] + wn[w][2] * q[2]));
    }
    for (int i = 0; i <= npar; i++) { double s = 0; for (int k = 0; k < m; k++) s += A[i][k] * A[i][k]; A[i][m + i] = 1e-4 * sqrt(s); }       // keeps the fit tame
    Vec c = least_squares(A, y); c.pop_back(); return c;
}
void fit(Vec p, const char *file, int iterations, double dt, double rate) {                                             // stochastic reconfiguration
    int nw = 16 * omp_get_max_threads(), m = npar; vector<Walker> w(nw);
    #pragma omp parallel for
    for (int k = 0; k < nw; k++) w[k].start(77 + k, 600, BOSE);
    for (int it = 0; it < iterations; it++) {
        Vec A(m * m, 0.), b(m, 0.), O(m, 0.); double E = 0, E2 = 0, count = 0;
        #pragma omp parallel
        {
            Vec a(m * m, 0.), bb(m, 0.), o(m, 0.), q(m); double e = 0, e2 = 0, c = 0;
            #pragma omp for
            for (int k = 0; k < nw; k++) {
                w[k].update(w[k].now);
                for (int t = 0; t < 250; t++) {
                    for (int s = 0; s < 6; s++) w[k].step(dt);
                    derivatives(w[k].S(), q.data()); double el = w[k].S().E; e += el; e2 += el * el; c++;
                    for (int i = 0; i < m; i++) { o[i] += q[i]; bb[i] += q[i] * el; for (int j = 0; j < m; j++) a[i * m + j] += q[i] * q[j]; }
                }
            }
            #pragma omp critical
            { E += e; E2 += e2; count += c; for (int i = 0; i < m; i++) { O[i] += o[i]; b[i] += bb[i]; } for (int i = 0; i < m * m; i++) A[i] += a[i]; }
        }
        E /= count; E2 = E2 / count - E * E; vector<Vec> M(m, Vec(m + 1)); Vec sc(m); for (int i = 0; i < m; i++) sc[i] = sqrt(A[i * m + i] / count - O[i] / count * O[i] / count);
        for (int i = 0; i < m; i++) {
            for (int j = 0; j < m; j++) M[i][j] = (A[i * m + j] / count - O[i] / count * O[j] / count) / (sc[i] * sc[j]) + (i == j) * 1e-3;
            M[i][m] = -(b[i] / count - E * O[i] / count) / sc[i];
        }
        for (int c = 0; c < m; c++) for (int i = 0; i < m; i++) if (i != c) { double f = M[i][c] / M[c][c]; for (int k = c; k <= m; k++) M[i][k] -= f * M[c][k]; }
        for (int i = 0; i < m; i++) p[i] += rate * M[i][m] / M[i][i] / sc[i];
        long ac = 0, tr = 0; for (auto &x : w) ac += x.accepted, tr += x.tried;
        if (it % max(1, iterations / 8) == 0 || it == iterations - 1)
            printf("%3d  boson energy per electron %.8f(%.1e)  variance per electron %.3e  accepted %.3f\n", it, E / N / rs / rs, 3 * sqrt(E2 / count) / N / rs / rs, E2 / N / pow(rs, 4), (double)ac / tr), fflush(stdout);
        set_parameters(p);
    }
    FILE *h = fopen(file, "w"); for (double x : p) fprintf(h, "%.12g\n", x); fclose(h);
}
void project(Guide guide, double minutes, double dt, int nw) {                                                          // branching walk with a constant number of walkers
    vector<Walker> w(nw); double t0 = omp_get_wtime(), slowest = kinetic ? 2 * M_PI * M_PI / (L * L) * 2 : sqrt(3 * rs) / 3;        // excitation that dies out last: one step of a pair of fermions
    #pragma omp parallel for schedule(dynamic, 1)
    for (int k = 0; k < nw; k++) w[k].start(9000 + k, 400, guide);
    double ET = set_pace(w, dt, 300); const double E1 = ET, tau = dt * w[0].pace; const int every = 10; int memory = ceil(2 / slowest / (every * tau)), length = memory;
    mt19937_64 g(5); double T = 0, lnw = 0, best = 0, var = 0; Vec W(nw), past, num, den; vector<State> kept(nw); vector<int> source(nw);
    while (omp_get_wtime() - t0 < 60 * minutes) {
        double be = 0, bw = 0;
        for (int rep = 0; rep < length; rep++) {
            #pragma omp parallel for schedule(dynamic, 1)
            for (int k = 0; k < nw; k++) { double a = 0; for (int s = 0; s < every; s++) a += w[k].step(dt); W[k] = exp(-(a - every * tau * ET)); }
            double z = 0, e = 0; for (int k = 0; k < nw; k++) z += W[k], e += W[k] * w[k].E[w[k].now];
            // the product of the last mean weights undoes the effect of the constant population
            past.push_back(log(z / nw) + every * tau * (E1 - ET)); lnw += past.back(); if ((int)past.size() > memory) lnw -= past[past.size() - 1 - memory];
            double B = exp(lnw); be += B * e / z; bw += B; T += every * tau; ET += .05 * (e / z - ET);
            double u = (g() >> 11) * 0x1p-53, c = 0; int k = 0; for (int j = 0; j < nw; j++) { c += W[j] / z * nw; while (k < nw && k + u < c) source[k++] = j; } while (k < nw) source[k++] = nw - 1;
            for (int j = 0; j < nw; j++) if (source[j] != j) kept[j] = w[source[j]].S();
            #pragma omp parallel for schedule(dynamic, 1)
            for (int j = 0; j < nw; j++) if (source[j] != j) { w[j].S() = kept[j]; w[j].update(w[j].now); }
        }
        if (T > 5 / slowest) num.push_back(be), den.push_back(bw);
    }
    double a = 0, b = 0; for (size_t k = 0; k < num.size(); k++) a += num[k], b += den[k]; best = a / b; for (size_t k = 0; k < num.size(); k++) var += pow(num[k] - best * den[k], 2) / (b * b);
    long ac = 0, tr = 0; for (auto &x : w) ac += x.accepted, tr += x.tried;
    printf("%s  %2d+%-2d rs %g step %g walkers %d: %.8f(%.0f) Ha per electron, %zu blocks of %.2f, accepted %.4f, %.0f s\n", guide == FIXED ? "fixed nodes" : "floor", nu, nd, rs, dt, nw, best / N / rs / rs, 1e8 * sqrt(var) / N / rs / rs, num.size(), length * every * tau, (double)ac / tr, omp_get_wtime() - t0);
}
void scale_trial_states(uint64_t seed) {               // the typical size of D and the mean and spread of the others over D, from a short walk with D^2 exp(2J)
    int nw = 8 * omp_get_max_threads(); vector<Walker> w(nw); for (int k = 0; k < MF; k++) middle[k] = 0, width[k] = 1;
    Vec size(nw, 0.); vector<Vec> m1(nw, Vec(MF, 0.)), m2 = m1; const int records = 300; lnnorm = 0;
    #pragma omp parallel for
    for (int k = 0; k < nw; k++) {
        w[k].start(seed * 1000 + 200 + k, 1500, FIXED); double f[MF], h;
        for (int t = 0; t < records; t++) {
            for (int s = 0; s < 10; s++) w[k].step(.08 / sqrt(3 * rs));
            w[k].trials(f, h); size[k] += w[k].lnD[w[k].now]; for (int a = 1; a < nf; a++) { double x = f[a] / f[0]; m1[k][a] += x; m2[k][a] += x * x; }
        }
    }
    double n = nw * records; for (double x : size) lnnorm += x / n;
    for (int a = 1; a < nf; a++) { double x = 0, y = 0; for (int k = 0; k < nw; k++) x += m1[k][a] / n, y += m2[k][a] / n; middle[a] = x; width[a] = sqrt(y - x * x); }
}
void exact(double minutes, double dt, int stride, int lags, double softness, uint64_t seed, int blocks, const char *out) {
    int nw = 8 * omp_get_max_threads(); vector<Walker> w(nw); nf = 1 + (nd ? 2 : 1) * (NB + KS + BF); scale_trial_states(seed); soft = softness;
    #pragma omp parallel for
    for (int k = 0; k < nw; k++) w[k].start(seed * 1000 + k, 1500, OPEN);
    double E0 = set_pace(w, dt, 4000), tau = dt * w[0].pace;
    // every walker keeps its last records: the f_a, h, and the exponent of the weight so far
    int R = lags + 1, Q = nf + 2, nv = nf * nf + nf; vector<Vec> memory(nw, Vec(R * Q, 0.)); vector<long> count(nw, 0);
    FILE *fo = fopen(out, "wb"); double head[10] = {(double)nu, (double)nd, rs, tau, (double)stride, (double)lags, (double)nf, E0, 0, 0}; fwrite(head, 8, 10, fo);
    double t0 = omp_get_wtime(); long records = 4 * lags;
    for (int block = 0; block <= blocks; block++) {                                                                     // the first block only sets the length of the others
        Vec C(R * nv, 0.); double nrec = 0, boson = 0, tb = omp_get_wtime();
        #pragma omp parallel
        {
            Vec c(R * nv, 0.); double nr = 0, e = 0;
            #pragma omp for schedule(dynamic, 1)
            for (int k = 0; k < nw; k++) {
                Vec &M = memory[k]; double A = count[k] ? M[((count[k] - 1) % R) * Q + nf + 1] : 0;
                if (!count[k]) { w[k].trials(&M[0], M[nf]); M[nf + 1] = 0; count[k] = 1; }
                for (long rec = 0; rec < records; rec++) {
                    for (int s = 0; s < stride; s++) A += w[k].step(dt) - tau * E0;
                    double *q = &M[(count[k] % R) * Q]; w[k].trials(q, q[nf]); q[nf + 1] = A; count[k]++; e += w[k].S().E; nr++; if (count[k] <= lags) continue;
                    for (int l = 0; l <= lags; l++) {                                                                   // each pair of times also counts backwards
                        const double *o = &M[((count[k] - 1 - l) % R) * Q]; double W = .5 * exp(-(A - o[nf + 1])), *v = &c[l * nv];
                        for (int a = 0; a < nf; a++) {
                            double x = W * o[a], y = W * q[a], *u = v + a * nf;
                            #pragma omp simd
                            for (int b = 0; b < nf; b++) u[b] += x * q[b] + y * o[b];
                            v[nf * nf + a] += x * q[nf] + y * o[nf];
                        }
                    }
                }
            }
            #pragma omp critical
            { for (size_t i = 0; i < c.size(); i++) C[i] += c[i]; nrec += nr; boson += e; }
        }
        if (block == 0) { records = max(4L * lags, (long)(records * 60 * minutes / blocks / (omp_get_wtime() - tb))); continue; }
        boson /= nrec; for (double &x : C) x /= nrec; fwrite(&boson, 8, 1, fo); fwrite(C.data(), 8, C.size(), fo); fflush(fo);
    }
    fclose(fo); long ac = 0, tr = 0; for (auto &x : w) ac += x.accepted, tr += x.tried; printf("N %d %d rs %g step %g: accepted %.5f  steps %ld  %.0f s\n", nu, nd, rs, dt, (double)ac / tr, tr, omp_get_wtime() - t0);
}
void check() {                                        // analytic derivatives against finite differences, the potential against the Ewald sum, and the speed
    Walker w; w.start(1, 300, FIXED); lnnorm = w.lnD[w.now]; soft = .7; const double e = 1e-3; State &S = w.S(); double V = .5 * N * madelung;
    for (int i = 0; i < N; i++) for (int j = i + 1; j < N; j++) { double d[3]; for (int q = 0; q < 3; q++) { d[q] = S.x[q][i] - S.x[q][j]; d[q] -= L * nearbyint(d[q] * Li); } V += ewald(d); }
    for (Guide guide : {BOSE, FIXED, OPEN}) {
        w.guide = guide; w.update(w.now); double G = w.log_guide(w.now), E = w.E[w.now], lap = 0, worst = 0; static double g[3][NP]; for (int d = 0; d < 3; d++) for (int i = 0; i < N; i++) g[d][i] = S.g[d][i] + (guide ? w.share[w.now] * w.gd[w.now][d][i] : 0);
        for (int d = 0; d < 3; d++) for (int i = 0; i < N; i++) {
            double x = S.x[d][i], v[2]; for (int k = 0; k < 2; k++) { S.x[d][i] = x + (k ? e : -e); w.update(w.now); v[k] = w.log_guide(w.now); } S.x[d][i] = x;
            lap += (v[0] + v[1] - 2 * G) / (e * e) + g[d][i] * g[d][i]; worst = max(worst, fabs((v[1] - v[0]) / (2 * e) - g[d][i]));
        }
        w.update(w.now); double t0 = omp_get_wtime(); for (int k = 0; k < 3000; k++) w.update(w.now); t0 = omp_get_wtime() - t0;
        printf("%s  largest gradient error %.1e   local energy %.6f, by differences and Ewald sum %.6f   %.1f microseconds\n", guide == BOSE ? "exp(J)     " : guide == FIXED ? "|D| exp(J) " : "without zeros", worst, E, -.5 * lap + rs * V, 1e6 * t0 / 3000);
    }
    nf = 1 + (nd ? 2 : 1) * (NB + KS + BF); for (int k = 0; k < MF; k++) width[k] = 1; double f[MF], h, t0 = omp_get_wtime(); for (int k = 0; k < 500; k++) w.trials(f, h); printf("trial states %.1f microseconds\n", 2e3 * (omp_get_wtime() - t0));
}
int main(int argc, char **argv) {
    if (argc < 6) { puts("see the first lines of walk.cpp"); return 1; }
    string mode = argv[1]; nu = atoi(argv[2]); nd = atoi(argv[3]); N = nu + nd; rs = atof(argv[4]); if (N > NP) { puts("raise NP"); return 1; }
    setup(mode != "fit" && mode != "floor"); Vec p = load(argv[5]); set_parameters(p); auto arg = [&](int k, double other) { return argc > k ? atof(argv[k]) : other; };
    if (mode == "check") check();
    else if (mode == "fit") fit(p, argv[5], arg(6, 80), arg(7, .06 / sqrt(3 * rs)), arg(8, .006));
    else if (mode == "exact") exact(arg(6, 1), arg(7, .03 / sqrt(rs)), arg(8, 5), arg(9, 24), arg(10, 1), arg(11, 1), arg(12, 60), argv[13]);
    else if (mode == "floor" || mode == "fixed") project(mode == "fixed" ? FIXED : BOSE, arg(6, 1), arg(7, .03 / sqrt(rs)), arg(8, 256));
}
