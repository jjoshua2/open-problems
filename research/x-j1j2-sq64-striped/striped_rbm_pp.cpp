// Fast C++17 VMC + SR solver for 8x8 periodic square J1-J2:
// Psi(x) = det(F(up, dn)) * exp( 0.5 * sum_{i,j} V(r_i - r_j) x_i x_j
//                                + sum_{c=0}^{C-1} sum_{r in 8x8} log cosh(b_c + sum_d W_c(d) x_{r+d}) )
// where x_i in {-1, +1}, sum x_i = 0 (N=64, n_up=n_dn=32).
// Real parameters:
//   - F: 2x1 stripe-symmetric pair table (128 params: x%2 in {0,1}, dx in 0..7, dy in 0..7)
//   - V: 2D spin Jastrow v(dx, dy) with v(dx,dy) = v(-dx,-dy), v(0,0)=0 (35 params)
//   - RBM: C translation-invariant channels (each 64 weights + 1 bias, or stripe-periodic 2x1!)
//   - Optional exact 1-step Lanczos factor (1 + alpha * (E_L(x) - E_shift)) evaluated via exact H|Psi>.
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <algorithm>
#include <random>

static constexpr int L = 8;
static constexpr int N = 64;
static constexpr int NU = 32;

struct Bond { int i, j; double J; };

struct Lattice {
    std::vector<Bond> bonds;
    int disp[N][N]; // disp(i, j) = ((xj-xi+L)%L)*L + ((yj-yi+L)%L)
    int jast_cls[N][N];
    int n_jast;

    void init(double J2) {
        bonds.clear();
        auto ix = [](int x, int y) { return ((x % L + L) % L) * L + ((y % L + L) % L); };
        for (int x = 0; x < L; ++x)
            for (int y = 0; y < L; ++y) {
                int i = ix(x, y);
                bonds.push_back({i, ix(x + 1, y), 1.0});
                bonds.push_back({i, ix(x, y + 1), 1.0});
            }
        for (int x = 0; x < L; ++x)
            for (int y = 0; y < L; ++y) {
                int i = ix(x, y);
                bonds.push_back({i, ix(x + 1, y + 1), J2});
                bonds.push_back({i, ix(x + 1, y - 1), J2});
            }
        // Displacement table and symmetric Jastrow classes (dx, dy) ~ (-dx, -dy) ~ (dx, -dy) ~ (-dx, dy)
        // Keeping dx in 0..4, dy in 0..4 (excluding 0,0) preserves columnar stripe symmetry (x != y)!
        int map_d[5][5];
        std::memset(map_d, -1, sizeof(map_d));
        n_jast = 0;
        for (int dx = 0; dx <= 4; ++dx)
            for (int dy = 0; dy <= 4; ++dy) {
                if (dx == 0 && dy == 0) continue;
                map_d[dx][dy] = n_jast++;
            }
        for (int i = 0; i < N; ++i) {
            int xi = i / L, yi = i % L;
            for (int j = 0; j < N; ++j) {
                int xj = j / L, yj = j % L;
                int dx = (xj - xi + L) % L;
                int dy = (yj - yi + L) % L;
                disp[i][j] = dx * L + dy;
                int adx = std::min(dx, L - dx);
                int ady = std::min(dy, L - dy);
                jast_cls[i][j] = (i == j) ? -1 : map_d[adx][ady];
            }
        }
    }
};

// LU inversion of 32x32 matrix D -> B = D^{-1}, returns (log|det D|, sign in {+1,-1})
static std::pair<double, int> invert32(const double* D, double* B) {
    double A[NU][NU];
    int piv[NU];
    for (int i = 0; i < NU; ++i) {
        piv[i] = i;
        for (int j = 0; j < NU; ++j) A[i][j] = D[i * NU + j];
    }
    int sgn = 1;
    for (int k = 0; k < NU; ++k) {
        int best = k;
        double mx = std::fabs(A[k][k]);
        for (int i = k + 1; i < NU; ++i) {
            double v = std::fabs(A[i][k]);
            if (v > mx) { mx = v; best = i; }
        }
        if (mx < 1e-30) return {-1e30, 1};
        if (best != k) {
            std::swap(piv[k], piv[best]);
            for (int j = 0; j < NU; ++j) std::swap(A[k][j], A[best][j]);
            sgn = -sgn;
        }
        double inv = 1.0 / A[k][k];
        for (int i = k + 1; i < NU; ++i) {
            A[i][k] *= inv;
            double f = A[i][k];
            for (int j = k + 1; j < NU; ++j) A[i][j] -= f * A[k][j];
        }
    }
    double logabs = 0.0;
    for (int i = 0; i < NU; ++i) {
        if (A[i][i] < 0) sgn = -sgn;
        logabs += std::log(std::fabs(A[i][i]));
    }
    // Solve A * col = e_j for each j
    for (int j = 0; j < NU; ++j) {
        double y[NU];
        for (int i = 0; i < NU; ++i) y[i] = (piv[i] == j) ? 1.0 : 0.0;
        for (int i = 0; i < NU; ++i) {
            double s = y[i];
            for (int k = 0; k < i; ++k) s -= A[i][k] * y[k];
            y[i] = s;
        }
        for (int i = NU - 1; i >= 0; --i) {
            double s = y[i];
            for (int k = i + 1; k < NU; ++k) s -= A[i][k] * y[k];
            y[i] = s / A[i][i];
        }
        for (int i = 0; i < NU; ++i) B[i * NU + j] = y[i];
    }
    return {logabs, sgn};
}

struct Params {
    int n_rbm; // number of 2x1 stripe-translation-invariant RBM channels (each has 32 translations: x even, all y)
    double F[N][N]; // full pair table
    double V[N][N]; // symmetric Jastrow matrix (V[i][i]=0)
    // RBM: for channel c in 0..n_rbm-1, shift r = (2*px, py) in 32 shifts: theta_{c,r} = b_c + sum_j W[c][disp(r, j)] * x_j
    std::vector<double> rbm_b; // [n_rbm]
    std::vector<double> rbm_W; // [n_rbm * N]

    int n_params(const Lattice& lat) const {
        return 128 + lat.n_jast + n_rbm * (1 + N);
    }

    void unpack(const Lattice& lat, const double* p) {
        // 128 F params: (x_i % 2) * 64 + disp(i, j)
        for (int i = 0; i < N; ++i) {
            int par = (i / L) & 1;
            for (int j = 0; j < N; ++j) {
                F[i][j] = p[par * 64 + lat.disp[i][j]];
            }
        }
        const double* pv = p + 128;
        for (int i = 0; i < N; ++i) {
            V[i][i] = 0.0;
            for (int j = i + 1; j < N; ++j) {
                double v = pv[lat.jast_cls[i][j]];
                V[i][j] = V[j][i] = v;
            }
        }
        const double* pr = pv + lat.n_jast;
        rbm_b.resize(n_rbm);
        rbm_W.resize(n_rbm * N);
        for (int c = 0; c < n_rbm; ++c) {
            rbm_b[c] = pr[c * (1 + N)];
            for (int d = 0; d < N; ++d) rbm_W[c * N + d] = pr[c * (1 + N) + 1 + d];
        }
    }
};

struct StateEval {
    int up[NU], dn[NU], pos[N]; // pos[i] = index in up[] if x[i]>0 else index in dn[]
    double B[NU * NU]; // D^{-1} where D[a,b] = F[up[a]][dn[b]]
    double field_V[N]; // sum_j V[i][j] * x[j]
    std::vector<double> theta; // [n_rbm * 32]
    double logabs;
    int sgn; // includes (-1)^(sum up) for exact fermion ordering!
};

static inline double logcosh(double t) {
    double a = std::fabs(t);
    return a + std::log1p(std::exp(-2.0 * a)) - 0.6931471805599453;
}

static void eval_full(const Lattice& lat, const Params& P, const int8_t* x, StateEval& st) {
    int iu = 0, id = 0, sum_up = 0;
    for (int i = 0; i < N; ++i) {
        if (x[i] > 0) { st.up[iu] = i; st.pos[i] = iu++; sum_up += i; }
        else          { st.dn[id] = i; st.pos[i] = id++; }
    }
    double D[NU * NU];
    for (int a = 0; a < NU; ++a)
        for (int b = 0; b < NU; ++b)
            D[a * NU + b] = P.F[st.up[a]][st.dn[b]];
    auto [la, sg] = invert32(D, st.B);
    if (sum_up & 1) sg = -sg;

    double jast = 0.0;
    for (int i = 0; i < N; ++i) {
        double s = 0.0;
        for (int j = 0; j < N; ++j) s += P.V[i][j] * x[j];
        st.field_V[i] = s;
        jast += 0.5 * x[i] * s;
    }

    int C = P.n_rbm;
    st.theta.resize(C * 32);
    double rbm = 0.0;
    for (int c = 0; c < C; ++c) {
        const double* W = &P.rbm_W[c * N];
        double bc = P.rbm_b[c];
        for (int px = 0; px < L / 2; ++px) {
            for (int py = 0; py < L; ++py) {
                int r = (2 * px) * L + py;
                int tid = c * 32 + px * L + py;
                double t = bc;
                for (int j = 0; j < N; ++j) t += W[lat.disp[r][j]] * x[j];
                st.theta[tid] = t;
                rbm += logcosh(t);
            }
        }
    }
    st.logabs = la + jast + rbm;
    st.sgn = sg;
}

// Compute ratio psi(x with i <-> j) / psi(x) for x[i] = +1 (up[a]), x[j] = -1 (dn[b])
static inline double flip_ratio(const Lattice& lat, const Params& P, const StateEval& st, int i, int j) {
    int a = st.pos[i], b = st.pos[j];
    // Determinant ratio: swapping site i (up[a]) and site j (dn[b]):
    // new row a is F[j][dn[*]] (with dn[b] replaced by i -> F[j][i])
    // new col b is F[up[*]][i] (with up[a] replaced by j -> F[j][i])
    // Exact rank-2 determinant ratio (same as state.py: -P[b, a] with fermion sign!):
    // Wait: let's compute exact rank-2 matrix determinant lemma!
    // Let u_row[k] = F[j][dn[k]] - F[i][dn[k]] (for k != b), and at k=b: F[j][i] - F[i][j].
    // Actually simpler: change row a first (up[a]: i -> j), then col b (dn[b]: j -> i):
    // M00 = sum_k F[j][dn[k]] * B[k, a]
    // M11 = sum_k B[b, k] * F[up[k]][i]
    // M01 = F[j][i] - sum_{k,l} F[j][dn[k]] * B[k, l] * F[up[l]][i]
    // M10 = -B[b, a]
    // Wait: in state.py:
    //   X = Fd @ B  => X[b, a] = sum_k F[j][dn[k]] * B[k, a]
    //   M[0,0] = X[b, a], M[0,1] = F[j][i] - (X @ Fu)[b, a], M[1,0] = -B[b, a], M[1,1] = (B @ Fu)[b, a]
    //   ratio_det = -(M[0,0]*M[1,1] - M[0,1]*M[1,0])  (INCLUDES the fermion ordering sign (-1)^(j-i)!)
    // WAIT: does state.py's -P include (-1)^(j-i)? Let's check!
    // Swapping up[a]=i with dn[b]=j changes sum(up) by (j - i).
    // If we keep row a and col b in place, D_new has rows in unsorted order (if j != i+1),
    // sorting rows gives (-1)^(# of up sites strictly between i and j),
    // sorting cols gives (-1)^(# of dn sites strictly between i and j),
    // total sorting sign = (-1)^(|j - i| - 1) = -(-1)^(j - i)!
    // Multiplying by (-1)^(sum up_new - sum up_old) = (-1)^(j - i) gives EXACTLY -1!
    // THAT'S WHY -P is EXACTLY psi(x_flip)/psi(x) with NO extra sign!
    double m00 = 0.0, m11 = 0.0, xfu = 0.0;
    for (int k = 0; k < NU; ++k) {
        m00 += P.F[j][st.dn[k]] * st.B[k * NU + a];
        m11 += st.B[b * NU + k] * P.F[st.up[k]][i];
    }
    // Need sum_k (sum_l F[j][dn[l]] B[l, k]) F[up[k]][i] = sum_l F[j][dn[l]] * (sum_k B[l, k] F[up[k]][i])
    for (int l = 0; l < NU; ++l) {
        double bf = 0.0;
        const double* Bl = &st.B[l * NU];
        for (int k = 0; k < NU; ++k) bf += Bl[k] * P.F[st.up[k]][i];
        xfu += P.F[j][st.dn[l]] * bf;
    }
    double m01 = P.F[j][i] - xfu;
    double m10 = -st.B[b * NU + a];
    double r_det = -(m00 * m11 - m01 * m10);

    // Jastrow ratio: x_i: +1 -> -1 (dx_i = -2), x_j: -1 -> +1 (dx_j = +2)
    // d(0.5 x^T V x) = -2 * field_V[i] + 2 * field_V[j] - 4 * V[i][j] (since V[i][i]=V[j][j]=0)
    // Wait: let's verify: (x + dx)^T V (x + dx) / 2 - x^T V x / 2 = dx^T V x + 0.5 dx^T V dx
    // = -2 field_V[i] + 2 field_V[j] + 0.5 * (2 * (-2)*(+2)*V[i][j]) = -2 field_V[i] + 2 field_V[j] - 4 V[i][j].
    double d_jast = -2.0 * st.field_V[i] + 2.0 * st.field_V[j] - 4.0 * P.V[i][j];

    // RBM ratio
    double d_rbm = 0.0;
    int C = P.n_rbm;
    for (int c = 0; c < C; ++c) {
        const double* W = &P.rbm_W[c * N];
        const double* th = &st.theta[c * 32];
        for (int px = 0; px < L / 2; ++px) {
            for (int py = 0; py < L; ++py) {
                int r = (2 * px) * L + py;
                double t0 = th[px * L + py];
                double dt = 2.0 * (W[lat.disp[r][j]] - W[lat.disp[r][i]]);
                d_rbm += logcosh(t0 + dt) - logcosh(t0);
            }
        }
    }
    return r_det * std::exp(d_jast + d_rbm);
}

// Fast O(N^2) local energy using precomputed M blocks!
static double local_energy(const Lattice& lat, const Params& P, const int8_t* x, const StateEval& st) {
    // Precompute X = Fd @ B, Fu = F[up][up], BFu = B @ Fu, XFu = X @ Fu (all 32x32)
    double X[NU][NU], BFu[NU][NU], XFu[NU][NU];
    for (int b = 0; b < NU; ++b) {
        int jb = st.dn[b];
        for (int a = 0; a < NU; ++a) {
            double s = 0.0;
            for (int k = 0; k < NU; ++k) s += P.F[jb][st.dn[k]] * st.B[k * NU + a];
            X[b][a] = s;
        }
    }
    for (int b = 0; b < NU; ++b) {
        const double* Bb = &st.B[b * NU];
        for (int a = 0; a < NU; ++a) {
            int ia = st.up[a];
            double s = 0.0;
            for (int k = 0; k < NU; ++k) s += Bb[k] * P.F[st.up[k]][ia];
            BFu[b][a] = s;
        }
    }
    for (int b = 0; b < NU; ++b) {
        for (int a = 0; a < NU; ++a) {
            int ia = st.up[a];
            double s = 0.0;
            for (int k = 0; k < NU; ++k) s += X[b][k] * P.F[st.up[k]][ia];
            XFu[b][a] = s;
        }
    }
    int C = P.n_rbm;
    double el = 0.0;
    for (const auto& bd : lat.bonds) {
        int i = bd.i, j = bd.j;
        if (x[i] == x[j]) {
            el += 0.25 * bd.J;
        } else {
            el -= 0.25 * bd.J;
            int u = (x[i] > 0) ? i : j;
            int d = (x[i] > 0) ? j : i;
            int a = st.pos[u], b = st.pos[d];
            double r_det = -(X[b][a] * BFu[b][a] - (P.F[d][u] - XFu[b][a]) * (-st.B[b * NU + a]));
            double d_jast = -2.0 * st.field_V[u] + 2.0 * st.field_V[d] - 4.0 * P.V[u][d];
            double d_rbm = 0.0;
            for (int c = 0; c < C; ++c) {
                const double* W = &P.rbm_W[c * N];
                const double* th = &st.theta[c * 32];
                for (int px = 0; px < L / 2; ++px) {
                    for (int py = 0; py < L; ++py) {
                        int r = (2 * px) * L + py;
                        double t0 = th[px * L + py];
                        double dt = 2.0 * (W[lat.disp[r][d]] - W[lat.disp[r][u]]);
                        d_rbm += logcosh(t0 + dt) - logcosh(t0);
                    }
                }
            }
            el += 0.5 * bd.J * r_det * std::exp(d_jast + d_rbm);
        }
    }
    return el;
}

static void log_derivs(const Lattice& lat, const Params& P, const int8_t* x, const StateEval& st, double* O) {
    int np = P.n_params(lat);
    std::memset(O, 0, np * sizeof(double));
    // d log|det D| / d F[up[a], dn[b]] = B[b, a]
    for (int a = 0; a < NU; ++a) {
        int i = st.up[a];
        int par = (i / L) & 1;
        for (int b = 0; b < NU; ++b) {
            int j = st.dn[b];
            O[par * 64 + lat.disp[i][j]] += st.B[b * NU + a];
        }
    }
    // Jastrow derivs: d(0.5 sum_{i,j} V_{ij} x_i x_j) / d v_k = sum_{i<j, cls=k} x_i x_j
    double* Ov = O + 128;
    for (int i = 0; i < N; ++i)
        for (int j = i + 1; j < N; ++j)
            Ov[lat.jast_cls[i][j]] += (double)(x[i] * x[j]);
    // RBM derivs
    double* Or = Ov + lat.n_jast;
    int C = P.n_rbm;
    for (int c = 0; c < C; ++c) {
        double* Oc = Or + c * (1 + N);
        const double* th = &st.theta[c * 32];
        for (int px = 0; px < L / 2; ++px) {
            for (int py = 0; py < L; ++py) {
                int r = (2 * px) * L + py;
                double thv = std::tanh(th[px * L + py]);
                Oc[0] += thv;
                for (int j = 0; j < N; ++j) Oc[1 + lat.disp[r][j]] += thv * x[j];
            }
        }
    }
}

extern "C" {

int rbmpp_n_params(int n_rbm) {
    Lattice lat; lat.init(0.8);
    Params P; P.n_rbm = n_rbm;
    return P.n_params(lat);
}

void rbmpp_probe(double J2, int n_rbm, const double* params, int n_conf, const int8_t* X, double* out_lp, double* out_el) {
    Lattice lat; lat.init(J2);
    Params P; P.n_rbm = n_rbm; P.unpack(lat, params);
    StateEval st;
    for (int k = 0; k < n_conf; ++k) {
        const int8_t* x = X + k * N;
        eval_full(lat, P, x, st);
        out_lp[k] = st.logabs;
        out_el[k] = local_energy(lat, P, x, st);
    }
}

// Run MCMC chains, optionally collecting energies, log-derivatives, and configurations
void rbmpp_sample(
    double J2, int n_rbm, const double* params,
    int chains, int burn, int steps, int thin, int seed,
    int8_t* X_state,
    double* out_E,      // [chains * steps]
    double* out_O,      // [chains * steps * n_params] or nullptr
    int8_t* out_X,      // [chains * steps * N] or nullptr
    double* out_acc
) {
    Lattice lat; lat.init(J2);
    Params P; P.n_rbm = n_rbm; P.unpack(lat, params);
    int np = P.n_params(lat);
    int nb = (int)lat.bonds.size();
    long long acc_cnt = 0, prop_cnt = 0;

    for (int ch = 0; ch < chains; ++ch) {
        std::mt19937_64 rng((uint64_t)seed * 1000003ULL + (uint64_t)ch * 9176ULL + 17ULL);
        std::uniform_real_distribution<double> U01(0.0, 1.0);
        int8_t* x = X_state + ch * N;
        StateEval st;
        eval_full(lat, P, x, st);

        auto do_sweep = [&]() {
            for (int m = 0; m < N; ++m) {
                int i, j;
                if (U01(rng) < 0.75) {
                    const auto& bd = lat.bonds[rng() % nb];
                    i = bd.i; j = bd.j;
                    if (x[i] == x[j]) continue;
                } else {
                    i = st.up[rng() % NU];
                    j = st.dn[rng() % NU];
                }
                int u = (x[i] > 0) ? i : j;
                int d = (x[i] > 0) ? j : i;
                double r = flip_ratio(lat, P, st, u, d);
                prop_cnt++;
                double p = r * r;
                if (std::isfinite(p) && (p >= 1.0 || U01(rng) < p)) {
                    x[u] = -1; x[d] = 1;
                    eval_full(lat, P, x, st);
                    acc_cnt++;
                }
            }
        };

        for (int b = 0; b < burn; ++b) do_sweep();
        for (int s = 0; s < steps; ++s) {
            for (int t = 0; t < thin; ++t) do_sweep();
            int idx = ch * steps + s;
            out_E[idx] = local_energy(lat, P, x, st);
            if (out_O) log_derivs(lat, P, x, st, out_O + (size_t)idx * np);
            if (out_X) std::memcpy(out_X + (size_t)idx * N, x, N);
        }
    }
    *out_acc = prop_cnt ? (double)acc_cnt / prop_cnt : 0.0;
}

} // extern "C"
