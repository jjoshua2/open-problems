// Ultra-fast C++17 VMC + Complex SR for 8x8 periodic square J1-J2 (striped phase):
//   log psi(x) = i*pi*N_{up, odd x} + 0.5 * sum_{i,j} V(r_i - r_j) x_i x_j
//                + sum_{c=0}^{C-1} sum_{r in 32 shifts} log cosh(b_c + sum_j W_c(j - r) x_j)
// Uses exact identity cosh(t0 + dt) / cosh(t0) = cosh(dt) + tanh(t0) * sinh(dt)
// with precomputed cosh_dt[c][dir][rel] and sinh_dt[c][dir][rel] for all 8 bond directions -> ZERO exp/log in local_energy!
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <algorithm>
#include <random>

using cd = std::complex<double>;
static constexpr int L = 8;
static constexpr int N = 64;

struct Bond { int i, j; double J; int dir_ij, dir_ji; };

// 8 bond directions: 0:(1,0), 1:(-1,0), 2:(0,1), 3:(0,-1), 4:(1,1), 5:(-1,-1), 6:(1,-1), 7:(-1,1)
static constexpr int DIR_DX[8] = {1, -1, 0, 0, 1, -1, 1, -1};
static constexpr int DIR_DY[8] = {0, 0, 1, -1, 1, -1, -1, 1};

struct Lattice {
    std::vector<Bond> bonds;
    int disp[N][N]; // disp(r, j) = ((xj-xr+L)%L)*L + ((yj-yr+L)%L)
    int jast_cls[N][N];
    int n_jast;

    void init(double J2) {
        bonds.clear();
        auto ix = [](int x, int y) { return ((x % L + L) % L) * L + ((y % L + L) % L); };
        for (int x = 0; x < L; ++x)
            for (int y = 0; y < L; ++y) {
                int i = ix(x, y);
                bonds.push_back({i, ix(x + 1, y), 1.0, 0, 1});
                bonds.push_back({i, ix(x, y + 1), 1.0, 2, 3});
            }
        for (int x = 0; x < L; ++x)
            for (int y = 0; y < L; ++y) {
                int i = ix(x, y);
                bonds.push_back({i, ix(x + 1, y + 1), J2, 4, 5});
                bonds.push_back({i, ix(x + 1, y - 1), J2, 6, 7});
            }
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
                jast_cls[i][j] = (i == j) ? -1 : map_d[std::min(dx, L - dx)][std::min(dy, L - dy)];
            }
        }
    }
};

static inline cd clogcosh(cd z) {
    if (z.real() >= 0.0) return z + std::log(1.0 + std::exp(-2.0 * z)) - 0.6931471805599453;
    else                 return -z + std::log(1.0 + std::exp(2.0 * z)) - 0.6931471805599453;
}

struct Params {
    int n_rbm;
    double V[N][N];
    std::vector<cd> b; // [n_rbm]
    std::vector<cd> W; // [n_rbm * N]
    // Precomputed for each c, dir in 0..7, rel = disp(r, u) in 0..63:
    // dt = 2 * (W[c][disp(r, d)] - W[c][disp(r, u)]), where d = u + dir
    std::vector<cd> ch_dt; // [n_rbm * 8 * N]
    std::vector<cd> sh_dt; // [n_rbm * 8 * N]

    int n_params(const Lattice& lat) const { return lat.n_jast + n_rbm * 2 * (1 + N); }

    void unpack(const Lattice& lat, const double* p) {
        for (int i = 0; i < N; ++i) {
            V[i][i] = 0.0;
            for (int j = i + 1; j < N; ++j) V[i][j] = V[j][i] = p[lat.jast_cls[i][j]];
        }
        const double* pr = p + lat.n_jast;
        b.resize(n_rbm);
        W.resize(n_rbm * N);
        ch_dt.resize(n_rbm * 8 * N);
        sh_dt.resize(n_rbm * 8 * N);
        int stride = 2 * (1 + N);
        for (int c = 0; c < n_rbm; ++c) {
            const double* pc = pr + c * stride;
            b[c] = cd(pc[0], pc[1]);
            for (int d = 0; d < N; ++d) W[c * N + d] = cd(pc[2 + d], pc[2 + N + d]);
            for (int dir = 0; dir < 8; ++dir) {
                for (int rel = 0; rel < N; ++rel) {
                    int rx = rel / L, ry = rel % L;
                    int dx = (rx + DIR_DX[dir] + L) % L;
                    int dy = (ry + DIR_DY[dir] + L) % L;
                    int rel_d = dx * L + dy;
                    cd dt = 2.0 * (W[c * N + rel_d] - W[c * N + rel]);
                    int idx = (c * 8 + dir) * N + rel;
                    ch_dt[idx] = std::cosh(dt);
                    sh_dt[idx] = std::sinh(dt);
                }
            }
        }
    }
};

struct State {
    double field_V[N];
    std::vector<cd> theta;   // [n_rbm * 32]
    std::vector<cd> th_tanh; // [n_rbm * 32]
    int odd_x_up;
};

static cd eval_full(const Lattice& lat, const Params& P, const int8_t* x, State& st) {
    st.odd_x_up = 0;
    double jast = 0.0;
    for (int i = 0; i < N; ++i) {
        if (x[i] > 0 && ((i / L) & 1)) st.odd_x_up++;
        double s = 0.0;
        for (int j = 0; j < N; ++j) s += P.V[i][j] * x[j];
        st.field_V[i] = s;
        jast += 0.5 * x[i] * s;
    }
    int C = P.n_rbm;
    st.theta.resize(C * 32);
    st.th_tanh.resize(C * 32);
    cd rbm(0.0, 0.0);
    for (int c = 0; c < C; ++c) {
        const cd* W = &P.W[c * N];
        cd bc = P.b[c];
        for (int px = 0; px < L / 2; ++px) {
            for (int py = 0; py < L; ++py) {
                int r = (2 * px) * L + py;
                int tid = c * 32 + px * L + py;
                cd t = bc;
                for (int j = 0; j < N; ++j) t += W[lat.disp[r][j]] * (double)x[j];
                st.theta[tid] = t;
                st.th_tanh[tid] = std::tanh(t);
                rbm += clogcosh(t);
            }
        }
    }
    double phase = (st.odd_x_up & 1) ? M_PI : 0.0;
    return cd(jast, phase) + rbm;
}

// Ultra-fast bond flip ratio using precomputed cosh/sinh!
static inline cd flip_ratio_bond(const Lattice& lat, const Params& P, const State& st, int u, int d, int dir) {
    int dm = (((d / L) & 1) != ((u / L) & 1)) ? -1 : 1;
    double d_jast = -2.0 * st.field_V[u] + 2.0 * st.field_V[d] - 4.0 * P.V[u][d];
    cd prod(1.0, 0.0);
    int C = P.n_rbm;
    int ux = u / L, uy = u % L;
    for (int c = 0; c < C; ++c) {
        const cd* ch = &P.ch_dt[(c * 8 + dir) * N];
        const cd* sh = &P.sh_dt[(c * 8 + dir) * N];
        const cd* th = &st.th_tanh[c * 32];
        for (int px = 0; px < L / 2; ++px) {
            int dx = (ux - 2 * px + L) & 7;
            int row = dx * L;
            for (int py = 0; py < L; ++py) {
                int rel = row + ((uy - py + L) & 7);
                prod *= (ch[rel] + th[px * L + py] * sh[rel]);
            }
        }
    }
    return (double)dm * std::exp(d_jast) * prod;
}

static inline cd flip_ratio_gen(const Lattice& lat, const Params& P, const State& st, int u, int d) {
    int dm = (((d / L) & 1) != ((u / L) & 1)) ? -1 : 1;
    double d_jast = -2.0 * st.field_V[u] + 2.0 * st.field_V[d] - 4.0 * P.V[u][d];
    cd d_rbm(0.0, 0.0);
    int C = P.n_rbm;
    for (int c = 0; c < C; ++c) {
        const cd* W = &P.W[c * N];
        const cd* th = &st.theta[c * 32];
        for (int px = 0; px < L / 2; ++px) {
            for (int py = 0; py < L; ++py) {
                int r = (2 * px) * L + py;
                cd t0 = th[px * L + py];
                cd dt = 2.0 * (W[lat.disp[r][d]] - W[lat.disp[r][u]]);
                d_rbm += clogcosh(t0 + dt) - clogcosh(t0);
            }
        }
    }
    return (double)dm * std::exp(cd(d_jast, 0.0) + d_rbm);
}

static inline void apply_flip(const Lattice& lat, const Params& P, int8_t* x, State& st, int u, int d) {
    x[u] = -1; x[d] = 1;
    if ((u / L) & 1) st.odd_x_up--;
    if ((d / L) & 1) st.odd_x_up++;
    for (int k = 0; k < N; ++k) st.field_V[k] += 2.0 * (P.V[k][d] - P.V[k][u]);
    int C = P.n_rbm;
    for (int c = 0; c < C; ++c) {
        const cd* W = &P.W[c * N];
        cd* th = &st.theta[c * 32];
        cd* tt = &st.th_tanh[c * 32];
        for (int px = 0; px < L / 2; ++px) {
            for (int py = 0; py < L; ++py) {
                int r = (2 * px) * L + py;
                int tid = px * L + py;
                th[tid] += 2.0 * (W[lat.disp[r][d]] - W[lat.disp[r][u]]);
                tt[tid] = std::tanh(th[tid]);
            }
        }
    }
}

static cd local_energy(const Lattice& lat, const Params& P, const int8_t* x, const State& st) {
    cd el(0.0, 0.0);
    for (const auto& bd : lat.bonds) {
        int i = bd.i, j = bd.j;
        if (x[i] == x[j]) {
            el += 0.25 * bd.J;
        } else {
            el -= 0.25 * bd.J;
            if (x[i] > 0) el += 0.5 * bd.J * flip_ratio_bond(lat, P, st, i, j, bd.dir_ij);
            else          el += 0.5 * bd.J * flip_ratio_bond(lat, P, st, j, i, bd.dir_ji);
        }
    }
    return el;
}

static void log_derivs(const Lattice& lat, const Params& P, const int8_t* x, const State& st, double* O_re, double* O_im) {
    int np = P.n_params(lat);
    std::memset(O_re, 0, np * sizeof(double));
    std::memset(O_im, 0, np * sizeof(double));
    for (int i = 0; i < N; ++i)
        for (int j = i + 1; j < N; ++j)
            O_re[lat.jast_cls[i][j]] += (double)(x[i] * x[j]);
    int stride = 2 * (1 + N);
    int C = P.n_rbm;
    for (int c = 0; c < C; ++c) {
        int base = lat.n_jast + c * stride;
        const cd* tt = &st.th_tanh[c * 32];
        for (int px = 0; px < L / 2; ++px) {
            for (int py = 0; py < L; ++py) {
                int r = (2 * px) * L + py;
                cd thv = tt[px * L + py];
                double tr = thv.real(), ti = thv.imag();
                O_re[base + 0] += tr;  O_im[base + 0] += ti;
                O_re[base + 1] += -ti; O_im[base + 1] += tr;
                for (int j = 0; j < N; ++j) {
                    int d = lat.disp[r][j];
                    double xj = (double)x[j];
                    O_re[base + 2 + d] += tr * xj;
                    O_im[base + 2 + d] += ti * xj;
                    O_re[base + 2 + N + d] += -ti * xj;
                    O_im[base + 2 + N + d] += tr * xj;
                }
            }
        }
    }
}

extern "C" {

int marshall_n_params(int n_rbm) {
    Lattice lat; lat.init(0.8);
    Params P; P.n_rbm = n_rbm;
    return P.n_params(lat);
}

void marshall_probe(double J2, int n_rbm, const double* params, int n_conf, const int8_t* X, double* out_lp_re, double* out_lp_im, double* out_el_re, double* out_el_im) {
    Lattice lat; lat.init(J2);
    Params P; P.n_rbm = n_rbm; P.unpack(lat, params);
    State st;
    for (int k = 0; k < n_conf; ++k) {
        const int8_t* x = X + k * N;
        cd lp = eval_full(lat, P, x, st);
        cd el = local_energy(lat, P, x, st);
        out_lp_re[k] = lp.real(); out_lp_im[k] = lp.imag();
        out_el_re[k] = el.real(); out_el_im[k] = el.imag();
    }
}

void marshall_sample(
    double J2, int n_rbm, const double* params,
    int chains, int burn, int steps, int thin, int seed,
    int8_t* X_state,
    double* out_E_re, double* out_E_im,
    double* out_O_re, double* out_O_im,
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
        State st;
        eval_full(lat, P, x, st);

        auto do_sweep = [&]() {
            for (int m = 0; m < N; ++m) {
                if (U01(rng) < 0.85) {
                    const auto& bd = lat.bonds[rng() % nb];
                    if (x[bd.i] == x[bd.j]) continue;
                    int u, d, dir;
                    if (x[bd.i] > 0) { u = bd.i; d = bd.j; dir = bd.dir_ij; }
                    else             { u = bd.j; d = bd.i; dir = bd.dir_ji; }
                    cd r = flip_ratio_bond(lat, P, st, u, d, dir);
                    prop_cnt++;
                    double p = std::norm(r);
                    if (std::isfinite(p) && (p >= 1.0 || U01(rng) < p)) {
                        apply_flip(lat, P, x, st, u, d);
                        acc_cnt++;
                    }
                } else {
                    int i = rng() % N, j = rng() % N;
                    if (x[i] == x[j]) continue;
                    int u = (x[i] > 0) ? i : j;
                    int d = (x[i] > 0) ? j : i;
                    cd r = flip_ratio_gen(lat, P, st, u, d);
                    prop_cnt++;
                    double p = std::norm(r);
                    if (std::isfinite(p) && (p >= 1.0 || U01(rng) < p)) {
                        apply_flip(lat, P, x, st, u, d);
                        acc_cnt++;
                    }
                }
            }
        };

        for (int b = 0; b < burn; ++b) do_sweep();
        for (int s = 0; s < steps; ++s) {
            for (int t = 0; t < thin; ++t) do_sweep();
            int idx = ch * steps + s;
            cd el = local_energy(lat, P, x, st);
            out_E_re[idx] = el.real();
            if (out_E_im) out_E_im[idx] = el.imag();
            if (out_O_re) log_derivs(lat, P, x, st, out_O_re + (size_t)idx * np, out_O_im + (size_t)idx * np);
        }
    }
    *out_acc = prop_cnt ? (double)acc_cnt / prop_cnt : 0.0;
}

} // extern "C"
