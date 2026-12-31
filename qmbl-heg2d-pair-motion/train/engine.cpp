// Compiled engine of the pair-motion state for the trainer: see wave.hpp. Called from engine.py.
#include <immintrin.h>
#include <omp.h>
#include <cstdint>
#include "energy.hpp"

static inline V16 lanes(__v16su r, V16) { return (V16)_mm512_cvtepi32_ps((__m512i)r); }
static inline V8 lanes(__v16su r, V8) { return (V8)_mm512_cvtepi32_pd(_mm512_castsi512_si256((__m512i)r)); }
// tails of the pair functions fall below the smallest normal numbers, which makes a processor crawl: they count as zero inside the loops
struct Flush {
  unsigned old = _mm_getcsr();
  Flush() { _mm_setcsr(old | 0x8040); }
  ~Flush() { _mm_setcsr(old); }
};

extern "C" {
// dims: n nup K As Av At Mv Mt Mx H nl npw ncl spin nG; G: waves (2 nG, per rs) and their shells gi; occ[s]: pairs of integers; lifts: empty waves of
// both spins, members (4 integers each, sorted by class) and the first member of every class
Net *net_new(const int *d, double L, double rs, const double *G, const int *gi, const int *occ_u, const int *occ_d, int nKu, const int *Ku, int nKd, const int *Kd, int nm, const int *mem, const int *first) {
  Net *N = new Net();
  N->n = d[0], N->nup = d[1], N->K = d[2], N->As = d[3], N->Av = d[4], N->At = d[5], N->Mv = d[6], N->Mt = d[7], N->Mx = d[8], N->H = d[9], N->nl = d[10], N->npw = d[11], N->ncl = d[12], N->spin = d[13];
  N->L = L, N->rs = rs;
  N->G.assign(G, G + 2 * d[14]), N->Gd.assign(G, G + 2 * d[14]), N->gi.assign(gi, gi + d[14]);
  auto split = [](int k, const int *q, vector<int> &x, vector<int> &y) {
    for (int i = 0; i < k; i++) x.push_back(q[2 * i]), y.push_back(q[2 * i + 1]);
  };
  split((N->nup - 1) / 2, occ_u, N->kx[0], N->ky[0]);
  if (N->n > N->nup) split((N->n - N->nup - 1) / 2, occ_d, N->kx[1], N->ky[1]);
  split(nKu, Ku, N->Kx[0], N->Ky[0]), split(nKd, Kd, N->Kx[1], N->Ky[1]);
  N->mem.assign(mem, mem + 4 * nm), N->first.assign(first, first + std::max(0, N->ncl) + 1);
  N->layout();
  return N;
}
// the law of all lifts: nr[s] lifts of one electron (4 integers each, both spins one after the other), weights (nb each), shapes (ns x nq)
void net_law(Net *N, int nb, int ns, int nq, const int *nr, const int *e, const double *w, const double *lq) {
  N->nb = nb, N->ns = ns, N->nq = nq;
  for (int s = 0; s < 2; e += 4 * nr[s], w += nb * nr[s], s++) N->law[s].assign(e, e + 4 * nr[s]), N->lw[s].assign(w, w + nb * nr[s]);
  N->lq.assign(lq, lq + ns * nq);
  N->layout();
}
// a crystal: ns sites for either spin (per rs) one after the other, orbitals made from them (ns x no each; no = 0: one per site), ne waves for electrons more
// than sites (wave vector and phase), and for a lattice that moves with the electrons two reciprocal vectors, the lattice vectors dual to them over 2 pi, and
// the weights of the down spins in the density waves
void net_crystal(Net *N, int spins, int ns, const double *site, int no, const double *mix, int ne, const double *extra, const double *Gs, const double *Ps,
                 const double *zs) {
  for (int s = 0; s < spins; s++) {
    N->site[s].assign(site + 2 * ns * s, site + 2 * ns * (s + 1));
    if (no) N->mix[s].assign(mix + ns * no * s, mix + ns * no * (s + 1));
    if (ne) N->extra[s].assign(extra + 3 * ne * s, extra + 3 * ne * (s + 1));
  }
  if (Gs) N->Gs.assign(Gs, Gs + 4), N->Ps.assign(Ps, Ps + 4), N->zs.assign(zs, zs + 2);
  N->layout();
}
// joint motion of pairs of equal spin
void net_like(Net *N) { N->like = true, N->layout(); }
void net_free(Net *N) { delete N; }
int net_size(const Net *N) { return N->np; }

// x: walkers x 2n in bohr. level 0: la, sg; 1: also g (per bohr); 2: also o (walkers x numbers)
void net_run(Net *N, const Re *p, long nw, const double *x, int level, double *la, double *sg, double *g, Re *o) {
  N->p.assign(p, p + N->np);
  const int D = 2 * N->n;
#pragma omp parallel
  {
    Flush zero;
    Wave w(*N);
#pragma omp for schedule(dynamic, 1)
    for (long b = 0; b < (nw + VL - 1) / VL; b++) {
      for (int i = 0; i < D; i++)
        for (int k = 0; k < VL; k++) w.X[i][k] = x[std::min(b * VL + k, nw - 1) * D + i] / N->rs;
      w.run(level);
      for (int k = 0; k < VL && b * VL + k < nw; k++) {
        long r = b * VL + k;
        la[r] = w.la[k], sg[r] = w.sg[k];
        if (level > 0)
          for (int i = 0; i < D; i++) g[r * D + i] = w.gx[i][k] / N->rs;
        if (level > 1)
          for (int i = 0; i < N->np; i++) o[r * N->np + i] = w.gp[i][k];
      }
    }
  }
}

// drift and diffusion of all electrons at once with accept or reject: steps moves of length tau (bohr^2), drift limited to sqrt(cap2) per bohr
double net_sample(Net *N, const Re *p, long nw, double *x, double tau, int steps, double cap2, uint64_t seed, double guide) {
  N->p.assign(p, p + N->np);
  const int D = 2 * N->n;
  const double rs = N->rs, L = N->L * rs;
  double kept = 0;
#pragma omp parallel reduction(+ : kept)
  {
    Flush zero;
    Wave w(*N);
    Vs X(D), Y(D), g(D), f(D), xi(D);
#pragma omp for schedule(dynamic, 1)
    for (long b = 0; b < (nw + VL - 1) / VL; b++) {
      typedef uint32_t U __attribute__((vector_size(64)));
      U s0, s1, s2, s3; // xoshiro128+ in every lane, seeded by splitmix64
      uint64_t z = seed * 0x9E3779B97F4A7C15ull + b * 0xD1B54A32D192ED03ull + 1;
      auto next = [&] { z += 0x9E3779B97F4A7C15ull; uint64_t y = z; y = (y ^ (y >> 30)) * 0xBF58476D1CE4E5B9ull, y = (y ^ (y >> 27)) * 0x94D049BB133111EBull; return y ^ (y >> 31); };
      for (int k = 0; k < VL; k++) { uint64_t a = next(), c = next(); s0[k] = a, s1[k] = a >> 32, s2[k] = c, s3[k] = c >> 32; }
      auto uniform = [&] { // in (0, 1]
        U r = s0 + s3, t = s1 << 9;
        s2 ^= s0, s3 ^= s1, s1 ^= s2, s0 ^= s3, s2 ^= t, s3 = (s3 << 11) | (s3 >> 21);
        return (lanes(r >> 8, V{}) + 1) * Re(5.9604645e-8);
      };
      for (int i = 0; i < D; i++)
        for (int k = 0; k < VL; k++) X[i][k] = x[std::min(b * VL + k, nw - 1) * D + i];
      const Re st = std::sqrt(tau), t2 = 2 * tau, c2 = cap2;
      auto eval = [&](const Vs &q, Vs &grad, Vs &drift, V &la) {
        for (int i = 0; i < D; i++) w.X[i] = q[i] / (Re)rs;
        w.run(1), la = w.la;
        V v2{};
        for (int i = 0; i < D; i++) grad[i] = w.gx[i] / (Re)rs, v2 += grad[i] * grad[i];
        if (guide > 0) la += (Re)0.5 * Log(1 + (Re)guide * v2); // samples |psi|^2 (1 + guide |grad ln|psi||^2), never zero at a zero of psi
        V s = 1 / Sqrt(1 + v2 / c2);
        for (int i = 0; i < D; i++) drift[i] = grad[i] * s;
      };
      V la, lb;
      Vs h(D), fb(D);
      eval(X, g, f, la);
      for (int t = 0; t < steps; t++) {
        for (int i = 0; i < D; i += 2) {
          V r = Sqrt(-2 * Log(uniform())), a = (Re)(2 * M_PI) * uniform();
          xi[i] = r * Cos(a), xi[i + 1] = r * Sin(a);
        }
        for (int i = 0; i < D; i++) Y[i] = X[i] + (Re)tau * f[i] + st * xi[i];
        eval(Y, h, fb, lb);
        V q{};
        for (int i = 0; i < D; i++) {
          V back = X[i] - Y[i] - (Re)tau * fb[i], fwd = st * xi[i];
          q += fwd * fwd - back * back;
        }
        auto ok = Log(uniform()) < 2 * (lb - la) + q / t2;
        for (int i = 0; i < D; i++) X[i] = ok ? Y[i] : X[i], f[i] = ok ? fb[i] : f[i];
        la = ok ? lb : la;
        for (int k = 0; k < VL && b * VL + k < nw; k++) kept += ok[k] ? 1 : 0;
      }
      for (int i = 0; i < D; i++)
        for (int k = 0; k < VL && b * VL + k < nw; k++) { double v = X[i][k]; x[(b * VL + k) * D + i] = v - L * std::floor(v / L); }
    }
  }
  return kept / (double)(nw * steps);
}
// local energies in double precision for everything but the pair functions and the products of derivatives (type REAL). out: walkers x (energy,
// log|psi|, sign, -lap ln|psi| / 2, -|grad ln|psi||^2 / 2). ew: alpha, zero, madelung; waves g (2 per wave) with weights w
void net_energy(Net *N, const double *p, long nw, const double *x, const double *ew, int ng, const double *g, const double *w, double *out) {
  Ewald E;
  E.L = N->L * N->rs, E.alpha = ew[0], E.zero = ew[1], E.madelung = ew[2], E.g.assign(g, g + 2 * ng), E.w.assign(w, w + ng);
  Weights H(*N, p);
  const int D = 2 * N->n;
#pragma omp parallel
  {
    Flush zero;
    Local q(*N, H, E, p);
#pragma omp for schedule(dynamic, 4)
    for (long k = 0; k < nw; k++) {
      q.run(x + k * D);
      double *o = out + 5 * k;
      o[0] = q.energy, o[1] = q.logpsi, o[2] = q.sign, o[3] = q.kinetic_l, o[4] = q.kinetic_g;
    }
  }
}
}
