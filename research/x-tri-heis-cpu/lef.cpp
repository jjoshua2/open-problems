#include "vmc_lib.cpp"
#include <chrono>

// Connected terms of the base state at configuration c
struct Conn { double hdiag; vector<double> h; vector<cd> r; vector<pair<int,int>> mv; cd Eb; };

Conn connected(Engine &E, WF &W, const Cfg &c) {
  Conn C; C.hdiag = 0; C.Eb = 0;
  for (auto &b : W.L.nn) {
    int i = b.first, j = b.second;
    if (c.s[i] == c.s[j]) C.hdiag += 0.25;
    else {
      int up = c.s[i] > 0 ? i : j, dn = c.s[i] > 0 ? j : i;
      double dlr, dph; E.exchRatio(c, up, dn, dlr, dph);
      C.h.push_back(0.5); C.r.push_back(exp(cd(dlr, dph))); C.mv.push_back({up, dn});
      C.hdiag += -0.25;
    }
  }
  C.Eb = C.hdiag; for (size_t k = 0; k < C.h.size(); k++) C.Eb += C.h[k] * C.r[k];
  return C;
}

// base local energy of the configuration obtained by exchanging (up,dn) from c, without permanently modifying c
cd neighborEL(Engine &E, WF &W, Cfg &c, int up, int dn) {
  E.exch(c, up, dn);
  cd e = E.baseEL(c);
  E.exch(c, up, dn);
  return e;
}

struct LF { int kind; double a1, a2, m, t, s, w, q, k; }; // kind 1 poly, 2 bounded
double factor_val(const LF &L, double e, double Wm) {
  double u = e - L.m;
  if (L.kind == 1) return 1 + L.a1 * u + L.a2 * u * u;
  double z = 0; // R omitted
  double v = Wm - L.w;
  double a = 1.0 / (1.0 + (v / L.k) * (v / L.k));
  double G = -L.t * u + L.s * v;
  return exp(min(300.0, a * G)) * (1 + (1 - a) * (G + L.s * u * u));
}

// local energy of Psi = psi * F, S.S total
cd lefEL(Engine &E, WF &W, Cfg &c, const Conn &C, const LF &L, double &Fx, double &Wx) {
  // W at x: (H^2 psi)/psi
  cd H2 = C.hdiag * C.Eb;
  vector<double> En(C.mv.size());
  for (size_t k = 0; k < C.mv.size(); k++) { cd en = neighborEL(E, W, c, C.mv[k].first, C.mv[k].second); En[k] = en.real(); H2 += C.h[k] * C.r[k] * en; }
  double Wvar = H2.real() - C.Eb.real() * C.Eb.real(); // (H^2)/psi - E^2 , real part
  Wx = Wvar;
  Fx = factor_val(L, C.Eb.real(), Wvar);
  cd num = C.hdiag * Fx;
  for (size_t k = 0; k < C.mv.size(); k++) {
    // W at neighbor: approximate? for polynomial F depends only on E, so W not needed
    double Fn;
    if (L.kind == 1) Fn = factor_val(L, En[k], 0);
    else {
      // need W at neighbor: compute H2 there
      E.exch(c, C.mv[k].first, C.mv[k].second);
      Conn Cn = connected(E, W, c);
      cd H2n = Cn.hdiag * Cn.Eb;
      for (size_t q = 0; q < Cn.mv.size(); q++) { cd en = neighborEL(E, W, c, Cn.mv[q].first, Cn.mv[q].second); H2n += Cn.h[q] * Cn.r[q] * en; }
      double Wn = H2n.real() - Cn.Eb.real() * Cn.Eb.real();
      E.exch(c, C.mv[k].first, C.mv[k].second);
      Fn = factor_val(L, En[k], Wn);
    }
    num += C.h[k] * C.r[k] * Fn;
  }
  return num / Fx;
}

int main(int argc, char **argv) {
  map<string, string> opt;
  for (int i = 1; i < argc; i++) { string a = argv[i]; auto p = a.find('='); if (p != string::npos) opt[a.substr(0, p)] = a.substr(p + 1); }
  auto get = [&](string k, string d) { return opt.count(k) ? opt[k] : d; };
  string kind = get("kind", "LxL"); int size = atoi(get("size", "6").c_str()); string bc = get("bc", "P");
  int C = atoi(get("chains", "32").c_str()); uint64_t seed = strtoull(get("seed", "1").c_str(), 0, 10);
  int therm = atoi(get("therm", "100").c_str()); int nsamp = atoi(get("samples", "20").c_str()); int dec = atoi(get("dec", "2").c_str());
  string load = get("load", "");
  double phase = atof(get("phase", "1").c_str());
  string scan = get("scan", "poly");
  WF W; W.L = make_lat(kind, size, bc); W.N = W.L.N; int N = W.N; W.V.assign(N * N, 0);
  setup_shells(W, false); setup_triangles(W);
  W.th.assign(N, 0); for (int i = 0; i < N; i++) W.th[i] = phase * 2 * M_PI / 3 * W.L.sub[i];
  int NP = W.nShell + W.nTriType; vector<double> p(NP, 0);
  if (!load.empty()) { ifstream f(load); for (int i = 0; i < NP; i++) f >> p[i]; }
  build_V(W, p); for (int t = 0; t < W.nTriType; t++) W.ctri[t] = p[W.nShell + t];
  Engine E(W);
  Sampler S(E, C, seed); S.start();
  S.sweep(therm);
  // collect samples of base distribution, store connected info and neighbor energies
  struct Samp { double Eb; double W; vector<double> h; vector<cd> r; vector<double> En; double hdiag; };
  vector<Samp> data;
  auto t0 = chrono::steady_clock::now();
  for (int s = 0; s < nsamp; s++) {
    S.sweep(dec);
    for (int c = 0; c < C; c++) {
      Cfg &cf = S.wk[c].c;
      Conn cn = connected(E, W, cf);
      Samp sm; sm.Eb = cn.Eb.real(); sm.h = cn.h; sm.r = cn.r; sm.hdiag = cn.hdiag;
      cd H2 = cn.hdiag * cn.Eb;
      for (size_t k = 0; k < cn.mv.size(); k++) { cd en = neighborEL(E, W, cf, cn.mv[k].first, cn.mv[k].second); sm.En.push_back(en.real()); H2 += cn.h[k] * cn.r[k] * en; }
      sm.W = H2.real() - cn.Eb.real() * cn.Eb.real();
      data.push_back(std::move(sm));
    }
  }
  double secs = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
  double eb = 0; for (auto &d : data) eb += d.Eb; eb /= data.size(); { vector<double> v; for (auto &d: data) v.push_back(d.Eb/N); sort(v.begin(), v.end()); fprintf(stderr,"quantiles"); for (double q: {0.0,0.01,0.1,0.5,0.9,0.99,1.0}) fprintf(stderr," %.4f", v[min(v.size()-1,(size_t)(q*(v.size()-1)))]); fprintf(stderr,"\n"); } double vb=0; for (auto &d: data) vb += (d.Eb-eb)*(d.Eb-eb); vb/=data.size(); fprintf(stderr,"var total %.4f per site %.6f\n", vb, vb/N/N);
  fprintf(stderr, "samples %zu base E/site %.6f collect %.1fs\n", data.size(), eb / N, secs);
  // mean m
  double m = eb;
  auto eval = [&](const LF &L, bool reweight) {
    double num = 0, den = 0;
    for (auto &d : data) {
      double Fx = factor_val(L, d.Eb, d.W);
      cd tot = d.hdiag * Fx;
      for (size_t k = 0; k < d.h.size(); k++) {
        double Fn;
        if (L.kind == 1) Fn = factor_val(L, d.En[k], 0);
        else Fn = factor_val(L, d.En[k], d.W); // placeholder, replaced below if needed
        tot += d.h[k] * d.r[k] * Fn;
      }
      cd el = tot / Fx;
      double wt = reweight ? Fx * Fx : 1.0;
      num += wt * el.real(); den += wt;
    }
    return num / den / N;
  };
  if (scan == "poly") {
    double best = 1e9; LF bestL{};
    for (double a1 = -0.4; a1 <= 0.4001; a1 += 0.02) for (double a2 = -0.02; a2 <= 0.02001; a2 += 0.002) {
      LF L{1, a1, a2, m, 0, 0, 0, 1, 1};
      double e = eval(L, true);
      if (e < best) { best = e; bestL = L; }
    }
    printf("best reweighted poly E/site %.6f a1 %.4f a2 %.5f m %.5f\n", best, bestL.a1, bestL.a2, bestL.m);
    // local scan around
    for (double a1 = bestL.a1 - 0.02; a1 <= bestL.a1 + 0.0201; a1 += 0.01) for (double a2 = bestL.a2 - 0.002; a2 <= bestL.a2 + 0.00201; a2 += 0.001) {
      LF L{1, a1, a2, m, 0, 0, 0, 1, 1};
      printf("  a1 %.3f a2 %.4f E %.6f\n", a1, a2, eval(L, true));
    }
  }
}
