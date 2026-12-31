// Sum div F + 2 F.grad(log|psi|) on the BCC torus in scaled coordinates.
// Each walker is independent. Read-only arrays of doubles in C order.
#include <cmath>

extern "C" void fields(int batch, int n, int nr, int ns, int nk, double box,
                       double rc, const double *wave, const int *shell,
                       const double *coords, const double *loggrad, double *out) {
#pragma omp parallel for schedule(static)
    for (int a = 0; a < batch; ++a) {
        auto x = coords + 3*n*a;
        auto g = loggrad + 3*n*a;
        auto z = out + (nr+ns)*a;
        for (int j = 0; j < nr+ns; ++j) z[j] = 0;
        for (int i = 0; i < n; ++i) for (int j = 0; j < i; ++j) {
            // Nearest simple cubic copy and nearest body-centred copy.
            // At most one can contribute inside the inscribed sphere.
            double r[2] = {}, h[2] = {};
            for (int k = 0; k < 3; ++k) {
                double d = x[3*i+k]-x[3*j+k];
                d -= box * std::nearbyint(d/box);
                const double b = d - std::copysign(0.5*box, d);
                const double dg = g[3*i+k] - g[3*j+k];
                r[0] += d*d; r[1] += b*b;
                h[0] += d*dg; h[1] += b*dg;
            }
            const int w = r[1] < r[0];
            const double t = r[w]/(rc*rc);
            if (t >= 1.) continue;
            // F_i = d f(t), F_j = -F_i. f=(1-t)^2 cos(m pi t).
            const double u = 1.-t;
            const double b = 2.*(3.+h[w])*u*u - 8.*t*u;
            const double c = -4.*t*u*u*3.141592653589793;
            const double co = std::cos(3.141592653589793*t);
            const double si = std::sin(3.141592653589793*t);
            double p = 1., q = 0.;
            for (int m = 0; m < nr; ++m) {
                z[m] += b*p + m*c*q;
                const double tmp = p*co-q*si;
                q = q*co+p*si;
                p = tmp;
            }
        }
        for (int k = 0; k < nk; ++k) {
            // F_i = k sum_j sin(k.(x_i-x_j)). Exclude j=i from divergence.
            auto v = wave + 3*k;
            double c = 0, s = 0, cg = 0, sg = 0;
            for (int i = 0; i < n; ++i) {
                double d = 0, h = 0;
                for (int m = 0; m < 3; ++m) {
                    d += x[3*i+m]*v[m];
                    h += g[3*i+m]*v[m];
                }
                double p = std::cos(d), q = std::sin(d);
                c += p; s += q; cg += p*h; sg += q*h;
            }
            double k2 = v[0]*v[0]+v[1]*v[1]+v[2]*v[2];
            z[nr+shell[k]] += k2*(c*c+s*s-n) + 2.*(sg*c-cg*s);
        }
    }
}
