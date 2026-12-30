// Own single-flip Metropolis on the compiled 16x16 state: how fast do log psi and |magnetisation| mix?
// mix PARAMS CHAINS SWEEPS SEED OUT : random starts, N random-site proposals a sweep, writes float64 [sweep][chain][2] = log psi, |M|/N
#include "dstate.cpp"
#include <random>
#include <vector>
int main(int ac, char **av) {
    if (qmbl_init(av[1])) return 1; int nc = atoi(av[2]), ns = atoi(av[3]); unsigned seed = atoi(av[4]);
    std::vector<double> out((size_t)ns * nc * 2); double acc = 0;
#pragma omp parallel for schedule(dynamic) reduction(+:acc)
    for (int c0 = 0; c0 < nc; c0++) { std::mt19937_64 g(seed * 1000003ull + c0); std::uniform_real_distribution<double> u; std::vector<int8_t> x(N);
        for (auto &s : x) s = g() & 1 ? 1 : -1; double l = one(x.data());
        for (int t = 0; t < ns; t++) { for (int k = 0; k < N; k++) { int i = g() % N; x[i] = -x[i]; double q = one(x.data()); if (u(g) < exp(2 * (q - l))) { l = q; acc++; } else x[i] = -x[i]; }
            int M = 0; for (auto s : x) M += s; out[((size_t)t * nc + c0) * 2] = l; out[((size_t)t * nc + c0) * 2 + 1] = abs(M) / double(N); } }
    FILE *h = fopen(av[5], "wb"); fwrite(out.data(), 8, out.size(), h); fclose(h); printf("acceptance %.3f\n", acc / ((double)nc * ns * N)); }
