// Reproduce the engine's random variates for one old walker and call.
// The standard library must match the original libstdc++ implementation.
#include <array>
#include <cstdint>
#include <iostream>
#include <random>
int main() {
    std::uint64_t seed, chain;
    while (std::cin >> seed >> chain) {
        std::mt19937_64 rng(seed * 1000003ull + chain);
        std::normal_distribution<double> normal;
        std::uniform_real_distribution<double> uniform;
        for (int j = 0; j < 10; j++) {
            std::array<double, 409> values{};
            for (int k = 0; k < 408; k++) values[k] = normal(rng);
            values[408] = uniform(rng);
            std::cout.write(reinterpret_cast<const char*>(values.data()), sizeof(values));
        }
    }
    return std::cout.good() ? 0 : 1;
}
