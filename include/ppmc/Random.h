#pragma once
// Thin wrapper around a 64-bit Mersenne Twister so every component draws from
// one reproducible stream (same seed -> the same random numbers).
//
// The engine's output sequence is fixed by the C++ standard, but the standard
// distributions (std::uniform_real_distribution, std::normal_distribution) are not:
// libstdc++, libc++ and MSVC turn the same raw bits into different numbers. So the
// conversions to uniform and Gaussian deviates are written out here, so a given seed
// draws the same random numbers with every compiler and on every platform. The physics
// computed from them is not pinned down that tightly: the maths library (exp, log, pow,
// ...) and the compiler's rounding choices differ in the last bit, so the results agree
// to rounding rather than bit for bit across platforms.

#include <cmath>
#include <cstdint>
#include <random>

namespace ppmc {

class Random {
public:
    explicit Random(std::uint64_t seed) : engine_(seed) {}

    // Uniform in [0, 1): the top 53 bits of one engine output, i.e. a multiple of
    // 2^-53. Never returns exactly 1.
    double uniform() { return static_cast<double>(engine_() >> 11) * 0x1.0p-53; }
    // Uniform in [a, b).
    double uniform(double a, double b) { return a + (b - a) * uniform(); }

    // Gaussian with the given mean and standard deviation (Box-Muller). Each pair of
    // uniforms gives two independent Gaussians; the second is kept for the next call.
    double gauss(double mean, double sigma) {
        if (haveSpare_) {
            haveSpare_ = false;
            return mean + sigma * spare_;
        }
        const double r = std::sqrt(-2.0 * std::log(1.0 - uniform())); // 1 - u is in (0, 1]
        const double phi = 2.0 * 3.14159265358979323846 * uniform();
        spare_ = r * std::sin(phi);
        haveSpare_ = true;
        return mean + sigma * r * std::cos(phi);
    }

private:
    std::mt19937_64 engine_;
    double spare_ = 0;
    bool haveSpare_ = false;
};

} // namespace ppmc
