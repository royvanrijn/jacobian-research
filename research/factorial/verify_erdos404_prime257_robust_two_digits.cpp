#include <algorithm>
#include <array>
#include <charconv>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <string_view>

namespace {
using Word = std::uint64_t;
using Wide = unsigned __int128;

constexpr int prime = 257;
constexpr int modulus = prime * prime;
constexpr int radius = modulus / 2;
constexpr int exponent_cap = 8192;
constexpr Word penalty_scale = Word{1} << 28;
constexpr Word bound_scale = Word{1} << 46;

std::array<Word, radius + 1> penalties() {
    const Wide modulus_squared = Wide{modulus} * modulus;
    const Wide modulus_fourth = modulus_squared * modulus_squared;
    const Wide modulus_sixth = modulus_fourth * modulus_squared;
    std::array<Word, radius + 1> result{};
    for (int distance = 1; distance <= radius; ++distance) {
        const Wide squared = Wide(distance) * distance;
        const Wide fourth = squared * squared;
        const Wide sixth = fourth * squared;
        // For x = distance/modulus, -log(cos(pi*x)) is at least
        // 4.93*x^2 + 8*x^4 + 21*x^6 by integrating tan(y) >= y + y^3/3 + 2*y^5/15.
        result[distance] = Word(493 * penalty_scale * squared / (100 * modulus_squared)
            + 8 * penalty_scale * fourth / modulus_fourth
            + 21 * penalty_scale * sixth / modulus_sixth);
    }
    return result;
}

std::array<Word, exponent_cap + 1> exponential_bounds() {
    std::array<Word, exponent_cap + 1> result{};
    result[0] = bound_scale;
    for (int exponent = 1; exponent <= exponent_cap; ++exponent) {
        result[exponent] = (127 * result[exponent - 1] + 127) / 128;
    }
    return result;
}

Word spectral_bound(int start, int kept, const std::array<Word, radius + 1>& penalty,
                    const std::array<Word, exponent_cap + 1>& exponential) {
    std::array<int, prime> weights{}, residues{}, distances{};
    weights[0] = 1;
    for (int j = 1; j < prime; ++j) {
        weights[j] = int(Word(weights[j - 1]) * (prime * start + j) % modulus);
    }
    Word total = 0;
    for (int frequency = 1; frequency <= radius; ++frequency) {
        for (int j = 0; j < prime; ++j) {
            const int next = residues[j] + weights[j];
            residues[j] = next < modulus ? next : next - modulus;
            distances[j] = std::min(residues[j], modulus - residues[j]);
        }
        if (kept < prime) {
            std::nth_element(distances.begin(), distances.begin() + kept, distances.end());
        }
        Word energy = 0;
        for (int j = 0; j < kept; ++j) {
            energy += penalty[distances[j]];
        }
        // log(128/127) < 1/127, so (127/128)^k bounds exp(-energy/penalty_scale)
        // from above for k <= 127*energy/penalty_scale. Include the opposite frequency.
        const Word exponent = std::min<Word>(127 * energy / penalty_scale, exponent_cap);
        total += 2 * exponential[exponent];
    }
    return total;
}
}

int main(int argc, char** argv) {
    int kept = 128;
    if (argc == 2) {
        const std::string_view input(argv[1]);
        const auto parsed = std::from_chars(input.data(), input.data() + input.size(), kept);
        if (parsed.ec != std::errc{} || parsed.ptr != input.data() + input.size()
            || kept < 1 || kept > prime) {
            std::cerr << "kept_sites must be an integer from 1 to 257\n";
            return 2;
        }
    } else if (argc != 1) {
        std::cerr << "usage: " << argv[0] << " [kept_sites]\n";
        return 2;
    }

    const auto penalty = penalties();
    const auto exponential = exponential_bounds();
    std::array<Word, prime> bounds{};
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
    for (int start = 0; start < prime; ++start) {
        bounds[start] = spectral_bound(start, kept, penalty, exponential);
    }
    const auto worst = std::max_element(bounds.begin(), bounds.end());
    const auto failures = std::count_if(bounds.begin(), bounds.end(),
        [](Word bound) { return bound >= bound_scale; });
    std::cout << "prime " << prime << ", modulus " << modulus << ", kept sites " << kept << '\n'
              << "checked starts " << prime << ", nonprincipal frequencies per start " << modulus - 1 << '\n'
              << "largest Fourier sum bound " << *worst << '/' << bound_scale
              << " (" << std::fixed << std::setprecision(10) << double(*worst) / bound_scale << ')'
              << " at start quotient " << worst - bounds.begin() << '\n'
              << "inconclusive starts " << failures << '\n';
    return failures != 0;
}
