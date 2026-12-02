#include <algorithm>
#include <iostream>
#include <array>
#include <vector>

int main() {
    using Wide = unsigned __int128;
    constexpr unsigned p = 41;
    constexpr unsigned W = 738;
    constexpr unsigned span = 7 * p;
    constexpr Wide modulus = [] {
        Wide out = 1;
        for (unsigned i = 0; i < 16; ++i) out *= p;
        return out;
    }();

    Wide coefficient = 1;
    std::vector<std::array<Wide, 2>> coefficients;
    for (unsigned j = 0; j < span; ++j) {
        if (j != 0) coefficient = modulus - coefficient * (W - j) % modulus;
        if (coefficient == modulus) coefficient = 0;
        coefficients.push_back({coefficient, coefficient == 0 ? 0 : modulus - coefficient});
    }

    const auto n = coefficients.size();
    std::vector<Wide> signatures;
    signatures.reserve(1 + 2 * n + 4 * (n * (n - 1) / 2) + 8 * (n * (n - 1) * (n - 2) / 6));
    signatures.push_back(0);
    for (unsigned i = 0; i < n; ++i) {
        for (Wide a : coefficients[i]) {
            signatures.push_back(a);
            for (unsigned j = i + 1; j < n; ++j) {
                for (Wide b : coefficients[j]) {
                    Wide x = a + b;
                    if (x >= modulus) x -= modulus;
                    signatures.push_back(x);
                    for (unsigned k = j + 1; k < n; ++k) {
                        for (Wide c : coefficients[k]) {
                            const Wide y = x + c;
                            signatures.push_back(y >= modulus ? y - modulus : y);
                        }
                    }
                }
            }
        }
    }
    std::sort(signatures.begin(), signatures.end());
    const auto repeated = std::unique(signatures.begin(), signatures.end());
    const auto duplicates = signatures.end() - repeated;
    std::cout << coefficients.size() << " sites, " << signatures.size() << " signed sums of length at most three, "
              << duplicates << " duplicates modulo 41^16\n";
    return duplicates == 0 ? 0 : 1;
}
