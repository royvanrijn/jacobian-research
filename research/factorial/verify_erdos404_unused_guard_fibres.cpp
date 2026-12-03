#include <algorithm>
#include <cstddef>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace {

using Wide = unsigned __int128;
constexpr unsigned p = 257;

constexpr Wide power(unsigned exponent) {
    Wide result = 1;
    for (unsigned i = 0; i < exponent; ++i) result *= p;
    return result;
}

void enumerate(const std::vector<Wide>& weights, std::size_t next, std::size_t stop,
               Wide value, Wide modulus, std::vector<Wide>& results) {
    if (next == stop) {
        results.push_back(value);
        return;
    }
    const Wide weight = weights[next];
    enumerate(weights, next + 1, stop, value, modulus, results);
    enumerate(weights, next + 1, stop, (value + weight) % modulus, modulus, results);
    enumerate(weights, next + 1, stop, (value + modulus - weight) % modulus, modulus, results);
    if (next == weights.size() - 1) {
        // The last two physical sites contribute 0, +w, or -w. Their signed
        // differences therefore range from -2w to +2w.
        enumerate(weights, next + 1, stop, (value + 2 * weight) % modulus, modulus, results);
        enumerate(weights, next + 1, stop, (value + 2 * modulus - 2 * weight) % modulus,
                  modulus, results);
    }
}

std::size_t zero_differences(const std::vector<Wide>& weights, Wide modulus) {
    auto scaled = weights;
    for (Wide& weight : scaled) weight %= modulus;
    std::vector<Wide> left, right;
    const auto middle = (scaled.size() + 1) / 2;
    enumerate(scaled, 0, middle, 0, modulus, left);
    enumerate(scaled, middle, scaled.size(), 0, modulus, right);
    // Each signed list is symmetric under negation, so equal left and
    // right residues count precisely the pairs with zero total residue.
    std::sort(left.begin(), left.end());
    std::sort(right.begin(), right.end());
    std::size_t total = 0;
    for (std::size_t i = 0, j = 0; i < left.size() && j < right.size();) {
        if (left[i] < right[j]) {
            ++i;
        } else if (right[j] < left[i]) {
            ++j;
        } else {
            const auto next_i = std::upper_bound(left.begin() + i, left.end(), left[i]) - left.begin();
            const auto next_j = std::upper_bound(right.begin() + j, right.end(), right[j]) - right.begin();
            total += (next_i - i) * (next_j - j);
            i = next_i;
            j = next_j;
        }
    }
    return total;
}

std::vector<Wide> unused_at_zero(unsigned layers) {
    const unsigned width = layers * p;
    const Wide unit_divisor = power(layers - 2);
    const Wide guard = unit_divisor * power(9);
    std::vector<Wide> weights;
    Wide term = 1;
    for (unsigned j = 1; j < width; ++j) {
        const Wide magnitude = term * (width - j) % guard;
        term = magnitude ? guard - magnitude : 0;
        const unsigned layer = j / p, offset = j % p;
        if ((layer == layers - 2 && offset >= 249) ||
            (layer == layers - 1 && offset >= 237 && offset <= 255)) {
            if (term % unit_divisor) throw std::logic_error("wrong common valuation");
            weights.push_back(term / unit_divisor);
        }
    }
    if (weights.size() != 27) throw std::logic_error("wrong site count");
    return weights;
}

} // namespace

int main() {
    for (const unsigned layers : {5u, 6u}) {
        const auto weights = unused_at_zero(layers);
        const auto guard_count = zero_differences(weights, power(9));
        const auto lower_count = zero_differences(weights, power(4));
        std::cout << layers << " layers: " << guard_count << " signed guard-zero differences; "
                  << lower_count << " signed differences at smaller precision.\n";
        if (guard_count != 1 || lower_count != 3169) return 1;
    }
}
