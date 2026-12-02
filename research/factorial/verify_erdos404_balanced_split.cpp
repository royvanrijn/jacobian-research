// Exact matched-frequency shell diagnostics for balanced factorial-site splits.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

using Wide = unsigned __int128;
using Counts = std::vector<Wide>;
using Pairs = std::vector<std::pair<unsigned, unsigned>>;
constexpr unsigned p = 41;
constexpr std::uint64_t scale = 1'000'000;
constexpr std::array<unsigned, 6> anchor_offsets{0, 2, 3, 4, 5, 10};

struct Grid {
    unsigned q;
    unsigned low;

    std::size_t size() const { return std::size_t(q) * low; }
};

std::string decimal(Wide n) {
    std::string result;
    do {
        result.push_back(static_cast<char>('0' + n % 10));
        n /= 10;
    } while (n);
    std::reverse(result.begin(), result.end());
    return result;
}

std::string scaled(std::uint64_t n) {
    auto digits = std::to_string(n % scale);
    return std::to_string(n / scale) + "." + std::string(6 - digits.size(), '0') + digits;
}

Wide binomial(unsigned n, unsigned k) {
    Wide result = 1;
    for (unsigned j = 1; j <= k; ++j) result = result * (n + 1 - j) / j;
    return result;
}

std::uint64_t ceil_root(Wide n) {
    std::uint64_t high = 1;
    while (Wide(high) * high < n) high *= 2;
    std::uint64_t low = 0;
    while (low < high) {
        const auto middle = low + (high - low) / 2;
        if (Wide(middle) * middle < n) low = middle + 1;
        else high = middle;
    }
    return low;
}

// Convolve by the integer law with masses 2 at (0,0) and 1 at each
// signed displacement (w, side*w). The sum coordinate is mod q and the
// other coordinate is mod low.
void step(const Grid& grid, const Counts& prior, Counts& next, unsigned w,
          bool side_a, bool accumulate) {
    const unsigned up = w % grid.low;
    const unsigned down = (grid.low - up) % grid.low;
    const unsigned y_plus = side_a ? up : down;
    const unsigned y_minus = side_a ? down : up;
    for (unsigned y = 0; y < grid.low; ++y) {
        const Wide* base = prior.data() + std::size_t(y) * grid.q;
        const Wide* plus = prior.data() + std::size_t((y + y_minus) % grid.low) * grid.q;
        const Wide* minus = prior.data() + std::size_t((y + y_plus) % grid.low) * grid.q;
        Wide* row = next.data() + std::size_t(y) * grid.q;
        unsigned xp = (grid.q - w) % grid.q, xm = w;
        for (unsigned x = 0; x < grid.q; ++x) {
            const Wide value = 2 * base[x] + plus[xp] + minus[xm];
            if (accumulate) row[x] += value;
            else row[x] = value;
            if (++xp == grid.q) xp = 0;
            if (++xm == grid.q) xm = 0;
        }
    }
}

std::vector<unsigned> layer_weights(unsigned q, unsigned wanted) {
    // At N=0 mod q, these are the unit-normalized offsets in the
    // ordinary layer [N-5*41,N-4*41) of the actual 533-term window.
    unsigned value = 1;
    std::vector<unsigned> result;
    for (unsigned j = 0; j < p && result.size() < wanted; ++j) {
        if (j) value = std::uint64_t(value) * (q - 5 * p + j) % q;
        if (std::find(anchor_offsets.begin(), anchor_offsets.end(), j) == anchor_offsets.end())
            result.push_back(value);
    }
    if (result.size() != wanted || std::any_of(result.begin(), result.end(),
                                                [](unsigned w) { return w % p == 0; }))
        throw std::runtime_error("invalid factorial layer");
    return result;
}

Pairs make_pairs(const std::vector<unsigned>& weights, bool residue_separated) {
    const unsigned half = weights.size() / 2;
    std::vector<unsigned> order(weights.size());
    std::iota(order.begin(), order.end(), 0);
    if (residue_separated) {
        std::stable_sort(order.begin(), order.end(), [&](unsigned i, unsigned j) {
            return weights[i] % p < weights[j] % p;
        });
    }
    Pairs pairs;
    for (unsigned j = 0; j < half; ++j) {
        const auto a = weights[order[residue_separated ? j : 2 * j]];
        const auto b = weights[order[residue_separated ? j + half : 2 * j + 1]];
        if (residue_separated && a % p == b % p)
            throw std::runtime_error("equal unit residues in separated pairing");
        pairs.emplace_back(a, b);
    }
    return pairs;
}

Counts pair_axis(const Grid& grid, const Pairs& pairs, bool randomize, bool reverse_fixed = false) {
    Counts prior(grid.size()), intermediate(grid.size()), next(grid.size());
    prior[0] = 1;
    for (const auto& [a, b] : pairs) {
        step(grid, prior, intermediate, a, !reverse_fixed, false);
        step(grid, intermediate, next, b, reverse_fixed, false);
        if (randomize) {
            step(grid, prior, intermediate, a, false, false);
            step(grid, intermediate, next, b, true, true);
        }
        prior.swap(next);
    }
    return prior;
}

Counts balanced_axis(const Grid& grid, const std::vector<unsigned>& weights) {
    const unsigned half = weights.size() / 2;
    std::vector<Counts> prior(half + 1, Counts(grid.size())), next = prior;
    prior[0][0] = 1;
    for (unsigned i = 0; i < weights.size(); ++i) {
        for (unsigned used = 0; used <= std::min(i + 1, half); ++used) {
            if (used <= i) step(grid, prior[used], next[used], weights[i], false, false);
            if (used != 0) step(grid, prior[used - 1], next[used], weights[i], true, used <= i);
        }
        prior.swap(next);
    }
    return std::move(prior[half]);
}

struct Diagnostic {
    std::vector<Wide> collisions;
    std::uint64_t low;
    std::uint64_t high;
};

Diagnostic summarize(const Grid& grid, const Counts& axis, Wide normalizer) {
    if (std::accumulate(axis.begin(), axis.end(), Wide(0)) != normalizer)
        throw std::runtime_error("incorrect axis normalization");
    std::vector<Wide> collisions;
    for (unsigned divisor = grid.low; divisor <= grid.q; divisor *= p) {
        Wide count = 0;
        for (unsigned x = 0; x < grid.q; x += divisor) count += axis[x]; // y=0
        collisions.push_back(count);
    }
    const Wide den = collisions.front();
    if (!den) throw std::runtime_error("zero balanced lower collision weight");
    std::uint64_t high = 0, low = 0;
    unsigned order = 1;
    for (unsigned s = 1; s < collisions.size(); ++s) {
        const unsigned prior_order = order;
        order *= p;
        const Wide a = Wide(order) * collisions[s], b = Wide(prior_order) * collisions[s - 1];
        if (a < b) throw std::runtime_error("negative conductor shell");
        const Wide num = Wide(order - prior_order) * (a - b);
        constexpr Wide scale_squared = Wide(scale) * scale;
        const Wide squared = (num / den) * scale_squared
            + ((num % den) * scale_squared + den - 1) / den;
        const auto up = ceil_root(squared);
        high += up;
        low += up ? up - 1 : 0;
    }
    return {std::move(collisions), low, high};
}

enum class Outcome { insufficient, sufficient };

Diagnostic report(const std::string& label, const Grid& grid, const Counts& axis, Wide normalizer,
                  Outcome expected) {
    auto diagnostic = summarize(grid, axis, normalizer);
    if ((expected == Outcome::sufficient && diagnostic.high >= scale) ||
        (expected == Outcome::insufficient && diagnostic.low <= scale))
        throw std::runtime_error("unexpected conductor-shell comparison in " + label);
    std::cout << label << ": shell sum in [" << scaled(diagnostic.low)
              << ", " << scaled(diagnostic.high) << "]; axis counts";
    for (Wide count : diagnostic.collisions) std::cout << ' ' << decimal(count);
    std::cout << '\n';
    return diagnostic;
}

void audit(unsigned n, unsigned q, Outcome expected, bool include_balanced) {
    const Grid grid{q, p};
    auto weights = layer_weights(q, n);
    std::cout << n << " sites, exact moduli " << grid.low << " and " << grid.q << '\n';
    const unsigned half = n / 2;
    const Wide fixed_total = Wide(1) << (2 * n);
    for (bool separated : {false, true}) {
        const auto pairs = make_pairs(weights, separated);
        const std::string label = separated ? "unit-separated pairs" : "neighbor pairs";
        const auto fixed = report("fixed " + label, grid, pair_axis(grid, pairs, false), fixed_total, expected);
        const auto reversed = summarize(grid, pair_axis(grid, pairs, false, true), fixed_total);
        if (fixed.collisions != reversed.collisions) throw std::runtime_error("orientation reversal mismatch");
        report("random " + label, grid, pair_axis(grid, pairs, true), fixed_total << half, expected);
    }
    if (include_balanced) {
        report("uniform fixed-cardinality split", grid, balanced_axis(grid, weights),
               fixed_total * binomial(n, half), expected);
    }
}

void audit_tight_pairing() {
    const Grid grid{p * p * p, p};
    auto weights = layer_weights(grid.q, 35);
    // Drop offsets 30, 34, 38 of the original ordinary layer.
    for (unsigned index : {32U, 28U, 24U}) weights.erase(weights.begin() + index);
    std::cout << "32 sites after deleting offsets 30, 34, 38; exact moduli 41 and 68921\n";
    constexpr Wide fixed_total = Wide(1) << 64;
    for (bool separated : {false, true}) {
        auto pairs = make_pairs(weights, separated);
        const std::string label = separated ? "unit-separated pairs" : "neighbor pairs";
        const auto first = separated ? Outcome::insufficient : Outcome::sufficient;
        const auto alternate = separated ? Outcome::sufficient : Outcome::insufficient;
        report("fixed " + label, grid, pair_axis(grid, pairs, false), fixed_total, first);
        report("random " + label, grid, pair_axis(grid, pairs, true), fixed_total << 16, first);
        for (unsigned j = 1; j < pairs.size(); j += 2)
            std::swap(pairs[j].first, pairs[j].second);
        report("alternating fixed " + label, grid, pair_axis(grid, pairs, false), fixed_total, alternate);
    }
}

} // namespace

int main() {
    try {
        audit(20, p * p, Outcome::insufficient, true);
        audit(22, p * p, Outcome::sufficient, true);
        audit(32, p * p * p, Outcome::insufficient, false);
        audit(34, p * p * p, Outcome::sufficient, false);
        audit_tight_pairing();
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
