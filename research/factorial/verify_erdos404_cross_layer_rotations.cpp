#include <algorithm>
#include <cstdint>
#include <gmpxx.h>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

using Word = std::uint64_t;
using Wide = unsigned __int128;

namespace {

using Counts = std::vector<Word>;

// Ordered mask differences contribute one copy at each sign and two at zero.
Counts difference_counts(unsigned modulus, const std::vector<unsigned>& weights) {
    Counts counts(modulus), next(modulus);
    counts[0] = 1;
    for (unsigned w : weights) {
        w %= modulus;
        unsigned plus = w, minus = w ? modulus - w : 0;
        for (unsigned x = 0; x < modulus; ++x) {
            next[x] = 2 * counts[x] + counts[plus] + counts[minus];
            if (++plus == modulus) plus = 0;
            if (++minus == modulus) minus = 0;
        }
        counts.swap(next);
    }
    return counts;
}

Counts fold(const Counts& counts, unsigned modulus) {
    Counts folded(modulus);
    for (unsigned j = 0; j < counts.size(); ++j) folded[j % modulus] += counts[j];
    return folded;
}

std::vector<unsigned> primitive_powers(unsigned p, unsigned modulus) {
    const unsigned size = modulus - modulus / p;
    for (unsigned g = 2; g < modulus; ++g) {
        if (g % p == 0) continue;
        std::vector<unsigned> powers{1};
        unsigned x = g;
        while (x != 1) {
            powers.push_back(x);
            x = Word(x) * g % modulus;
        }
        if (powers.size() == size) return powers;
    }
    throw std::logic_error("unit group has no generator");
}

// Reverse the second input for correlation. Every output coefficient is less
// than 2^128, since the total product of the mask-difference counts is.
mpz_class pack(const Counts& counts, bool reverse) {
    std::vector<Word> limbs(2 * counts.size());
    for (unsigned j = 0; j < counts.size(); ++j) {
        const unsigned k = reverse && j ? counts.size() - j : j;
        limbs[2 * k] = counts[j];
    }
    mpz_class packed;
    mpz_import(packed.get_mpz_t(), limbs.size(), -1, sizeof(Word), 0, 0, limbs.data());
    return packed;
}

std::vector<Wide> correlate(const Counts& left, const Counts& right) {
    const mpz_class evaluated = pack(left, false) * pack(right, true);
    std::vector<Word> limbs(4 * left.size());
    mpz_export(limbs.data(), nullptr, -1, sizeof(Word), 0, 0, evaluated.get_mpz_t());
    std::vector<Wide> correlation(left.size());
    for (unsigned j = 0; j < 2 * left.size(); ++j) {
        const Wide coefficient = (Wide(limbs[2 * j + 1]) << 64) | limbs[2 * j];
        correlation[j % left.size()] += coefficient;
    }
    return correlation;
}

std::vector<Wide> rotated_collisions(const Counts& a, const Counts& b, unsigned p,
                                      const std::vector<unsigned>& rotations) {
    const unsigned modulus = a.size();
    std::vector<Wide> results(rotations.size(), Wide(a[0]) * b[0]);
    for (unsigned stride = 1; stride < modulus; stride *= p) {
        unsigned order = modulus / stride;
        auto units = stride == 1 ? rotations : primitive_powers(p, order);
        Counts av, bv;
        std::vector<unsigned> logarithms(order);
        for (unsigned j = 0; j < units.size(); ++j) {
            const unsigned y = units[j] * stride;
            av.push_back(a[y]);
            bv.push_back(b[y]);
            logarithms[units[j]] = j;
        }
        const auto correlation = correlate(av, bv);
        for (unsigned j = 0; j < rotations.size(); ++j)
            results[j] += correlation[logarithms[rotations[j] % order]];
    }
    return results;
}

Wide direct_collision(const Counts& a, const Counts& b, unsigned rotation) {
    const unsigned modulus = a.size();
    Wide count = 0;
    for (unsigned y = 0; y < modulus; ++y)
        count += Wide(b[y]) * a[(modulus - Word(y) * rotation % modulus) % modulus];
    return count;
}

long double mass(Wide numerator, unsigned exponent) {
    return static_cast<long double>(numerator) / static_cast<long double>(Wide(1) << exponent);
}

void report(const char* label, std::vector<Wide> values, Wide actual, unsigned exponent) {
    std::sort(values.begin(), values.end());
    const auto rank = std::lower_bound(values.begin(), values.end(), actual) - values.begin();
    const auto tied = std::upper_bound(values.begin(), values.end(), actual) - values.begin() - rank;
    long double total = 0;
    for (Wide value : values) total += mass(value, exponent);
    std::cout << label << " rotations=" << values.size()
              << " min=" << mass(values.front(), exponent)
              << " median=" << mass(values[values.size() / 2], exponent)
              << " max=" << mass(values.back(), exponent)
              << " mean=" << total / values.size()
              << " below-factorial=" << rank << " tied=" << tied << '\n';
}

void check(unsigned group, unsigned u) {
    constexpr unsigned p = 257, modulus = p * p, full = p * modulus;
    if (group >= 10 || u >= p) throw std::invalid_argument("group or boundary parameter out of range");
    const std::vector<unsigned> anchors{4, 9, 43, 115, 143, 165, 199, 211, 234};
    std::vector<unsigned> free;
    for (unsigned j = 0; j < p; ++j)
        if (!std::binary_search(anchors.begin(), anchors.end(), j)) free.push_back(j);

    std::vector<unsigned> early, late;
    unsigned weight = 1;
    for (unsigned j = 0; j < 2 * p; ++j) {
        if (j) weight = Word(weight) * (full + modulus * u + j - 2 * p) % full;
        const auto site = std::lower_bound(free.begin(), free.end(), j % p);
        if (site == free.end() || *site != j % p) continue;
        const unsigned position = site - free.begin();
        if (position % 10 != group) continue;
        if (j < p) {
            if (weight % p == 0) throw std::logic_error("incorrect early valuation");
            early.push_back(weight);
        } else {
            if (weight % p != 0 || weight % modulus == 0)
                throw std::logic_error("incorrect late valuation");
            late.push_back(weight / p);
        }
    }
    const unsigned exponent = 2 * (early.size() + late.size());
    if (exponent > 100) throw std::logic_error("count exceeds word bound");

    Counts a;
    {
        const auto counts = difference_counts(full, early);
        for (unsigned x = 0; x < modulus; ++x) a.push_back(counts[p * x]);
    }
    const auto b = difference_counts(modulus, late);
    const auto low_a = fold(a, p), low_b = fold(b, p);
    const auto units = primitive_powers(p, modulus);
    const auto collisions = rotated_collisions(a, b, p, units);
    const auto low_collisions = rotated_collisions(low_a, low_b, p, primitive_powers(p, p));
    const auto low_units = primitive_powers(p, p);
    std::vector<unsigned> low_log(p);
    for (unsigned j = 0; j < low_units.size(); ++j) low_log[low_units[j]] = j;
    std::vector<Wide> all, same_lower;
    for (unsigned j = 0; j < units.size(); ++j) {
        const auto rotation = units[j];
        const Wide high = full * collisions[j];
        const Wide low = modulus * low_collisions[low_log[rotation % p]];
        if (high < low) throw std::logic_error("negative primitive shell mass");
        if (rotation == 1 || rotation % p == 1 || j % 997 == 0) {
            if (collisions[j] != direct_collision(a, b, rotation) ||
                low_collisions[low_log[rotation % p]] != direct_collision(low_a, low_b, rotation))
                throw std::logic_error("packing replay disagrees with direct collision count");
        }
        all.push_back(high - low);
        if (rotation % p == 1) same_lower.push_back(high - low);
    }
    const Wide denominator = Wide(1) << exponent;
    if (*std::max_element(all.begin(), all.end()) > (denominator - 1) / 40000 ||
        *std::max_element(same_lower.begin(), same_lower.end()) > (denominator - 1) / 900000)
        throw std::logic_error("primitive mass exceeds the stated limit");

    std::cout << std::setprecision(14) << "group=" << group << " u=" << u
              << " sites=" << early.size() << '+' << late.size()
              << " factorial=" << mass(all.front(), exponent) << '\n';
    report("all-units", all, all.front(), exponent);
    report("same-lower", same_lower, all.front(), exponent);

    if (group == 6 && u == 1) {
        if (!(all.front() * 1'000'000'000'000ULL > 2555 * denominator &&
              all.front() * 1'000'000'000'000ULL < 2556 * denominator))
            throw std::logic_error("factorial shell mass does not match the direct reference");
    }
}

}  // namespace

int main(int argc, char** argv) {
    try {
        if (argc != 3) throw std::invalid_argument("usage: checker GROUP U");
        check(std::stoul(argv[1]), std::stoul(argv[2]));
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
