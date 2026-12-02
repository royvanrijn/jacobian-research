#include "erdos404_cyclic_subset_bits.hpp"

#include <algorithm>
#include <bit>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace {

using erdos404::Word;

Word power(Word base, unsigned exponent) {
    Word result = 1;
    for (unsigned j = 0; j < exponent; ++j) result *= base;
    return result;
}

struct Jet {
    Word constant = 0;
    Word derivative = 0;
};

struct Moduli {
    unsigned prime;
    unsigned depth;
    Word high = power(prime, 2);
    Word coarse = power(prime, depth - 1);
    Word full = coarse * high;
    unsigned derivative_bits = std::bit_width(prime - 1);
    unsigned point_bits = std::bit_width(high * prime - 1);
};

std::vector<Jet> weights_at_zero(Moduli moduli) {
    const unsigned p = moduli.prime;
    std::vector<Jet> weights(2 * p);
    weights[0].constant = 1;
    for (unsigned j = 1; j < weights.size(); ++j) {
        const auto [a, b] = weights[j - 1];
        const unsigned magnitude = 2 * p - j;
        const Word product = a * magnitude % moduli.full;
        const Word derivative = (a % p + p - (magnitude * b) % p) % p;
        weights[j] = {product ? moduli.full - product : 0, derivative};
    }
    return weights;
}

std::vector<Word> enumerate(const std::vector<Jet>& weights, unsigned start,
                            unsigned stride, unsigned terms, Moduli moduli, bool invert) {
    std::vector<Word> sums{0};
    sums.reserve(std::size_t{1} << terms);
    const Word derivative_mask = erdos404::low_bits(moduli.derivative_bits);
    // Pack the fine residue and derivative in a word during subset enumeration.
    for (unsigned j = 0; j < terms; ++j) {
        const auto [a, b] = weights[start + stride * j];
        const auto size = sums.size();
        for (std::size_t i = 0; i < size; ++i) {
            const Word constant = (sums[i] >> moduli.derivative_bits) + a;
            const Word derivative = (sums[i] & derivative_mask) + b;
            sums.push_back(((constant - moduli.full * (constant >= moduli.full))
                            << moduli.derivative_bits)
                           | (derivative - moduli.prime * (derivative >= moduli.prime)));
        }
    }
    // Repack by coarse join key and retain the high data of each original sum.
    for (auto& mask : sums) {
        const Word constant = mask >> moduli.derivative_bits;
        const Word derivative = mask & derivative_mask;
        const Word residue = constant % moduli.coarse;
        const Word key = invert && residue ? moduli.coarse - residue : residue;
        const Word point = constant / moduli.coarse * moduli.prime + derivative;
        mask = (key << moduli.point_bits) | point;
    }
    std::sort(sums.begin(), sums.end());
    return sums;
}

std::vector<Word> zero_points(const std::vector<Word>& left, const std::vector<Word>& right,
                              Moduli moduli) {
    std::vector<Word> points;
    const Word point_mask = erdos404::low_bits(moduli.point_bits);
    std::size_t i = 0, j = 0;
    while (i < left.size() && j < right.size()) {
        const Word key = left[i] >> moduli.point_bits;
        const Word right_key = right[j] >> moduli.point_bits;
        if (key < right_key) {
            ++i;
            continue;
        }
        if (key > right_key) {
            ++j;
            continue;
        }
        std::size_t last = j + 1;
        while (last < right.size() && (right[last] >> moduli.point_bits) == key) ++last;
        do {
            const Word a = (left[i] & point_mask) / moduli.prime;
            const Word b = (left[i] & point_mask) % moduli.prime;
            for (std::size_t k = j; k < last; ++k) {
                const Word right_point = right[k] & point_mask;
                // Nonzero complementary coarse residues add to one coarse modulus.
                const Word constant = a + right_point / moduli.prime + (key != 0);
                const Word derivative = b + right_point % moduli.prime;
                points.push_back((constant % moduli.high) * moduli.prime
                                 + derivative % moduli.prime);
            }
        } while (++i < left.size() && (left[i] >> moduli.point_bits) == key);
        j = last;
    }
    return points;
}

struct Point {
    unsigned constant;
    unsigned derivative;
    unsigned multiplicity;
};

std::vector<Point> count_points(std::vector<Word>& packed, unsigned prime) {
    std::sort(packed.begin(), packed.end());
    std::vector<Point> points;
    for (Word point : packed) {
        const unsigned constant = point / prime;
        const unsigned derivative = point % prime;
        if (points.empty() || points.back().constant != constant ||
            points.back().derivative != derivative) {
            points.push_back({constant, derivative, 1});
        } else {
            ++points.back().multiplicity;
        }
    }
    return points;
}

void check(unsigned p, unsigned depth, unsigned families, unsigned quota) {
    const Moduli moduli{p, depth};
    const auto weights = weights_at_zero(moduli);
    std::vector<Word> constants;
    for (const auto& weight : weights) constants.push_back(weight.constant % moduli.coarse);
    const unsigned prefix = erdos404::first_complete(constants, moduli.coarse);
    if (prefix + families * quota > weights.size()) throw std::runtime_error("not enough sites");
    // At N=p^depth*u, the normalized high value above p^(depth-1) is a+p*u*b.
    unsigned projected_increment = 0;
    std::vector<unsigned> increments(p);
    std::cout << "p=" << p << ", depth " << depth << ", coarse prefix " << prefix
              << ", " << families << " reservoirs of " << quota << " sites\n";
    for (unsigned i = 0; i < families; ++i) {
        const auto left = enumerate(weights, prefix + i, families, quota / 2, moduli, false);
        const auto right = enumerate(weights, prefix + i + families * (quota / 2), families,
                                     quota - quota / 2, moduli, true);
        auto packed = zero_points(left, right, moduli);
        const auto pairs = packed.size();
        const auto points = count_points(packed, p);
        if (points.empty()) throw std::runtime_error("empty reservoir");

        std::vector<bool> projected(p);
        for (const auto& point : points) projected[point.constant % p] = true;
        projected_increment += std::count(projected.begin(), projected.end(), true) - 1;
        unsigned minimum = moduli.high, maximum = 0;
        Word max_collisions = 0;
        std::vector<unsigned> counts(moduli.high);
        for (unsigned u = 0; u < p; ++u) {
            unsigned support = 0;
            Word collisions = 0;
            std::fill(counts.begin(), counts.end(), 0);
            for (const auto [a, b, multiplicity] : points) {
                const unsigned value = (a + Word(p) * u * b) % moduli.high;
                support += counts[value] == 0;
                collisions += Word(multiplicity) * (2 * Word(counts[value]) + multiplicity);
                counts[value] += multiplicity;
            }
            increments[u] += support - 1;
            minimum = std::min(minimum, support);
            maximum = std::max(maximum, support);
            max_collisions = std::max(max_collisions, collisions);
        }
        std::cout << "  " << pairs << " masks, " << points.size()
                  << " affine points, high support " << minimum << "–" << maximum
                  << ", max p^2 c_0=" << std::fixed << std::setprecision(6)
                  << double(moduli.high) * max_collisions / pairs / pairs << '\n';
    }
    const unsigned minimum = *std::min_element(increments.begin(), increments.end());
    std::cout << "  sum of support increments, mod p: " << projected_increment
              << ", mod p^2: at least " << minimum << '\n';
    if (projected_increment < p - 1 || minimum < moduli.high - 1) {
        throw std::runtime_error("quotient criterion is inconclusive");
    }
}

} // namespace

int main() {
    check(101, 4, 4, 32);
    check(257, 4, 10, 37);
    check(101, 5, 4, 39);
    check(257, 5, 10, 45);
}
