#include "erdos404_cyclic_subset_bits.hpp"

#include <algorithm>
#include <bit>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <string_view>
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

void check_anchor_good_classes() {
    constexpr unsigned p = 101, depth = 5, families = 4, quota = 39, start = 32;
    using Wide = unsigned __int128;
    const Moduli moduli{p, depth};
    auto join = moduli;
    join.coarse = power(p, 3);
    join.high = join.full / join.coarse;
    join.point_bits = std::bit_width(join.high * p - 1);
    const unsigned coarse_quotient = moduli.coarse / join.coarse;
    const unsigned high = moduli.high;
    const auto weights = weights_at_zero(moduli);
    std::vector<Word> constants;
    for (const auto& weight : weights) constants.push_back(weight.constant % join.coarse);
    const unsigned prefix = erdos404::first_complete(constants, join.coarse);
    if (prefix > start || start + families * quota > weights.size()) {
        throw std::runtime_error("anchor and reservoir sites are not disjoint");
    }
    std::cout << "p=" << p << ", depth " << depth << ", anchor prefix " << prefix
              << " covers p^3; " << families << " reservoirs of " << quota
              << " sites start at offset " << start << '\n';

    std::vector<unsigned> coarse_increments(p);
    for (unsigned i = 0; i < families; ++i) {
        const auto left = enumerate(weights, start + i, families, quota / 2, join, false);
        const auto right = enumerate(weights, start + i + families * (quota / 2), families,
                                     quota - quota / 2, join, true);
        auto packed = zero_points(left, right, join);
        const Word total = packed.size();
        if (!total) throw std::runtime_error("empty anchored reservoir");
        const auto points = count_points(packed, p);

        // The p^5*u term does not affect the p^4 coarse label.
        std::vector<Word> coarse(coarse_quotient);
        for (const auto& point : points) coarse[point.constant % coarse_quotient] += point.multiplicity;
        Word squared = 0;
        for (const Word count : coarse) squared += count * count;
        std::vector<Word> convolved(coarse_quotient);
        for (unsigned x = 0; x < coarse_quotient; ++x) {
            for (unsigned y = 0; y < coarse_quotient; ++y) {
                convolved[(x + y) % coarse_quotient] += coarse[x] * coarse[y];
            }
        }
        Wide fourth = 0;
        for (const Word count : convolved) fourth += Wide(count) * count;
        const Wide total2 = Wide(total) * total, total4 = total2 * total2;
        const Wide e2_numerator = coarse_quotient * Wide(squared) - total2;
        const Wide e4_numerator = coarse_quotient * fourth - total4;
        if (e2_numerator * 100 >= total2 || e4_numerator * 1000000 >= total4) {
            throw std::runtime_error("coarse Fourier moment bound exceeds the certified threshold");
        }

        unsigned minimum = high, min_good = coarse_quotient;
        double maximum_collision = 0;
        std::vector<Word> collisions(coarse_quotient);
        std::vector<unsigned> support(coarse_quotient);
        std::vector<unsigned> counts(coarse_quotient * high);
        for (unsigned u = 0; u < p; ++u) {
            std::fill(counts.begin(), counts.end(), 0);
            std::fill(collisions.begin(), collisions.end(), 0);
            std::fill(support.begin(), support.end(), 0);
            for (const auto [value, derivative, multiplicity] : points) {
                const unsigned lower = value % coarse_quotient;
                const unsigned upper = value / coarse_quotient;
                const unsigned shifted = (upper + Word(p) * u * derivative) % high;
                auto& n = counts[lower * high + shifted];
                support[lower] += n == 0;
                collisions[lower] += Word(multiplicity) * (2 * Word(n) + multiplicity);
                n += multiplicity;
            }
            unsigned good = 0;
            for (unsigned b = 0; b < coarse_quotient; ++b) {
                // Kneser's bound for a proper sum is M + (families-2)M/p.
                if (coarse[b]) {
                    // The reciprocal of the conditional collision bounds the support.
                    good += high * Word(p + families - 2) * collisions[b]
                            < Word(families * p) * coarse[b] * coarse[b];
                    maximum_collision = std::max(maximum_collision,
                        double(high) * collisions[b] / coarse[b] / coarse[b]);
                }
            }
            if (!good) throw std::runtime_error("empty reservoir of good coarse classes");
            min_good = std::min(min_good, good);
            minimum = std::min(minimum, *std::min_element(support.begin(), support.end()));
            coarse_increments[u] += good - 1;
        }
        std::cout << "  " << total << " masks, min high support " << minimum
                  << ", min good coarse classes " << min_good << ", max p^2 c_b="
                  << std::setprecision(9) << maximum_collision
                  << ", coarse e2=" << double(e2_numerator) / double(total2)
                  << ", coarse e4=" << double(e4_numerator) / double(total4) << '\n';
    }
    if (*std::min_element(coarse_increments.begin(), coarse_increments.end()) < coarse_quotient - 1) {
        throw std::runtime_error("good classes do not cover the coarse quotient");
    }
}

void check_anchor_surplus_257(unsigned depth, unsigned anchor_exponent,
                              unsigned coarse_exponent, unsigned start, unsigned quota) {
    constexpr unsigned p = 257, families = 10;
    using Wide = unsigned __int128;
    const Moduli moduli{p, depth};
    auto join = moduli;
    join.coarse = power(p, anchor_exponent);
    join.high = join.full / join.coarse;
    join.point_bits = std::bit_width(join.high * p - 1);
    const unsigned q = power(p, coarse_exponent - anchor_exponent);
    const unsigned high = power(p, depth + 1 - coarse_exponent);
    const unsigned rows_per_coarse_class = high / p;
    const unsigned rows = q * rows_per_coarse_class;
    const auto weights = weights_at_zero(moduli);
    std::vector<Word> constants;
    for (const auto& weight : weights) constants.push_back(weight.constant % join.coarse);
    const unsigned prefix = erdos404::first_complete(constants, join.coarse);
    if (prefix > start || start + families * quota > weights.size()) {
        throw std::runtime_error("anchor and reservoir sites are not disjoint");
    }
    std::cout << "p=" << p << ", depth " << depth << ", anchor prefix " << prefix
              << " covers p^" << anchor_exponent << ", coarse p^" << coarse_exponent
              << "; " << families << " reservoirs of " << quota
              << " sites start at offset " << start << '\n';

    std::vector<unsigned> inverse(p);
    inverse[1] = 1;
    for (unsigned a = 2; a < p; ++a) inverse[a] = p - (p / a) * inverse[p % a] % p;
    const auto row_index = [=](unsigned value) {
        return (value % q) * rows_per_coarse_class + (value / q) % rows_per_coarse_class;
    };
    for (unsigned i = 0; i < families; ++i) {
        const auto left = enumerate(weights, start + i, families, quota / 2, join, false);
        const auto right = enumerate(weights, start + i + families * (quota / 2), families,
                                     quota - quota / 2, join, true);
        auto packed = zero_points(left, right, join);
        const Word total = packed.size();
        if (!total) throw std::runtime_error("empty anchored reservoir");
        const auto points = count_points(packed, p);

        std::vector<Word> coarse(q);
        std::vector<unsigned> offsets(rows + 1);
        for (const auto& point : points) {
            coarse[point.constant % q] += point.multiplicity;
            ++offsets[row_index(point.constant) + 1];
        }
        std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());
        auto cursor = offsets;
        std::vector<Point> by_row(points.size());
        for (const auto& point : points) by_row[cursor[row_index(point.constant)]++] = point;

        Word squared = 0;
        Wide fourth = 0;
        for (const Word count : coarse) {
            const Word count2 = count * count;
            squared += count2;
            fourth += Wide(count2) * count2;
        }
        const Wide squared2 = Wide(squared) * squared;
        const Wide e2_numerator = q * fourth - squared2;
        if (e2_numerator * 4 >= squared2) {
            throw std::runtime_error("squared-mass coarse Fourier excess exceeds 1/4");
        }

        std::vector<Word> global_collisions(p), collisions(p);
        std::vector<unsigned> good(p);
        for (unsigned b = 0; b < q; ++b) {
            Word diagonal = 0;
            std::fill(collisions.begin(), collisions.end(), 0);
            const unsigned last_row = (b + 1) * rows_per_coarse_class;
            for (unsigned row = b * rows_per_coarse_class; row < last_row; ++row) {
                const unsigned last = offsets[row + 1];
                for (unsigned j = offsets[row]; j < last; ++j) {
                    const auto [v1, d1, n1] = by_row[j];
                    diagonal += n1 * Word(n1);
                    const unsigned y1 = v1 / rows;
                    for (unsigned k = j + 1; k < last; ++k) {
                        const auto [v2, d2, n2] = by_row[k];
                        // Distinct affine points of unequal slopes meet at exactly one u.
                        if (d1 == d2) continue;
                        const unsigned y2 = v2 / rows;
                        const unsigned u = (p + y2 - y1) * inverse[(p + d1 - d2) % p] % p;
                        collisions[u] += 2 * Word(n1) * n2;
                    }
                }
            }
            for (unsigned u = 0; u < p; ++u) {
                const Word count = collisions[u] + diagonal;
                global_collisions[u] += count;
                good[u] += count * high * (p + families - 2)
                           < Word(families * p) * coarse[b] * coarse[b];
            }
        }
        const Word maximum = *std::max_element(global_collisions.begin(), global_collisions.end());
        if (Wide(high) * maximum * 2 >= 19 * Wide(squared)) {
            throw std::runtime_error("relative high collision exceeds 19/2");
        }
        std::cout << "  " << total << " masks, min individually good classes "
                  << *std::min_element(good.begin(), good.end()) << '/' << q
                  << ", max M*R=" << std::setprecision(9) << double(high) * maximum / squared
                  << ", squared-mass coarse e2=" << double(e2_numerator) / double(squared2) << '\n';
    }

    // Each squared-mass support score exceeds 2/19, and each nontrivial
    // Fourier l2 norm is less than 1/2. Compare the resulting surplus with Kneser's bound.
    constexpr Word scale = Word{1} << families;
    static_assert(2 * families * p * (scale - 2) > 19 * (p + families - 2) * (scale + 1));
}

// Accumulate exact paired differences in two affine coordinates. Both masks
// in a pair are drawn from the same coarse label in the zero anchor class.
void emit_anchor_fourier_257(unsigned depth, unsigned start, unsigned quota,
                             int sample_parameter = -1) {
    constexpr unsigned p = 257, families = 10, q = p * p;
    const Moduli moduli{p, depth};
    auto join = moduli;
    join.coarse = power(p, depth - 2);
    join.high = q * Word(p);
    join.point_bits = std::bit_width(join.high * p - 1);
    const auto weights = weights_at_zero(moduli);
    std::vector<Word> constants;
    for (const auto& weight : weights) constants.push_back(weight.constant % join.coarse);
    const unsigned prefix = erdos404::first_complete(constants, join.coarse);
    if (prefix > start || start + families * quota > weights.size()) {
        throw std::runtime_error("anchor and reservoir sites are not disjoint");
    }
    if (sample_parameter >= 0) {
        if (sample_parameter >= int(p)) throw std::invalid_argument("parameter must be in F_257");
        std::cout << "257-affine-" << depth << "-u" << sample_parameter << ' ' << p << ' '
                  << p << ' ' << q << ' ' << families << '\n';
    } else {
        std::cout << "257-affine-" << depth << ' ' << p << ' ' << q << ' '
                  << p << ' ' << families << ' ' << p << '\n';
    }

    for (unsigned i = 0; i < families; ++i) {
        const auto left = enumerate(weights, start + i, families, quota / 2, join, false);
        const auto right = enumerate(weights, start + i + families * (quota / 2), families,
                                     quota - quota / 2, join, true);
        auto packed = zero_points(left, right, join);
        if (packed.empty()) throw std::runtime_error("empty anchored reservoir");
        const auto points = count_points(packed, p);
        if (sample_parameter >= 0) {
            static_assert(std::endian::native == std::endian::little);
            std::vector<std::uint32_t> multiplicity(join.high);
            for (const auto& point : points) {
                const Word value = point.constant + Word(q) * sample_parameter * point.derivative;
                multiplicity[value % join.high] += point.multiplicity;
            }
            std::cout.write(reinterpret_cast<const char*>(multiplicity.data()),
                            std::streamsize(multiplicity.size() * sizeof(std::uint32_t)));
            continue;
        }
        struct Digit {
            unsigned constant, slope, multiplicity;
        };
        std::vector<unsigned> offsets(q + 1);
        std::vector<Word> mass(q);
        for (const auto& point : points) {
            const unsigned b = point.constant % q;
            ++offsets[b + 1];
            mass[b] += point.multiplicity;
        }
        std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());
        auto cursor = offsets;
        std::vector<Digit> by_label(points.size());
        for (const auto& point : points) {
            const unsigned b = point.constant % q;
            by_label[cursor[b]++] = {point.constant / q, point.derivative, point.multiplicity};
        }

        Word total = 0;
        std::vector<Word> paired(q);
        for (unsigned b = 0; b < q; ++b) {
            const Word square = mass[b] * mass[b];
            total += square;
            std::cout << square << (b + 1 == q ? '\n' : ' ');
            const unsigned last = offsets[b + 1];
            for (unsigned j = offsets[b]; j < last; ++j) {
                const auto [a1, d1, n1] = by_label[j];
                paired[0] += Word(n1) * n1;
                for (unsigned k = j + 1; k < last; ++k) {
                    const auto [a2, d2, n2] = by_label[k];
                    const unsigned x = (p + a1 - a2) % p;
                    const unsigned y = (p + d1 - d2) % p;
                    const Word count = Word(n1) * n2;
                    paired[y * p + x] += count;
                    paired[(y == 0 ? 0 : p - y) * p + (x == 0 ? 0 : p - x)] += count;
                }
            }
        }
        if (std::accumulate(paired.begin(), paired.end(), Word(0)) != total) {
            throw std::runtime_error("wrong affine histogram mass");
        }
        for (unsigned u = 0; u < p; ++u) {
            std::vector<Word> hist(p);
            for (unsigned slope = 0; slope < p; ++slope) {
                unsigned shift = u * slope % p;
                for (unsigned constant = 0; constant < p; ++constant) {
                    hist[shift] += paired[slope * p + constant];
                    if (++shift == p) shift = 0;
                }
            }
            for (unsigned d = 0; d < p; ++d) {
                std::cout << hist[d] << (d + 1 == p ? '\n' : ' ');
            }
        }
    }
}

} // namespace

int main(int argc, char** argv) {
    if (argc == 2 && std::string_view(argv[1]) == "--anchor-good") {
        check_anchor_good_classes();
        return 0;
    }
    if (argc == 2 && std::string_view(argv[1]) == "--anchor-surplus") {
        check_anchor_surplus_257(4, 2, 3, 29, 37);
        check_anchor_surplus_257(5, 3, 4, 37, 45);
        check_anchor_surplus_257(5, 3, 5, 37, 45);
        return 0;
    }
    if (argc == 2 && std::string_view(argv[1]) == "--fourier-257-4") {
        emit_anchor_fourier_257(4, 29, 37);
        return 0;
    }
    if (argc == 2 && std::string_view(argv[1]) == "--fourier-257-5") {
        emit_anchor_fourier_257(5, 37, 45);
        return 0;
    }
    if (argc == 3 && std::string_view(argv[1]) == "--fourier-257-5-sample") {
        emit_anchor_fourier_257(5, 37, 45, std::stoi(argv[2]));
        return 0;
    }
    if (argc != 1) throw std::runtime_error(
        "usage: checker [--anchor-good|--anchor-surplus|--fourier-257-4|--fourier-257-5|"
        "--fourier-257-5-sample u]");
    check(101, 4, 4, 32);
    check(257, 4, 10, 37);
    check(101, 5, 4, 39);
    check(257, 5, 10, 45);
    return 0;
}
