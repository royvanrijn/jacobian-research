#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace {

using Word = std::uint64_t;
using Bits = std::vector<Word>;

Word power(Word base, unsigned exponent) {
    Word result = 1;
    for (unsigned j = 0; j < exponent; ++j) {
        result *= base;
    }
    return result;
}

Word low_bits(unsigned count) {
    return count == 64 ? ~Word{0} : (Word{1} << count) - 1;
}

std::vector<Word> block_weights(Word prime, Word boundary, Word modulus) {
    std::vector<Word> weights{1};
    for (Word j = 1; j < prime; ++j) {
        const Word factor = (modulus + boundary - prime + j) % modulus;
        weights.push_back(static_cast<unsigned __int128>(weights.back()) * factor % modulus);
    }
    return weights;
}

Word cyclic_word(const Bits& support, Word start, Word modulus) {
    const Word index = start / 64;
    const unsigned offset = start % 64;
    Word result = support[index] >> offset;
    if (offset != 0 && index + 1 < support.size()) {
        result |= support[index + 1] << (64 - offset);
    }
    const Word tail = modulus - start;
    if (tail < 64) {
        result = (result & low_bits(tail)) | (support.front() << tail);
    }
    return result;
}

std::vector<Word> subset_sums(std::span<const Word> weights, Word modulus) {
    std::vector<Word> sums{0};
    sums.reserve(std::size_t{1} << weights.size());
    for (Word weight : weights) {
        const auto length = sums.size();
        for (std::size_t k = 0; k < length; ++k) {
            const Word sum = sums[k] + weight;
            sums.push_back(sum >= modulus ? sum - modulus : sum);
        }
    }
    return sums;
}

std::size_t first_complete(std::span<const Word> weights, Word modulus) {
    const auto seed_count = std::min({std::size_t{20}, weights.size(),
                                     std::size_t(std::bit_width(modulus - 1) - 1)});
    auto seeds = subset_sums(weights.first(seed_count), modulus);
    Bits support((modulus + 63) / 64);
    Bits shifted(support.size());
    for (Word seed : seeds) {
        support[seed / 64] |= Word{1} << (seed % 64);
    }
    const Word tail_mask = low_bits(modulus - 64 * (support.size() - 1));
    for (std::size_t j = seed_count; j < weights.size(); ++j) {
        const Word weight = weights[j];
        Word start = weight == 0 ? 0 : modulus - weight;
        Word complete = ~Word{0};
        for (Word index = 0; index + 1 < support.size(); ++index) {
            shifted[index] = support[index] | cyclic_word(support, start, modulus);
            complete &= shifted[index];
            start += 64;
            if (start >= modulus) {
                start -= modulus;
            }
        }
        shifted.back() = (support.back() | cyclic_word(support, start, modulus)) & tail_mask;
        if (complete == ~Word{0} && shifted.back() == tail_mask) {
            return j + 1;
        }
        support.swap(shifted);
    }
    throw std::runtime_error("block did not cover");
}

template <typename Visitor>
Word visit_zero_class(std::vector<Word> left, std::vector<Word> right,
                      Word lower, Word high, Visitor visit) {
    // Equal low keys of the left sums and negated right sums mean
    // that the original full sums add to a multiple of lower.
    const Word modulus = lower * high;
    const unsigned high_bits = std::bit_width(high - 1);
    const auto high_mask = low_bits(high_bits);
    const auto pack = [&](Word value) {
        return ((value % lower) << high_bits) | (value / lower);
    };
    for (auto& value : left) {
        value = pack(value);
    }
    for (auto& value : right) {
        value = pack(value == 0 ? 0 : modulus - value);
    }
    std::sort(left.begin(), left.end());
    std::sort(right.begin(), right.end());

    Word matches = 0;
    std::size_t i = 0, j = 0;
    while (i < left.size() && j < right.size()) {
        const auto first_key = left[i] >> high_bits;
        const auto second_key = right[j] >> high_bits;
        if (first_key < second_key) {
            ++i;
        } else if (first_key > second_key) {
            ++j;
        } else {
            std::size_t ii = i, jj = j;
            while (ii < left.size() && (left[ii] >> high_bits) == first_key) {
                ++ii;
            }
            while (jj < right.size() && (right[jj] >> high_bits) == second_key) {
                ++jj;
            }
            matches += (ii - i) * (jj - j);
            for (; i < ii; ++i) {
                for (std::size_t k = j; k < jj; ++k) {
                    visit(((left[i] & high_mask) + high - (right[k] & high_mask)) % high);
                }
            }
            j = jj;
        }
    }
    return matches;
}

void check_digit_coverage(Word prime, unsigned depth, std::vector<Word> left,
                          std::vector<Word> right, Word lower, Word high) {
    std::vector<bool> digits(high);
    const Word matches = visit_zero_class(std::move(left), std::move(right), lower, high,
                                          [&](Word shift) { digits[shift] = true; });
    const auto covered = std::count(digits.begin(), digits.end(), true);
    std::cout << prime << '^' << depth << " disjoint high-digit masks: " << matches
              << " matches give " << covered << '/' << high << " shifts\n";
    if (covered != static_cast<std::ptrdiff_t>(high)) {
        throw std::runtime_error("a high digit is missing");
    }
}

void check_fifth_digit(Word prime, std::size_t coarse_terms, std::size_t list_terms) {
    const Word lower = power(prime, 4);
    const Word modulus = prime * lower;
    const auto weights = block_weights(prime, 0, modulus);
    if (coarse_terms + 2 * list_terms > weights.size()) {
        throw std::runtime_error("overlapping or out-of-range block pieces");
    }
    std::cout << prime << "^5 repair uses offsets " << coarse_terms << " through "
              << coarse_terms + 2 * list_terms - 1 << '\n';
    check_digit_coverage(prime, 5,
                         subset_sums(std::span(weights).subspan(coarse_terms, list_terms), modulus),
                         subset_sums(std::span(weights).subspan(coarse_terms + list_terms, list_terms), modulus),
                         lower, prime);
}

void check_sixth_digit(Word prime, std::size_t coarse_terms, std::size_t list_terms,
                       unsigned coarse_exponent) {
    const Word modulus = power(prime, 6);
    const Word inner_lower = power(prime, 2);
    const auto weights = block_weights(prime, 0, modulus);
    if (coarse_terms + 4 * list_terms > weights.size()) {
        throw std::runtime_error("overlapping or out-of-range block pieces");
    }
    const auto menu = [&](std::size_t first) {
        std::vector<Word> shifts;
        visit_zero_class(subset_sums(std::span(weights).subspan(first, list_terms), modulus),
                         subset_sums(std::span(weights).subspan(first + list_terms, list_terms), modulus),
                         inner_lower, modulus / inner_lower,
                         [&](Word shift) { shifts.push_back(shift); });
        return shifts;
    };
    auto left = menu(coarse_terms);
    auto right = menu(coarse_terms + 2 * list_terms);
    std::cout << prime << "^6 repair above exponent " << coarse_exponent << " uses offsets "
              << coarse_terms << " through " << coarse_terms + 4 * list_terms - 1
              << "; inner menu lengths " << left.size() << " and " << right.size() << '\n';
    check_digit_coverage(prime, 6, std::move(left), std::move(right),
                         power(prime, coarse_exponent - 2), power(prime, 6 - coarse_exponent));
}

void check_prime(Word prime, std::span<const unsigned> anchors,
                 std::span<const unsigned> ordinary_counts,
                 std::span<const unsigned> initial_counts,
                 std::size_t fifth_terms, std::size_t sixth_terms,
                 bool reuse_fifth) {
    const auto ordinary = block_weights(prime, 0, prime);
    if (ordinary != block_weights(prime, prime, prime)) {
        throw std::runtime_error("ordinary layer transfer failed");
    }
    auto residues = ordinary;
    std::sort(residues.begin(), residues.end());
    const auto distinct = std::unique(residues.begin(), residues.end()) - residues.begin();
    std::vector<Word> selected;
    std::vector<bool> used(prime);
    for (unsigned j : anchors) {
        if (j < 2 || j >= prime || used[j]) {
            throw std::runtime_error("bad ordinary anchor offset");
        }
        used[j] = true;
        selected.push_back(ordinary[j]);
    }
    if (first_complete(selected, prime) != anchors.size() ||
        anchors.size() != static_cast<std::size_t>(std::bit_width(prime - 1))) {
        throw std::runtime_error("minimal anchor check failed");
    }
    std::cout << prime << " ordinary layer has " << distinct
              << " distinct residues and a " << anchors.size() << "-site anchor:";
    for (unsigned j : anchors) {
        std::cout << ' ' << j;
    }
    std::cout << '\n';

    Word supported_valuation = 0;
    std::size_t count = 0;
    for (std::size_t k = 1; k <= ordinary_counts.size(); ++k) {
        const Word modulus = power(prime, k);
        const auto at_zero = block_weights(prime, 0, modulus);
        count = first_complete(at_zero, modulus);
        if (count != ordinary_counts[k - 1]) {
            throw std::runtime_error("unexpected formal-block prefix count");
        }
        std::cout << prime << '^' << k << " formal cover through offset " << count - 1;
        if (k <= initial_counts.size()) {
            const auto first_boundary = block_weights(prime, prime, modulus);
            const auto initial_count = first_complete(std::span(first_boundary).subspan(2), modulus);
            if (initial_count != initial_counts[k - 1]) {
                throw std::runtime_error("unexpected initial-block prefix count");
            }
            std::cout << ", initial cover on offsets 2 through " << initial_count + 1;
        }
        std::cout << '\n';
        supported_valuation += modulus;
    }
    check_fifth_digit(prime, count, fifth_terms);
    supported_valuation += power(prime, 5);
    // At 257 the sixth-digit repair excludes every site used at depth five.
    // At 101 the two-digit repair builds the sixth-depth cover from depth four.
    const auto sixth_start = reuse_fifth ? count + 2 * fifth_terms : count;
    check_sixth_digit(prime, sixth_start, sixth_terms, reuse_fifth ? 5 : 4);
    supported_valuation += power(prime, 6);
    std::cout << prime << " induced precision " << supported_valuation << '\n';
}

} // namespace

int main() {
    constexpr std::array anchor101{6U, 7U, 27U, 33U, 55U, 59U, 63U};
    constexpr std::array ordinary101{10U, 17U, 24U, 31U};
    constexpr std::array initial101{10U, 17U, 24U, 31U};
    constexpr std::array anchor257{4U, 9U, 43U, 115U, 143U, 165U, 199U, 211U, 234U};
    constexpr std::array ordinary257{11U, 20U, 29U, 37U};
    constexpr std::array initial257{10U, 20U, 29U};
    check_prime(101, anchor101, ordinary101, initial101, 19, 15, false);
    check_prime(257, anchor257, ordinary257, initial257, 22, 17, true);
}
