#ifndef ERDOS404_CYCLIC_SUBSET_BITS_HPP
#define ERDOS404_CYCLIC_SUBSET_BITS_HPP

#include <algorithm>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <span>
#include <stdexcept>
#include <vector>

namespace erdos404 {

using Word = std::uint64_t;
using Bits = std::vector<Word>;

inline Word low_bits(unsigned count) {
    return count == 64 ? ~Word{0} : (Word{1} << count) - 1;
}

inline Word cyclic_word(const Bits& support, Word start, Word modulus) {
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

inline std::vector<Word> subset_sums(std::span<const Word> weights, Word modulus) {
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

inline std::size_t first_complete(std::span<const Word> weights, Word modulus) {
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

} // namespace erdos404

#endif
