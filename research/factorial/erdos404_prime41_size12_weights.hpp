#pragma once

#include <array>
#include <cstdint>
#include <stdexcept>

using Wide = unsigned __int128;
using Word = std::uint64_t;
constexpr unsigned p = 41;
constexpr unsigned width = 13 * p;
constexpr unsigned prefix = 5 * p;
constexpr unsigned lower = p * p;
constexpr unsigned upper = p * p * p * p;
constexpr Word upper_order = Word(lower) * upper;
constexpr unsigned word_count = (upper + 63) / 64;
constexpr unsigned cyclic_word_count = 2 * word_count + 1;
constexpr Word final_word_mask = (Word(1) << (upper % 64)) - 1;
constexpr std::array<unsigned, 6> anchor_offsets{0, 2, 3, 4, 5, 10};
constexpr auto powers = [] {
    std::array<Wide, 19> values{1};
    for (unsigned j = 1; j < values.size(); ++j) {
        values[j] = p * values[j - 1];
    }
    return values;
}();
constexpr Wide low_cutoff = powers[18];

// Store residues modulo p^24 in two parts with radix p^18.
struct Residue {
    Wide low = 0;
    Word high = 0;

    Residue operator+(const Residue& other) const {
        const Wide sum = low + other.low;
        const bool carry = sum >= low_cutoff;
        const Word digit = high + other.high + carry;
        return {sum - low_cutoff * carry, digit - upper_order * (digit >= upper_order)};
    }
};

inline Residue multiply(Residue residue, Wide factor) {
    Residue result;
    while (factor != 0) {
        if ((factor & 1) != 0) {
            result = result + residue;
        }
        factor >>= 1;
        residue = residue + residue;
    }
    return result;
}

using Weights = std::array<Residue, width>;

inline Weights factorial_weights() {
    const Wide boundary = powers[12];
    Weights result{};
    result[0].low = 1;
    for (unsigned j = 1; j < width; ++j) {
        result[j] = multiply(result[j - 1], boundary - width + j);
    }
    return result;
}

inline void verify_ordinary_anchors(const Weights& weights) {
    constexpr Word full = (Word(1) << p) - 1;
    for (unsigned layer = 0; layer < 12; ++layer) {
        Word support = 1;
        for (unsigned offset : anchor_offsets) {
            const Wide weight = weights[layer * p + offset].low;
            if (weight % powers[layer] != 0) {
                throw std::runtime_error("unexpected ordinary anchor valuation");
            }
            const unsigned digit = weight / powers[layer] % p;
            support |= ((support << digit) | (support >> (p - digit))) & full;
        }
        if (support != full) {
            throw std::runtime_error("incomplete ordinary anchor cover");
        }
    }
}

inline unsigned hex_digit(char input) {
    if ('0' <= input && input <= '9') {
        return input - '0';
    }
    if ('a' <= input && input <= 'f') {
        return 10 + input - 'a';
    }
    throw std::runtime_error("invalid hexadecimal mask");
}
