#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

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

Residue multiply(Residue residue, Wide factor) {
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

Weights factorial_weights() {
    const Wide boundary = powers[12];
    Weights result{};
    result[0].low = 1;
    for (unsigned j = 1; j < width; ++j) {
        result[j] = multiply(result[j - 1], boundary - width + j);
    }
    return result;
}

void verify_ordinary_anchors(const Weights& weights) {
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

unsigned hex_digit(char input) {
    if ('0' <= input && input <= '9') {
        return input - '0';
    }
    if ('a' <= input && input <= 'f') {
        return 10 + input - 'a';
    }
    throw std::runtime_error("invalid hexadecimal mask");
}

std::vector<Word> read_values(std::istream& input, const Weights& weights,
                              unsigned offset, unsigned span, unsigned count) {
    std::vector<Word> values;
    values.reserve(count);
    std::string previous;
    for (std::string line; std::getline(input, line);) {
        if (line.size() != (span + 3) / 4 || !(previous < line)) {
            throw std::runtime_error("incorrect mask length or order");
        }
        previous = line;
        Residue sum;
        for (unsigned j = 0; j < line.size(); ++j) {
            unsigned bits = hex_digit(line[line.size() - 1 - j]);
            while (bits != 0) {
                const unsigned k = 4 * j + std::countr_zero(bits);
                const unsigned index = offset + k;
                if (k >= span || std::find(anchor_offsets.begin(), anchor_offsets.end(), index % p)
                                      != anchor_offsets.end()) {
                    throw std::runtime_error("mask uses a reserved term or leaves its reservoir");
                }
                sum = sum + weights[index];
                bits &= bits - 1;
            }
        }
        if (sum.low != 0) {
            throw std::runtime_error("mask does not preserve the first 18 digits at N=41^12");
        }
        values.push_back(sum.high);
    }
    if (!input.eof() || values.size() != count) {
        throw std::runtime_error("incomplete mask input");
    }
    std::sort(values.begin(), values.end());
    values.erase(std::unique(values.begin(), values.end()), values.end());
    return values;
}

using Buckets = std::array<std::vector<unsigned>, lower>;

Buckets make_buckets(const std::vector<Word>& values) {
    Buckets result;
    for (Word value : values) {
        result[value % lower].push_back(value / lower);
    }
    return result;
}

void set_bit(Word* support, unsigned index) {
    support[index / 64] |= Word(1) << (index % 64);
}

struct OldSupport {
    std::vector<Word> bits;
    Word holes;
};

OldSupport build_old_support(const Buckets& later, const Buckets& middle) {
    std::vector<Word> bits(std::size_t(lower) * cyclic_word_count);
    Word hits = 0;
#ifdef _OPENMP
    #pragma omp parallel for reduction(+:hits)
#endif
    for (unsigned residue = 0; residue < lower; ++residue) {
        Word* support = bits.data() + std::size_t(residue) * cyclic_word_count;
        for (unsigned a = 0; a < lower; ++a) {
            const bool carry = residue < a;
            const auto& complement = later[residue + carry * lower - a];
            for (unsigned x : middle[a]) {
                for (unsigned y : complement) {
                    const unsigned sum = x + y + carry;
                    const unsigned index = sum - upper * (sum >= upper);
                    set_bit(support, index);
                    // A second copy makes each cyclic translate a contiguous read.
                    set_bit(support, index + upper);
                }
            }
        }
        for (unsigned j = 0; j < word_count - 1; ++j) {
            hits += std::popcount(support[j]);
        }
        hits += std::popcount(support[word_count - 1] & final_word_mask);
    }
    return {std::move(bits), upper_order - hits};
}

void union_shifted(Word* target, const Word* source, unsigned length, unsigned phase) {
    if (phase == 0) {
#ifdef _OPENMP
        #pragma omp simd
#endif
        for (unsigned j = 0; j < length; ++j) {
            target[j] |= source[j];
        }
    } else {
#ifdef _OPENMP
        #pragma omp simd
#endif
        for (unsigned j = 0; j < length; ++j) {
            target[j] |= (source[j] >> phase) | (source[j + 1] << (64 - phase));
        }
    }
}

bool complete(const Word* target, unsigned length, bool last) {
    Word full = ~Word(0);
#ifdef _OPENMP
    #pragma omp simd reduction(&:full)
#endif
    for (unsigned j = 0; j < length - last; ++j) {
        full &= target[j];
    }
    return full == ~Word(0) && (!last || (target[length - 1] & final_word_mask) == final_word_mask);
}

Word count_holes(const OldSupport& old, const std::vector<Word>& outer) {
    Word holes = 0;
#ifdef _OPENMP
    #pragma omp parallel for reduction(+:holes)
#endif
    for (unsigned target = 0; target < lower; ++target) {
        constexpr unsigned tile_size = 2048;
        alignas(64) std::array<Word, tile_size> tile{};
        for (unsigned start = 0; start < word_count; start += tile_size) {
            const unsigned length = std::min(tile_size, word_count - start);
            const bool last = start + length == word_count;
            std::fill_n(tile.begin(), length, 0);
            unsigned processed = 0;
            for (Word shift : outer) {
                const unsigned a = shift % lower;
                const bool carry = target < a;
                const unsigned source = target + carry * lower - a;
                const unsigned rotation = upper - (shift / lower + carry);
                const Word* words = old.bits.data() + std::size_t(source) * cyclic_word_count;
                union_shifted(tile.data(), words + start + rotation / 64, length, rotation % 64);
                if (++processed % 16 == 0 && complete(tile.data(), length, last)) {
                    break;
                }
            }
            for (unsigned j = 0; j < length - last; ++j) {
                holes += 64 - std::popcount(tile[j]);
            }
            if (last) {
                holes += (upper % 64) - std::popcount(tile[length - 1] & final_word_mask);
            }
        }
    }
    return holes;
}

int main(int argc, char** argv) {
    try {
        if (argc != 3) {
            throw std::runtime_error("pass the outer and middle mask files and pipe the size-nine masks into stdin");
        }
        std::ifstream outer_file(argv[1]);
        std::ifstream middle_file(argv[2]);
        const Weights weights = factorial_weights();
        verify_ordinary_anchors(weights);
        const auto outer = read_values(outer_file, weights, 0, prefix, 37);
        const auto middle = make_buckets(read_values(middle_file, weights, prefix, prefix, 7'269));
        const auto later = make_buckets(read_values(std::cin, weights, 2 * prefix, 2 * p, 550'455));
        const auto old = build_old_support(later, middle);
        const Word holes = count_holes(old, outer);
        std::cout << "Old holes " << old.holes << ", remaining holes " << holes << '\n';
        if (holes != 0) {
            throw std::runtime_error("missing upper residue at N=41^12");
        }
        std::cout << "Verified " << upper_order << " upper residues with " << outer.size()
                  << " outer shifts and twelve ordinary anchor layers at N=41^12.\n";
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
