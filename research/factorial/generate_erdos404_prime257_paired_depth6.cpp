#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {

using Word = std::uint64_t;
constexpr Word prime = 257;
constexpr Word high = prime * prime;
constexpr Word guard = high * high;
constexpr Word full = guard * high;
constexpr int left_bits = 26;
constexpr int right_bits = 27;
constexpr Word left_mask = (Word{1} << left_bits) - 1;
constexpr Word right_mask = (Word{1} << right_bits) - 1;
using Weights = std::array<Word, prime>;

std::vector<Word> make_sorted_sums(const Weights& weights, int start,
                                   int count, bool negate) {
    std::vector<Word> entries(Word{1} << count);
    for (int bit = 0; bit < count; ++bit) {
        Word weight = weights[start + bit] % guard;
        if (negate && weight != 0) {
            weight = guard - weight;
        }
        const Word limit = Word{1} << bit;
        for (Word i = 0; i < limit; ++i) {
            Word sum = (entries[i] >> count) + weight;
            if (sum >= guard) {
                sum -= guard;
            }
            entries[limit + i] = (sum << count) | (limit + i);
        }
    }
    std::sort(entries.begin(), entries.end());
    return entries;
}

using Tables = std::array<std::array<Word, 512>, 3>;

Tables make_tables(const Weights& weights, int start, int count) {
    Tables tables{};
    for (int chunk = 0; chunk < 3; ++chunk) {
        const int length = std::min(9, count - 9 * chunk);
        for (int bit = 0; bit < length; ++bit) {
            const int limit = 1 << bit;
            for (int j = 0; j < limit; ++j) {
                tables[chunk][limit + j] = tables[chunk][j] +
                    weights[start + 9 * chunk + bit];
            }
        }
    }
    return tables;
}

Word lifted_sum(const Tables& tables, Word mask) {
    return tables[0][mask & 511] + tables[1][(mask >> 9) & 511] +
           tables[2][mask >> 18];
}

void make_menu(const Weights& weights, int start, std::ostream& output) {
    const auto left = make_sorted_sums(weights, start, left_bits, false);
    const auto right = make_sorted_sums(weights, start + left_bits, right_bits, true);
    const auto left_tables = make_tables(weights, start, left_bits);
    const auto right_tables = make_tables(weights, start + left_bits, right_bits);
    std::vector<Word> winners(high, std::numeric_limits<Word>::max());
    Word filled = 0;
    Word pairs = 0;
    std::size_t i = 0;
    std::size_t j = 0;
    while (i < left.size() && j < right.size() && filled < high) {
        const Word left_key = left[i] >> left_bits;
        const Word right_key = right[j] >> right_bits;
        if (left_key < right_key) {
            ++i;
            continue;
        }
        if (left_key > right_key) {
            ++j;
            continue;
        }
        const std::size_t right_start = j;
        while (j < right.size() && (right[j] >> right_bits) == right_key) {
            ++j;
        }
        while (i < left.size() && (left[i] >> left_bits) == left_key) {
            const Word first = left[i] & left_mask;
            const Word sum = lifted_sum(left_tables, first);
            for (std::size_t k = right_start; k < j; ++k) {
                const Word second = right[k] & right_mask;
                const Word value = (sum + lifted_sum(right_tables, second)) % full;
                if (value % guard != 0) {
                    throw std::runtime_error("matched keys have unequal actual lower residues");
                }
                Word& winner = winners[value / guard];
                if (winner == std::numeric_limits<Word>::max()) {
                    winner = first | (second << left_bits);
                    ++filled;
                }
                ++pairs;
            }
            ++i;
        }
    }
    std::cerr << "Offsets " << start << "–" << start + left_bits + right_bits - 1
              << " cover " << filled << " upper residues after " << pairs << " matches.\n";
    if (filled != high) {
        throw std::runtime_error("incomplete paired-anchor menu");
    }
    for (Word mask : winners) {
        output << std::hex << mask << '\n';
    }
}

} // namespace

int main(int argc, char** argv) {
    if (argc != 2) {
        throw std::invalid_argument("expected an output mask path");
    }
    Weights weights{1};
    for (Word j = 1; j < prime; ++j) {
        const Word magnitude = weights[j - 1] * (prime - j) % full;
        weights[j] = magnitude == 0 ? 0 : full - magnitude;
    }
    std::ofstream output(argv[1]);
    if (!output) {
        throw std::runtime_error("cannot open mask output");
    }
    make_menu(weights, 37, output);
    make_menu(weights, 165, output);
    output.close();
    if (!output) {
        throw std::runtime_error("failed to write the mask catalogue");
    }
}
