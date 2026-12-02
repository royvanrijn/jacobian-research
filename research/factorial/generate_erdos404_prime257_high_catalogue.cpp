#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <iomanip>
#include <iostream>
#include <span>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

namespace {
using Word = std::uint64_t;
using Wide = unsigned __int128;
constexpr Word prime = 257;
constexpr std::size_t begin = 149;

constexpr Wide power(unsigned exponent) {
    Wide value = 1;
    for (unsigned j = 0; j < exponent; ++j) value *= prime;
    return value;
}

std::vector<Wide> weights(Wide modulus) {
    std::vector<Wide> values(prime, 1);
    for (Word j = 1; j < prime; ++j) {
        const Wide magnitude = values[j-1] * (prime-j) % modulus;
        values[j] = magnitude == 0 ? 0 : modulus-magnitude;
    }
    return values;
}

struct Entry {
    Word key, high, mask;
    bool operator<(const Entry& other) const {
        return std::tie(key, high, mask) < std::tie(other.key, other.high, other.mask);
    }
};

Entry entry(Wide value, Word mask, Word low) {
    return {Word(value % low), Word(value / low), mask};
}

std::vector<Entry> leaf(std::span<const Wide> values, Wide modulus, bool negate) {
    const Word low = power(2);
    const Word count = Word{1} << values.size();
    std::vector<Entry> result(count);
    Wide residue = 0;
    Word mask = 0;
    for (Word k = 1; k < count; ++k) {
        const unsigned bit = std::countr_zero(k);
        const Word flag = Word{1} << bit;
        residue += mask & flag ? modulus-values[bit] : values[bit];
        if (residue >= modulus) residue -= modulus;
        mask ^= flag;
        const Wide value = negate && residue ? modulus-residue : residue;
        result[k] = entry(value, mask, low);
    }
    std::sort(result.begin(), result.end());
    return result;
}

template<class Take>
Word join(const std::vector<Entry>& a, const std::vector<Entry>& b,
          Word high_order, Take take) {
    Word seen = 0;
    std::size_t i = 0, j = 0;
    while (i < a.size() && j < b.size()) {
        const auto key = a[i].key;
        const auto other_key = b[j].key;
        if (key < other_key) {
            ++i;
            continue;
        }
        if (key > other_key) {
            ++j;
            continue;
        }
        const auto start_j = j;
        do {
            ++j;
        } while (j < b.size() && b[j].key == key);
        do {
            const Word positive = a[i].high;
            for (std::size_t k = start_j; k < j; ++k) {
                const Word negative = b[k].high;
                const Word difference = positive >= negative ? positive-negative
                                                               : positive+high_order-negative;
                ++seen;
                if (!take(difference, a[i].mask, b[k].mask)) return seen;
            }
            ++i;
        } while (i < a.size() && a[i].key == key);
    }
    return seen;
}

std::vector<Entry> parent(std::span<const Wide> values, Wide modulus,
                          std::size_t bits, std::size_t limit, bool negate) {
    const auto left = leaf(values.first(bits), modulus, false);
    const auto right = leaf(values.last(bits), modulus, true);
    const Word high = modulus / power(2);
    const Word low = power(4);
    std::vector<Entry> result;
    result.reserve(limit);
    join(left, right, high, [&](Word value, Word a, Word b) {
        if (negate && value != 0) value = high-value;
        result.push_back(entry(value, a | (b << bits), low));
        return result.size() < limit;
    });
    std::sort(result.begin(), result.end());
    return result;
}

void generate(unsigned depth, unsigned bits, std::size_t limit) {
    if (depth < 7 || depth > 8 || bits > 27 || bits == 0 || !limit) {
        throw std::invalid_argument("invalid depth, leaf size, or parent limit");
    }
    const auto input = weights(power(depth));
    const auto sites = std::span(input).subspan(begin, 4*bits);
    const auto left = parent(sites.first(2*bits), power(depth), bits, limit, false);
    const auto right = parent(sites.last(2*bits), power(depth), bits, limit, true);
    std::cerr << "Parent menu lengths " << left.size() << " and " << right.size() << '\n';
    const Word high = power(depth-6);
    std::vector<bool> known(high);
    std::vector<std::array<Word,2>> answers(high);
    Word covered = 0;
    const auto matches = join(left, right, high, [&](Word shift, Word a, Word b) {
        if (!known[shift]) {
            known[shift] = true;
            answers[shift] = {a, b};
            ++covered;
        }
        return covered < high;
    });
    std::cerr << "Examined " << matches << " root matches with " << covered << '/' << high
              << " shifts present through offset " << begin+4*bits-1 << '\n';
    if (covered != high) throw std::runtime_error("high support incomplete");
    for (const auto& pair : answers) {
        std::cout << std::hex << (Word(pair[1] >> (64-2*bits)))
                  << std::setfill('0') << std::setw(16) << (pair[0] | (pair[1] << (2*bits))) << '\n';
    }
}
}

int main(int argc, char** argv) {
    try {
        if (argc != 4) throw std::invalid_argument("expected depth, leaf bits and list cap");
        generate(std::stoul(argv[1]), std::stoul(argv[2]), std::stoull(argv[3]));
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
