#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Word = std::uint64_t;
using Wide = unsigned __int128;
constexpr unsigned p = 41;
constexpr unsigned width = 13 * p;
constexpr unsigned free_count = 363;
constexpr unsigned mask_bytes = (free_count + 7) / 8;
constexpr std::array<unsigned, 6> anchor_offsets{0, 2, 3, 4, 5, 10};
constexpr auto powers = [] {
    std::array<Wide, 13> a{1};
    for (unsigned j = 1; j < a.size(); ++j) a[j] = a[j - 1] * p;
    return a;
}();
constexpr unsigned palette_size = powers[2];
constexpr unsigned fibre_size = powers[4];
constexpr Word radix = powers[8];

// Three radix-p^8 digits retain exactly the requested 24 factorial digits.
struct Weight {
    std::array<Word, 3> digit{};

    void add(const Weight& term) {
        Word carry = 0;
        for (unsigned j = 0; j < digit.size(); ++j) {
            const Word sum = digit[j] + term.digit[j] + carry;
            carry = sum >= radix;
            digit[j] = sum - carry * radix;
        }
    }

    void multiply(Wide factor) {
        Wide carry = 0;
        for (Word& part : digit) {
            const Wide value = part * factor + carry;
            part = value % radix;
            carry = value / radix;
        }
    }
};

using Weights = std::array<Weight, width>;

Weights literal_weights() {
    Weights weights{};
    weights[0].digit[0] = 1;
    for (unsigned j = 1; j < width; ++j) {
        weights[j] = weights[j - 1];
        weights[j].multiply(powers[12] - width + j);
    }
    return weights;
}

unsigned read_hex(char c) {
    if ('0' <= c && c <= '9') return c - '0';
    if ('a' <= c && c <= 'f') return c - 'a' + 10;
    throw std::runtime_error("invalid palette hex digit");
}

std::vector<unsigned> verify_palette(const Weights& weights, const std::string& path) {
    std::array<bool, width> reserved{};
    for (unsigned layer = 0; layer < 12; ++layer) {
        for (unsigned site : anchor_offsets) reserved[layer * p + site] = true;
    }
    for (unsigned j = 12 * p; j < width; ++j) reserved[j] = true;

    // The supplied active palette is the second portfolio in the existing file.
    std::ifstream input(path);
    std::string line;
    std::array<bool, palette_size> shifts{};
    std::array<bool, width> footprint{};
    for (unsigned row = 0; row < p + palette_size; ++row) {
        if (!(input >> line) || line.size() != 21) throw std::runtime_error("invalid palette row");
        if (row < p) continue;
        Weight sum;
        for (unsigned j = 0; j < line.size(); ++j) {
            unsigned bits = read_hex(line[line.size() - 1 - j]);
            while (bits != 0) {
                const unsigned k = 4 * j + std::countr_zero(bits);
                const unsigned site = 10 * p + k;
                if (k >= 2 * p || reserved[site]) throw std::runtime_error("palette enters anchor sites");
                footprint[site] = true;
                sum.add(weights[site]);
                bits &= bits - 1;
            }
        }
        if (sum.digit[0] != 0 || sum.digit[1] != 0 || sum.digit[2] % palette_size != 0)
            throw std::runtime_error("palette changes one of the first 18 digits");
        shifts[(sum.digit[2] / palette_size) % palette_size] = true;
    }
    if (std::count(footprint.begin(), footprint.end(), true) != 57 ||
        !std::all_of(shifts.begin(), shifts.end(), [](bool covered) { return covered; }))
        throw std::runtime_error("invalid permanent correction palette");

    std::vector<unsigned> available;
    for (unsigned j = 0; j < width; ++j)
        if (!reserved[j] && !footprint[j]) available.push_back(j);
    if (available.size() != free_count) throw std::runtime_error("unexpected free site complement");
    return available;
}

void verify_ordinary_anchors(const Weights& weights) {
    for (unsigned layer = 0; layer < 12; ++layer) {
        std::array<bool, p> support{};
        support[0] = true;
        for (unsigned offset : anchor_offsets) {
            const auto digits = weights[layer * p + offset].digit;
            const Wide value = digits[0] + Wide(digits[1]) * radix;
            if (value % powers[layer] != 0) throw std::runtime_error("incorrect ordinary valuation");
            const unsigned residue = (value / powers[layer]) % p;
            const auto previous = support;
            for (unsigned j = 0; j < p; ++j)
                if (previous[j]) support[(j + residue) % p] = true;
        }
        if (!std::all_of(support.begin(), support.end(), [](bool covered) { return covered; }))
            throw std::runtime_error("incomplete ordinary anchor");
    }
}

void verify_primary(const Weights& weights, const std::vector<unsigned>& available) {
    std::vector<unsigned char> reached(fibre_size);
    std::array<unsigned char, mask_bytes> mask{};
    std::array<Weight, mask_bytes * 8> selectable{};
    for (unsigned i = 0; i < available.size(); ++i) selectable[i] = weights[available[i]];
    unsigned seen = 0;
    while (std::cin.read(reinterpret_cast<char*>(mask.data()), mask.size())) {
        if ((mask.back() >> (free_count % 8)) != 0) throw std::runtime_error("mask leaves the free sites");
        Weight sum;
        for (unsigned j = 0; j < mask.size(); ++j) {
            unsigned bits = mask[j];
            while (bits != 0) {
                sum.add(selectable[8 * j + std::countr_zero(bits)]);
                bits &= bits - 1;
            }
        }
        if (sum.digit[0] != 0 || sum.digit[1] != 0 || sum.digit[2] % fibre_size != 0)
            throw std::runtime_error("mask leaves the fixed class modulo 41^20");
        const unsigned residue = sum.digit[2] / fibre_size;
        if (reached[residue]) throw std::runtime_error("duplicate verified fibre residue");
        reached[residue] = 1;
        ++seen;
    }
    if (!std::cin.eof() || std::cin.gcount() != 0 || seen != fibre_size)
        throw std::runtime_error("incomplete fibre or malformed witness stream");
    std::cout << "Verified all " << seen << " normalized residues in one 41^20 class "
              << "disjoint from the permanent 57-site palette and the anchors.\n";
}
}

int main(int argc, char** argv) {
    try {
        if (argc != 2) throw std::runtime_error("pass the reusable palette file and pipe the witnesses");
        std::ios::sync_with_stdio(false);
        const auto weights = literal_weights();
        const auto available = verify_palette(weights, argv[1]);
        verify_ordinary_anchors(weights);
        verify_primary(weights, available);
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
