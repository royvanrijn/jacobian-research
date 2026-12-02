#include "erdos404_power41_two_digit_coset.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Word = std::uint64_t;
using Wide = unsigned __int128;
constexpr unsigned p = 41;
#ifdef ERDOS404_DENSE_FIBRES
constexpr unsigned width = 11 * p;
constexpr unsigned free_count = 293;
constexpr unsigned palette_divisor = 1;
constexpr unsigned required_holes = 1;
constexpr unsigned lower_digits = 18;
#else
constexpr unsigned width = 13 * p;
constexpr unsigned free_count = 363;
constexpr unsigned palette_divisor = p * p;
constexpr unsigned required_holes = 0;
constexpr unsigned lower_digits = 20;
#endif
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
};

using Weights = std::array<Weight, width>;


Weight product(Weight weight, Wide factor, bool negative) {
    std::array<Word, 3> digits{};
    for (Word& part : digits) {
        part = factor % radix;
        factor /= radix;
    }
    Weight result;
    Wide carry = 0;
    for (unsigned j = 0; j < digits.size(); ++j) {
        Wide sum = carry;
        for (unsigned i = 0; i <= j; ++i) sum += Wide(weight.digit[i]) * digits[j - i];
        result.digit[j] = sum % radix;
        carry = sum / radix;
    }
    if (negative) {
        Word borrow = 0;
        for (Word& part : result.digit) {
            const Word value = part + borrow;
            borrow = value != 0;
            part = borrow ? radix - value : 0;
        }
    }
    return result;
}

Weights literal_weights(Word parameter) {
    Weights weights{};
    weights[0].digit[0] = 1;
    for (unsigned j = 1; j < width; ++j) {
        const Wide boundary = powers[12] * parameter;
        weights[j] = parameter
            ? product(weights[j - 1], boundary - width + j, false)
            : product(weights[j - 1], width - j, true);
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
    for (unsigned layer = 0; layer < width / p - 1; ++layer) {
        for (unsigned site : anchor_offsets) reserved[layer * p + site] = true;
    }
    for (unsigned j = width - p; j < width; ++j) reserved[j] = true;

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
                const unsigned site = width - 3 * p + k;
                if (k >= 2 * p || reserved[site]) throw std::runtime_error("palette enters anchor sites");
                footprint[site] = true;
                sum.add(weights[site]);
                bits &= bits - 1;
            }
        }
        if (sum.digit[0] != 0 || sum.digit[1] != 0 || sum.digit[2] % palette_divisor != 0)
            throw std::runtime_error("palette changes an anchor digit");
        shifts[(sum.digit[2] / palette_divisor) % palette_size] = true;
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
    for (unsigned layer = 0; layer < width / p - 1; ++layer) {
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

constexpr unsigned ordinary_layers = width / p - 1;
constexpr Wide dense_low_cut = Wide(radix) * radix * palette_size;
constexpr Wide dense_full_cut = dense_low_cut * fibre_size;

Wide dense_residue(const Weight& weight) {
    constexpr Word upper_modulus = Word(fibre_size) * palette_size;
    return weight.digit[0] + Wide(weight.digit[1]) * radix
        + Wide(weight.digit[2] % upper_modulus) * radix * radix;
}

void check_layer_deletions(std::array<std::vector<Wide>, ordinary_layers>& omitted,
                           unsigned selected_count) {
    constexpr std::array<unsigned, 10> expected_max{712, 511, 511, 382, 436, 9, 9, 7, 22600, 44766};
    constexpr std::array<Word, 10> expected_low_energy{
        371936542, 350470512, 350902372, 347327948, 353713536,
        4240674, 3865516, 3798562, 62388124724, 124767859042,
    };
    if (omitted.size() != expected_max.size()) throw std::runtime_error("layer deletion requires the dense layout");
    for (unsigned layer = 0; layer < expected_max.size(); ++layer) {
        auto& row = omitted[layer];
        std::sort(row.begin(), row.end());
        Word low_energy = 0;
        Word full_energy = 0;
        unsigned largest = 0;
        for (std::size_t next = 0; next < row.size();) {
            const Wide lower = row[next] / fibre_size;
            const std::size_t first = next;
            unsigned support = 0;
            while (next < row.size() && row[next] / fibre_size == lower) {
                const Wide value = row[next];
                const std::size_t start = next++;
                while (next < row.size() && row[next] == value) ++next;
                const Word count = next - start;
                full_energy += count * count;
                ++support;
            }
            const Word count = next - first;
            low_energy += count * count;
            largest = std::max(largest, support);
        }
        if (largest != expected_max[layer] || low_energy != expected_low_energy[layer] ||
            full_energy != selected_count) throw std::runtime_error("unexpected layer-deletion profile");
        std::cout << "Omit layer " << layer << ", maximum fibre " << largest
                  << ", inverse ratio " << low_energy << '/' << full_energy << '\n';
    }
}


using Derivatives = std::array<unsigned, width>;
constexpr unsigned bucket_count = p * p * p;
constexpr Word complete_digit_set = (Word(1) << p) - 1;

Derivatives slopes_at_zero(unsigned modulus) {
    Derivatives derivatives{};
    unsigned constant = 1;
    for (unsigned i = 1; i < width; ++i) {
        const unsigned factor = (modulus - (width - i) % modulus) % modulus;
        derivatives[i] = (factor * derivatives[i - 1] + constant) % modulus;
        constant = (factor * constant) % modulus;
    }
    return derivatives;
}

void verify_primary(const Weights& weights, const std::vector<unsigned>& available,
                    bool ablate, bool coset_mode, bool wide_mode) {
    std::vector<unsigned char> reached(fibre_size);
    std::array<unsigned char, mask_bytes> mask{};
    std::array<Weight, mask_bytes * 8> selectable{};
    for (unsigned i = 0; i < available.size(); ++i) selectable[i] = weights[available[i]];
    std::array<std::vector<Wide>, ordinary_layers> omitted{};
    if (ablate) for (auto& row : omitted) row.reserve(fibre_size - required_holes);
    std::vector<std::array<Word, p>> coset(coset_mode ? bucket_count : 0);
    std::array<unsigned, mask_bytes * 8> selectable_slopes{};
    if (coset_mode || wide_mode) {
        const auto slopes = slopes_at_zero(wide_mode ? p * p : p);
        for (unsigned i = 0; i < available.size(); ++i) selectable_slopes[i] = slopes[available[i]];
    }
    using TwoDigitCoset = erdos404_two_digit_coset::CosetSupport;
    const auto two_digit = wide_mode ? std::make_unique<TwoDigitCoset>() : nullptr;
    struct ByteValue {
        Weight sum{};
        unsigned slope = 0;
    };
    std::vector<std::array<ByteValue, 256>> bytes;
    if (wide_mode) {
        bytes.resize(mask_bytes);
        for (unsigned byte = 0; byte < mask_bytes; ++byte) {
            for (unsigned code = 1; code < 256; ++code) {
                const unsigned i = 8 * byte + std::countr_zero(code);
                auto result = bytes[byte][code & (code - 1)];
                result.sum.add(selectable[i]);
                result.slope += selectable_slopes[i];
                bytes[byte][code] = result;
            }
        }
    }
    unsigned seen = 0;
    while (std::cin.read(reinterpret_cast<char*>(mask.data()), mask.size())) {
        if ((mask.back() >> (free_count % 8)) != 0) throw std::runtime_error("mask leaves the free sites");
        Weight sum;
        unsigned slope = 0;
        std::array<Weight, ordinary_layers> by_layer{};
        if (wide_mode) {
            for (unsigned j = 0; j < mask.size(); ++j) {
                const auto& value = bytes[j][mask[j]];
                sum.add(value.sum);
                slope += value.slope;
            }
        } else {
            for (unsigned j = 0; j < mask.size(); ++j) {
                unsigned bits = mask[j];
                while (bits != 0) {
                    const unsigned selected = 8 * j + std::countr_zero(bits);
                    sum.add(selectable[selected]);
                    slope += selectable_slopes[selected];
                    if (ablate) by_layer[available[selected] / p].add(selectable[selected]);
                    bits &= bits - 1;
                }
            }
        }
        if (sum.digit[0] != 0 || sum.digit[1] != 0 || sum.digit[2] % (palette_divisor * palette_size) != 0)
            throw std::runtime_error("mask leaves the fixed lower class");
        const unsigned residue = (sum.digit[2] / (palette_divisor * palette_size)) % fibre_size;
        if (two_digit) {
            two_digit->add(residue, slope % (p * p));
        } else if (coset_mode) {
            auto& bucket = coset[residue % bucket_count];
            const unsigned intercept = residue / bucket_count;
            slope %= p;
            for (unsigned t = 0; t < p; ++t) {
                bucket[t] |= Word(1) << ((intercept + t * slope) % p);
            }
        } else {
            if (reached[residue]) throw std::runtime_error("duplicate verified fibre residue");
            reached[residue] = 1;
        }
        ++seen;
        if (ablate) {
            const Wide total = dense_residue(sum);
            for (unsigned layer = 0; layer < ordinary_layers; ++layer) {
                const Wide remainder = (total + dense_full_cut - dense_residue(by_layer[layer])) % dense_full_cut;
                omitted[layer].push_back((remainder % dense_low_cut) * fibre_size + remainder / dense_low_cut);
            }
        }
    }
    if (!std::cin.eof() || std::cin.gcount() != 0) {
        throw std::runtime_error("incomplete fibre or malformed witness stream");
    }
    if (two_digit) {
        two_digit->examine();
        if (two_digit->missing() != 0)
            throw std::runtime_error("missing " + std::to_string(two_digit->missing()) + " two-digit parameter-target pairs");
        std::cout << "Verified all " << Word(fibre_size) * p * p
                  << " parameter and residue pairs in the two-digit boundary coset from "
                  << seen << " masks.\n";
        return;
    }
    if (coset_mode) {
        for (const auto& bucket : coset)
            for (Word row : bucket)
                if (row != complete_digit_set) throw std::runtime_error("incomplete boundary coset");
        std::cout << "Verified all " << Word(fibre_size) * p
                  << " parameter and residue pairs in the boundary coset from "
                  << seen << " masks.\n";
        return;
    }
    if (seen != fibre_size - required_holes) {
        throw std::runtime_error("incomplete fibre or malformed witness stream");
    }
    std::cout << "Verified " << seen << " normalized residues in one 41^" << lower_digits << " class "
              << "disjoint from the permanent 57-site palette and the anchors.\n";
    if (required_holes == 1) {
        Word classes = 1;
        for (unsigned k = 1; k <= 4; ++k) {
            classes *= p;
            const Word fibre = fibre_size / classes;
            const Word pair_collision_count = classes * fibre * fibre - 2 * fibre + 1;
            std::cout << "A conditional C_" << k << " = " << pair_collision_count
                      << "/" << Word(seen) * seen << "\n";
        }
    }
    if (ablate) check_layer_deletions(omitted, seen);
}
}

int main(int argc, char** argv) {
    try {
        const std::string mode = argc == 4 ? argv[1] : "";
        const bool wide_mode = mode == "--boundary-two-digits";
        const bool coset_mode = mode == "--boundary-coset";
        const bool vary_boundary = wide_mode || coset_mode;
        const bool ablate = required_holes == 1 && argc == 3 && std::string(argv[2]) == "--layers";
        if (argc != 2 && !vary_boundary && !ablate)
            throw std::runtime_error("pass [--boundary-coset u0 | --boundary-two-digits u0] palette [--layers] and pipe the witnesses");
        if (wide_mode && width != 11 * p)
            throw std::runtime_error("two-digit boundary cosets require the 451-term layout");
        Word parameter = 1;
        if (vary_boundary) {
            std::size_t parsed = 0;
            const std::string input(argv[2]);
            if (input.empty() || !std::all_of(input.begin(), input.end(), [](char ch) {
                    return '0' <= ch && ch <= '9';
                })) {
                throw std::runtime_error("invalid boundary parameter");
            }
            parameter = std::stoull(input, &parsed);
            if (parsed != input.size() || parameter >= powers[width / p - (wide_mode ? 3 : 2)]) {
                throw std::runtime_error("boundary representative exceeds the coset modulus");
            }
        }
        std::ios::sync_with_stdio(false);
        const auto weights = literal_weights(parameter);
        const auto available = verify_palette(weights, argv[vary_boundary ? 3 : 1]);
        verify_ordinary_anchors(weights);
        verify_primary(weights, available, ablate, coset_mode, wide_mode);
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
