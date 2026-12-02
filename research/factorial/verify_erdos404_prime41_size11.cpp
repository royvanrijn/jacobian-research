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

using Word = std::uint64_t;
using Wide = unsigned __int128;

constexpr unsigned prime = 41;
constexpr unsigned width = 8 * prime;
constexpr unsigned prefix = 5 * prime;
constexpr unsigned old_width = 2 * prime;
constexpr auto powers = [] {
    std::array<Wide, 19> values{1};
    for (unsigned j = 1; j < values.size(); ++j) {
        values[j] = prime * values[j - 1];
    }
    return values;
}();
constexpr unsigned classes = powers[2];
constexpr unsigned upper_order = powers[5];
constexpr unsigned word_count = (upper_order + 63) / 64;
constexpr Wide modulus = powers[18];
constexpr Wide low_cutoff = powers[13];
constexpr unsigned prefix_masks = 7'269;
constexpr std::array<unsigned, 6> anchor_offsets{0, 2, 3, 4, 5, 10};
using Weights = std::array<Wide, width>;

Wide add(Wide x, Wide y) {
    const Wide sum = x + y;
    return sum >= modulus ? sum - modulus : sum;
}

Weights evaluate_weights(Wide boundary) {
    Weights result{1};
    for (unsigned j = 1; j < width; ++j) {
        const Wide previous = result[j - 1];
        if (boundary == 0) {
            const Wide product = previous * (width - j) % modulus;
            result[j] = product == 0 ? 0 : modulus - product;
        } else {
            // Write the factor in base 2^30. The products and recombination
            // fit in 128 bits since the sample boundary is 41^11.
            constexpr Word low_bits = (Word{1} << 30) - 1;
            const Wide factor = boundary - width + j;
            const Wide high = previous * (factor >> 30) % modulus;
            result[j] = ((high << 30) + previous * (factor & low_bits)) % modulus;
        }
    }
    return result;
}

void verify_anchors(const Weights& weights) {
    constexpr Word full = (Word{1} << prime) - 1;
    for (unsigned layer = 0; layer < width / prime - 1; ++layer) {
        Word support = 1;
        for (unsigned offset : anchor_offsets) {
            const Wide weight = weights[layer * prime + offset];
            if (weight % powers[layer] != 0) {
                throw std::runtime_error("unexpected anchor valuation");
            }
            const unsigned digit = weight / powers[layer] % prime;
            support |= ((support << digit) | (support >> (prime - digit))) & full;
        }
        if (support != full) {
            throw std::runtime_error("incomplete ordinary anchor cover");
        }
    }
}

struct Point {
    unsigned constant;
    unsigned slope;

    unsigned at(unsigned u) const {
        return (constant + Word(u) * slope) % upper_order;
    }
};

unsigned hex_digit(char input) {
    if ('0' <= input && input <= '9') {
        return input - '0';
    }
    if ('a' <= input && input <= 'f') {
        return 10 + input - 'a';
    }
    throw std::runtime_error("invalid hexadecimal mask");
}

std::vector<unsigned> mask_indices(const std::string& line, unsigned span) {
    if (line.size() != (span + 3) / 4) {
        throw std::runtime_error("incorrect mask length");
    }
    std::vector<unsigned> indices;
    for (unsigned j = 0; j < line.size(); ++j) {
        const unsigned digit = hex_digit(line[line.size() - 1 - j]);
        for (unsigned bit = 0; bit < 4; ++bit) {
            if ((digit & (1U << bit)) != 0) {
                const unsigned k = 4 * j + bit;
                if (k >= span) {
                    throw std::runtime_error("mask extends beyond its reservoir");
                }
                indices.push_back(k);
            }
        }
    }
    return indices;
}

std::vector<Point> read_points(std::istream& input, unsigned offset, unsigned span,
                               unsigned count, const Weights& at_zero, const Weights& at_sample) {
    std::vector<Point> points;
    points.reserve(count);
    std::string previous;
    for (std::string line; std::getline(input, line);) {
        if (!(previous < line)) {
            throw std::runtime_error("incorrect mask order");
        }
        previous = line;
        Wide constant = 0;
        Wide sample = 0;
        for (unsigned k : mask_indices(line, span)) {
            const unsigned local = (offset + k) % prime;
            if (std::find(anchor_offsets.begin(), anchor_offsets.end(), local) != anchor_offsets.end()) {
                throw std::runtime_error("mask uses a reserved term");
            }
            constant = add(constant, at_zero[offset + k]);
            sample = add(sample, at_sample[offset + k]);
        }
        const Wide delta = (modulus + sample - constant) % modulus;
        if (constant % low_cutoff != 0 || delta % powers[16] != 0) {
            throw std::runtime_error("mask does not preserve the low residue or stated boundary period");
        }
        points.push_back({unsigned(constant / low_cutoff), unsigned(delta / low_cutoff)});
    }
    if (!input.eof() || points.size() != count) {
        throw std::runtime_error("incomplete mask input");
    }
    return points;
}

constexpr Wide quadratic_modulus = powers[18] * upper_order;
constexpr Wide linear_modulus = powers[12];

struct Jet {
    Wide constant;
    Wide linear;
    unsigned quadratic;

    Jet operator+(const Jet& other) const {
        return {(constant + other.constant) % quadratic_modulus,
                (linear + other.linear) % linear_modulus,
                (quadratic + other.quadratic) % prime};
    }

    Jet operator-(const Jet& other) const {
        return {(quadratic_modulus + constant - other.constant) % quadratic_modulus,
                (linear_modulus + linear - other.linear) % linear_modulus,
                (prime + quadratic - other.quadratic) % prime};
    }
};

Wide multiply_small(Wide value, unsigned factor) {
    Wide result = 0;
    for (; factor != 0; factor >>= 1) {
        if ((factor & 1) != 0) {
            result = (result + value) % quadratic_modulus;
        }
        value = (value + value) % quadratic_modulus;
    }
    return result;
}

std::array<Jet, prefix + 1> outer_jets() {
    std::array<Jet, prefix + 1> jets{{{1, 0, 0}}};
    for (unsigned j = 1; j <= prefix; ++j) {
        const unsigned factor = width + prefix - j;
        const auto [a, b, c] = jets[j - 1];
        jets[j] = {(quadratic_modulus - multiply_small(a, factor)) % quadratic_modulus,
                   (a % linear_modulus + factor * (linear_modulus - b)) % linear_modulus,
                   (unsigned(b % prime) + factor * (prime - c)) % prime};
    }
    return jets;
}

struct OuterSwitch {
    Point projected;
    Point coefficients;
    unsigned quadratic;
};

OuterSwitch read_switch(std::istream& input, std::vector<Point>& middle) {
    std::string selection, positive, negative, extra;
    if (!std::getline(input, selection) || !std::getline(input, positive) ||
        !std::getline(input, negative) || std::getline(input, extra)) {
        throw std::runtime_error("expected a selection mask and two outer masks");
    }
    std::vector<Point> selected;
    for (unsigned i : mask_indices(selection, middle.size())) {
        selected.push_back(middle[i]);
    }
    if (selected.size() != 4'201) {
        throw std::runtime_error("incorrect selected middle mask count");
    }
    middle = std::move(selected);

    const auto jets = outer_jets();
    std::array<bool, prefix> used{};
    const auto sum = [&](const std::string& encoded) {
        Jet value{};
        for (unsigned k : mask_indices(encoded, prefix)) {
            if (used[k]) {
                throw std::runtime_error("outer signed supports overlap");
            }
            used[k] = true;
            value = value + jets[k];
        }
        return value;
    };
    const auto left = sum(positive);
    const auto diff = left - sum(negative);
    if (diff.constant % powers[18] != 0 || diff.linear % powers[7] != 0 || diff.quadratic == 0) {
        throw std::runtime_error("invalid quadratic switch congruence");
    }

    constexpr Word full = (Word{1} << prime) - 1;
    for (unsigned layer = 0; layer < prefix / prime; ++layer) {
        Word support = 1;
        for (unsigned k = layer * prime; k < (layer + 1) * prime; ++k) {
            if (!used[k]) {
                if (jets[k].constant % powers[layer] != 0) {
                    throw std::runtime_error("unexpected outer anchor valuation");
                }
                const unsigned digit = jets[k].constant / powers[layer] % prime;
                support |= ((support << digit) | (support >> (prime - digit))) & full;
            }
        }
        if (support != full) {
            throw std::runtime_error("incomplete outer anchor cover");
        }
    }

    // Transport the outer shift to the 328-term units before projecting.
    // The quadratic term is a multiple of p^4 in the upper group.
    if (jets[prefix].constant % powers[5] != 0) {
        throw std::runtime_error("unexpected valuation of window multiplier");
    }
    const unsigned unit = jets[prefix].constant / powers[5] % classes;
    unsigned inverse = 1;
    while (inverse < classes && unit * inverse % classes != 1) {
        ++inverse;
    }
    if (inverse == classes) {
        throw std::runtime_error("window multiplier is not a unit");
    }
    const Point coefficients{unsigned(diff.constant / powers[18]), unsigned(diff.linear / powers[7])};
    return {{(coefficients.constant % classes) * inverse % classes,
             (coefficients.slope % classes) * inverse % classes}, coefficients, diff.quadratic};
}

struct Offset {
    unsigned word;
    unsigned bit;
};

void union_shifted(Word* target, const Word* data, unsigned length, unsigned phase) {
    if (phase == 0) {
#ifdef _OPENMP
        #pragma omp simd
#endif
        for (unsigned j = 0; j < length; ++j) {
            target[j] |= data[j];
        }
    } else {
#ifdef _OPENMP
        #pragma omp simd
#endif
        for (unsigned j = 0; j < length; ++j) {
            target[j] |= (data[j] >> phase) | (data[j + 1] << (64 - phase));
        }
    }
}

bool complete(const Word* target, unsigned length, bool final_tile) {
    Word full = ~Word{0};
#ifdef _OPENMP
    #pragma omp simd reduction(&:full)
#endif
    for (unsigned j = 0; j < length - final_tile; ++j) {
        full &= target[j];
    }
    constexpr Word final_mask = (Word{1} << (upper_order % 64)) - 1;
    return full == ~Word{0} && (!final_tile || (target[length - 1] & final_mask) == final_mask);
}

struct Coverage {
    bool covered;
    unsigned holes;
};

Coverage covers(unsigned u, const std::vector<Point>& old_points, const std::vector<Point>& new_points,
                const OuterSwitch* outer) {
    // Two copies make each cyclic translate a contiguous read, even when
    // the period is not a multiple of the machine word size.
    std::vector<Word> periodic(2 * word_count + 1);
    for (Point point : old_points) {
        const unsigned value = point.at(u);
        periodic[value / 64] |= Word{1} << (value % 64);
        const unsigned copy = value + upper_order;
        periodic[copy / 64] |= Word{1} << (copy % 64);
    }
    std::vector<unsigned> positions;
    positions.reserve(new_points.size());
    for (Point point : new_points) {
        positions.push_back(upper_order - point.at(u));
    }
    std::sort(positions.begin(), positions.end());
    positions.erase(std::unique(positions.begin(), positions.end()), positions.end());
    std::vector<Offset> shifts;
    shifts.reserve(positions.size());
    for (unsigned position : positions) {
        shifts.push_back({position / 64, position % 64});
    }

    constexpr unsigned tile_size = 2048;
    alignas(64) std::array<Word, tile_size> tile{};
    std::array<bool, classes> hole_projection{};
    unsigned holes = 0;
    for (unsigned start = 0; start < word_count; start += tile_size) {
        const unsigned length = std::min(tile_size, word_count - start);
        const bool final_tile = start + length == word_count;
        std::fill_n(tile.begin(), length, 0);
        unsigned processed = 0;
        for (auto [word, bit] : shifts) {
            union_shifted(tile.data(), periodic.data() + start + word, length, bit);
            if (++processed % 256 == 0 && complete(tile.data(), length, final_tile)) {
                break;
            }
        }
        if (complete(tile.data(), length, final_tile)) {
            continue;
        }
        if (outer == nullptr) {
            return {false, 0};
        }
        for (unsigned j = 0; j < length; ++j) {
            Word missing = ~tile[j];
            if (final_tile && j + 1 == length) {
                missing &= (Word{1} << (upper_order % 64)) - 1;
            }
            while (missing != 0) {
                const unsigned residue = 64 * (start + j) + std::countr_zero(missing);
                hole_projection[residue % classes] = true;
                ++holes;
                missing &= missing - 1;
            }
        }
    }
    if (outer != nullptr) {
        // Fewer than p holes also proves the old support projects onto p^4.
        if (holes >= prime) {
            return {false, holes};
        }
        const unsigned shift = (outer->projected.constant + Word(u) * outer->projected.slope) % classes;
        for (unsigned s = 0; s < classes; ++s) {
            if (hole_projection[s] && hole_projection[(s + shift) % classes]) {
                return {false, holes};
            }
        }
    }
    return {true, holes};
}

int main(int argc, char** argv) {
    try {
        if (argc != 2 && argc != 3) {
            throw std::runtime_error("pass the prefix masks and optional quadratic witness, and pipe the size-nine masks into stdin");
        }
        std::ifstream prefix_input(argv[1]);
        if (!prefix_input) {
            throw std::runtime_error("cannot open the size-eleven prefix mask file");
        }
        const auto at_zero = evaluate_weights(0);
        const auto at_sample = evaluate_weights(powers[11]);
        verify_anchors(at_zero);
        auto new_points = read_points(prefix_input, 0, prefix, prefix_masks, at_zero, at_sample);
        const auto old_points = read_points(std::cin, prefix, old_width, 550'455, at_zero, at_sample);
        OuterSwitch outer{};
        if (argc == 3) {
            std::ifstream switch_input(argv[2]);
            outer = read_switch(switch_input, new_points);
        }
        const OuterSwitch* const extra = argc == 3 ? &outer : nullptr;
        std::array<Coverage, classes> coverage{};
#ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic)
#endif
        for (unsigned u = 0; u < classes; ++u) {
            coverage[u] = covers(u, old_points, new_points, extra);
        }
        unsigned holes = 0, classes_with_holes = 0, max_holes = 0;
        for (unsigned u = 0; u < classes; ++u) {
            if (!coverage[u].covered) {
                throw std::runtime_error("missing upper residue at boundary class " + std::to_string(u));
            }
            const unsigned missing = coverage[u].holes;
            holes += missing;
            classes_with_holes += missing != 0;
            max_holes = std::max(max_holes, missing);
        }
        if (extra != nullptr) {
            std::cout << "The quadratic switch fills " << holes << " holes in " << classes_with_holes
                      << " boundary classes (at most " << max_holes << " per class).\n"
                      << "Outer shift modulo 41^5: " << outer.coefficients.constant << " + "
                      << outer.coefficients.slope << " u + " << outer.quadratic << " * 41^4 u^2.\n";
        }
        std::cout << "Verified " << new_points.size() << " prefix masks and " << old_points.size()
                  << " size-nine masks covering " << Word(classes) * upper_order
                  << " boundary-class/upper-residue pairs"
                  << (extra == nullptr ? ".\n" : " with the outer switch.\n");
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
