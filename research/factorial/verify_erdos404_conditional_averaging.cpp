// Emit exact paired-mask counts for verify_erdos404_conditional_averaging.py.
#include <algorithm>
#include <bit>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string_view>
#include <vector>

namespace {
using Word = std::uint64_t;
using Wide = unsigned __int128;

Word power(Word p, unsigned exponent) {
    Word result = 1;
    while (exponent--) result *= p;
    return result;
}

void emit(Wide value) {
    if (value >= 10) emit(value / 10);
    std::cout << char('0' + value % 10);
}

std::vector<unsigned> anchor_offsets(unsigned p) {
    if (p == 41) return {0, 2, 3, 4, 5, 10};
    if (p == 101) return {6, 7, 27, 33, 55, 59, 63};
    if (p == 257) return {4, 9, 43, 115, 143, 165, 199, 211, 234};
    throw std::invalid_argument("unsupported anchor set");
}

void require_anchors(unsigned p, const std::vector<unsigned>& anchors,
                     const std::vector<Word>& weights) {
    std::vector<bool> support(p);
    support[0] = true;
    for (unsigned j : anchors) {
        const auto old = support;
        for (unsigned b = 0; b < p; ++b) {
            if (old[b]) support[(b + weights[j]) % p] = true;
        }
    }
    if (std::count(support.begin(), support.end(), true) != p) {
        throw std::runtime_error("ordinary anchors do not cover the claimed cut");
    }
}

struct Experiment {
    std::string_view name;
    unsigned p, layers, depth, unit, precision, anchor_cut, coarse_digits;
    std::vector<unsigned> sizes;
    unsigned middle_layer = 0;
};

void run(const Experiment& test, bool emit_rows) {
    const auto& [name, p, layers, depth, unit, precision, anchor_cut, coarse_digits, sizes, middle_layer] = test;
    const unsigned width = p * layers;
    const Word modulus = power(p, precision);
    const Word anchor_modulus = power(p, anchor_cut);
    const Word effective_modulus = modulus / anchor_modulus;
    const unsigned coarse = power(p, coarse_digits);
    const Word high = effective_modulus / coarse;
    const Word boundary = depth >= precision ? 0 : power(p, depth) * unit % modulus;

    std::vector<Word> weights(width, 1);
    for (unsigned j = 1; j < width; ++j) {
        const Word multiplier = (modulus + boundary + j - width) % modulus;
        weights[j] = Wide(weights[j - 1]) * multiplier % modulus;
    }
    const auto anchors = anchor_offsets(p);
    require_anchors(p, anchors, weights);
    if (middle_layer) {
        // The middle digit is the last digit of the two-digit coarse label.
        const Word divisor = power(p, anchor_cut + coarse_digits - 1);
        std::vector<Word> middle(p);
        for (unsigned j = 0; j < p; ++j) {
            const Word value = weights[middle_layer * p + j];
            if (value % divisor) throw std::runtime_error("middle anchor is below the projection");
            middle[j] = value / divisor;
        }
        require_anchors(p, anchors, middle);
    }
    std::vector<unsigned> free;
    for (unsigned j = 0; j < width; ++j) {
        if (std::find(anchors.begin(), anchors.end(), j % p) == anchors.end()) {
            free.push_back(j);
        }
    }

    const unsigned groups = sizes.size();
    const unsigned slots = groups * *std::max_element(sizes.begin(), sizes.end());
    if (slots > free.size()) throw std::runtime_error("insufficient sites");
    std::cout << name << ' ' << p << ' ' << coarse << ' ' << high << ' ' << groups << '\n';
    for (unsigned i = 0; i < groups; ++i) {
        std::vector<Word> chosen;
        std::vector<unsigned> per_layer(layers);
        for (unsigned j = 0; j < sizes[i]; ++j) {
            const unsigned slot = groups * j + i;
            // Keep the original one-layer slot numbering. In wider windows,
            // spread the same numbered slots across all ordinary layers.
            const unsigned index = layers == 1 ? slot : slot * (free.size() - 1) / (slots - 1);
            const unsigned site = free[index];
            chosen.push_back(weights[site]);
            ++per_layer[site / p];
        }

        // Seed the selected anchor class by Gray enumeration. Sites divisible
        // by the anchor modulus can then be added by a cyclic shift on the
        // smaller quotient, without enumerating their masks individually.
        std::vector<Word> seed, tail;
        for (Word weight : chosen) {
            if (anchor_cut && weight % anchor_modulus == 0) {
                tail.push_back(weight / anchor_modulus);
            } else {
                seed.push_back(weight);
            }
        }
        const Word seed_masks = Word(1) << seed.size();
        if (seed_masks > UINT32_MAX) throw std::runtime_error("seed count exceeds word budget");
        std::vector<std::uint32_t> multiplicity(effective_modulus);
        Word residue = 0;
        for (Word index = 0; index < seed_masks; ++index) {
            if (index != 0) {
                const Word shift = seed[std::countr_zero(index)];
                const Word gray = index ^ (index >> 1);
                const bool added = gray & (index & -index);
                residue += added ? shift : modulus - shift;
                if (residue >= modulus) residue -= modulus;
            }
            if (residue % anchor_modulus == 0) ++multiplicity[residue / anchor_modulus];
        }
        if (!tail.empty()) {
            const Word largest = *std::max_element(multiplicity.begin(), multiplicity.end());
            if ((largest << tail.size()) > UINT32_MAX) {
                throw std::runtime_error("full count exceeds word budget");
            }
            std::vector<std::uint32_t> merged(effective_modulus);
            for (Word shift : tail) {
                for (Word x = 0; x < shift; ++x) {
                    merged[x] = multiplicity[x] + multiplicity[x + effective_modulus - shift];
                }
                for (Word x = shift; x < effective_modulus; ++x) {
                    merged[x] = multiplicity[x] + multiplicity[x - shift];
                }
                multiplicity.swap(merged);
            }
        }
        if (emit_rows) {
            static_assert(std::endian::native == std::endian::little);
            std::cout.write(reinterpret_cast<const char*>(multiplicity.data()),
                            std::streamsize(multiplicity.size() * sizeof(std::uint32_t)));
            continue;
        }
        std::vector<Word> coarse_count(coarse);
        std::vector<Wide> fine_energy(coarse);
        std::vector<unsigned> fibre_size(coarse);
        Word retained = 0;
        for (Word x = 0; x < effective_modulus; ++x) {
            const Word count = multiplicity[x];
            if (count == 0) continue;
            const unsigned b = x % coarse;
            coarse_count[b] += count;
            fine_energy[b] += Wide(count) * count;
            ++fibre_size[b];
            retained += count;
        }
        if (anchor_cut == 0 && retained != seed_masks) {
            throw std::runtime_error("lost masks in the full enumeration");
        }
        for (unsigned count : per_layer) std::cout << count << ' ';
        std::cout << retained << '\n';
        for (unsigned b = 0; b < coarse; ++b) {
            const Wide square = Wide(coarse_count[b]) * coarse_count[b];
            const Wide scaled = high * fine_energy[b];
            if (scaled < square) throw std::runtime_error("invalid collision count");
            emit(square);
            std::cout << ' ';
            emit(scaled - square);
            std::cout << ' ' << fibre_size[b] << '\n';
        }
    }
}
}  // namespace

int main(int argc, char** argv) {
    const std::vector<Experiment> tests = {
        {"101-one",          101, 1, 3, 1, 3, 0, 1, {19, 19, 19, 19}},
        {"101-short",        101, 1, 3, 1, 3, 0, 1, {18, 18, 19, 19}},
        {"257-one",          257, 1, 3, 1, 3, 0, 1, std::vector<unsigned>(10, 21)},
        {"257-short",        257, 1, 3, 1, 3, 0, 1, {20, 21, 21, 21, 21, 21, 21, 21, 21, 21}},
        {"101-two",          101, 2, 3, 1, 4, 0, 2, std::vector<unsigned>(4, 26)},
        {"41-three",         41,  3, 3, 2, 4, 0, 2, std::vector<unsigned>(4, 23)},
        {"41-three-fine",    41,  3, 3, 2, 5, 0, 2, std::vector<unsigned>(4, 26)},
        {"257-two",          257, 2, 9, 1, 3, 0, 1, std::vector<unsigned>(10, 21)},
        {"257-two-sparse",   257, 2, 9, 1, 4, 1, 1, std::vector<unsigned>(10, 23)},
        {"257-two-20",       257, 2, 9, 1, 4, 1, 1, std::vector<unsigned>(10, 20)},
        {"257-two-anchor",   257, 2, 9, 1, 4, 1, 1, std::vector<unsigned>(10, 30)},
        {"257-two-coarse",   257, 2, 9, 1, 4, 1, 2, std::vector<unsigned>(10, 30)},
        {"257-two-sixteen",  257, 2, 9, 1, 4, 1, 1, std::vector<unsigned>(16, 30)},
        {"41-middle-r2",      41, 3, 2, 1, 4, 0, 2, std::vector<unsigned>(4, 25), 1},
        {"41-middle-r3",      41, 3, 3, 2, 5, 0, 2, std::vector<unsigned>(4, 26), 1},
        {"41-middle-r3-short",41, 3, 3, 2, 5, 0, 2, std::vector<unsigned>(4, 25), 1},
        {"257-middle-r2",    257, 2, 2, 1, 3, 0, 2, std::vector<unsigned>(10, 25), 1},
        {"257-middle-three", 257, 3, 2, 2, 4, 1, 2, std::vector<unsigned>(10, 30), 2},
    };
    const bool emit_rows = argc == 3 && std::string_view(argv[2]) == "--rows";
    if (argc != 2 && !emit_rows) throw std::invalid_argument("give one experiment name [--rows]");
    for (const auto& test : tests) {
        if (test.name == argv[1]) {
            run(test, emit_rows);
            return 0;
        }
    }
    throw std::invalid_argument("unknown experiment");
}
