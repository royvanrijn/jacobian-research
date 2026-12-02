#include "erdos404_prime41_size12_weights.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <iterator>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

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

void extend_old_support(OldSupport& old, const Buckets& later, const Buckets& middle) {
    Word hits = 0;
#ifdef _OPENMP
    #pragma omp parallel for reduction(+:hits)
#endif
    for (unsigned residue = 0; residue < lower; ++residue) {
        Word* support = old.bits.data() + std::size_t(residue) * cyclic_word_count;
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
    old.holes = upper_order - hits;
}

OldSupport build_old_support(const Buckets& later, const Buckets& middle) {
    OldSupport old{std::vector<Word>(std::size_t(lower) * cyclic_word_count), 0};
    extend_old_support(old, later, middle);
    return old;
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

struct FibreProfile {
    Word absent;
    Word underfilled;
    std::array<unsigned char, lower> projection;
};

FibreProfile coarse_fibres(const OldSupport& old) {
    constexpr unsigned coarse_size = upper / p;
    constexpr unsigned coarse_words = (coarse_size + 63) / 64;
    constexpr Word last_mask = (Word(1) << (coarse_size % 64)) - 1;
    std::array<unsigned char, lower> projected{};
    Word absent = 0;
    Word underfilled = 0;
#ifdef _OPENMP
    #pragma omp parallel for reduction(+:absent,underfilled)
#endif
    for (unsigned residue = 0; residue < lower; ++residue) {
        const Word* words = old.bits.data() + std::size_t(residue) * cyclic_word_count;
        std::array<Word, coarse_words> present{};
        std::array<Word, coarse_words> full;
        full.fill(~Word(0));
        // The 41 lifts of a coarse bucket are 41 consecutive slices.
        for (unsigned digit = 0; digit < p; ++digit) {
            const unsigned start = digit * coarse_size;
            const Word* slice = words + start / 64;
            const unsigned phase = start % 64;
            for (unsigned j = 0; j < coarse_words; ++j) {
                const Word bits = phase == 0 ? slice[j]
                    : (slice[j] >> phase) | (slice[j + 1] << (64 - phase));
                present[j] |= bits;
                full[j] &= bits;
            }
        }
        for (unsigned j = 0; j < coarse_words; ++j) {
            const Word valid = j + 1 == coarse_words ? last_mask : ~Word(0);
            const Word incomplete = present[j] & ~full[j] & valid;
            absent += std::popcount(~present[j] & valid);
            underfilled += std::popcount(incomplete);
            projected[residue] |= incomplete != 0;
        }
    }
    return {absent, underfilled, projected};
}

constexpr Word imbalance_scale = Word(1) << 32;

Word minimum_imbalance_floor(const Buckets& later, const Buckets& middle) {
    std::array<Word, lower> imbalance{};
#ifdef _OPENMP
    #pragma omp parallel for
#endif
    for (unsigned residue = 0; residue < lower; ++residue) {
        std::vector<std::uint32_t> counts(upper);
        for (unsigned a = 0; a < lower; ++a) {
            const bool carry = residue < a;
            const auto& complement = later[residue + carry * lower - a];
            for (unsigned x : middle[a]) {
                for (unsigned y : complement) {
                    const unsigned sum = x + y + carry;
                    ++counts[sum - upper * (sum >= upper)];
                }
            }
        }
        constexpr unsigned coarse_size = upper / p;
        Word total = 0;
        for (unsigned x = 0; x < coarse_size; ++x) {
            Word count = 0;
            Word squares = 0;
            for (unsigned digit = 0; digit < p; ++digit) {
                const Word hits = counts[x + digit * coarse_size];
                count += hits;
                squares += hits * hits;
            }
            if (count != 0) {
                const Word square_count = count * count;
                total += Wide(imbalance_scale) * (p * squares - square_count) / square_count;
            }
        }
        imbalance[residue] = total;
    }
    return *std::min_element(imbalance.begin(), imbalance.end());
}

Word calibration_order(Word value) {
    // A fixed bijective mixing of the residue ranks the nested trial pools.
    value += 0x9e3779b97f4a7c15ULL;
    value = (value ^ (value >> 30)) * 0xbf58476d1ce4e5b9ULL;
    value = (value ^ (value >> 27)) * 0x94d049bb133111ebULL;
    return value ^ (value >> 31);
}

void verify_projected_calibration(const std::vector<Word>& outer,
                                  const std::vector<Word>& middle,
                                  const std::vector<Word>& enlarged,
                                  const Buckets& later) {
    if (!std::includes(enlarged.begin(), enlarged.end(), middle.begin(), middle.end())) {
        throw std::runtime_error("enlarged middle pool misses a retained value");
    }
    std::vector<Word> additions;
    std::set_difference(enlarged.begin(), enlarged.end(), middle.begin(), middle.end(),
                        std::back_inserter(additions));
    std::sort(additions.begin(), additions.end(), [](Word a, Word b) {
        return calibration_order(a) < calibration_order(b);
    });

    std::array<bool, lower> projected_outer{};
    for (Word shift : outer) {
        projected_outer[shift % lower] = true;
    }
    const unsigned projected_outer_size = std::count(projected_outer.begin(), projected_outer.end(), true);
    constexpr Word binary_shift = 749'499'367;
    if (projected_outer_size != 37 || outer.front() != 0 ||
        !std::binary_search(outer.begin(), outer.end(), binary_shift)) {
        throw std::runtime_error("missing projected corrections");
    }

    struct Stage { unsigned size; Word holes; Word underfilled; unsigned mod_p; unsigned mod_p2; };
    constexpr std::array<Stage, 8> stages{{
        {7'269, 2'045'853'257, 115'856'201, 41, 1'681},
        {50'000, 14'460'763, 13'614'328, 41, 1'681},
        {100'000, 44'268, 44'260, 41, 1'681}, {140'000, 432, 432, 41, 377},
        {150'000, 126, 126, 39, 122}, {160'000, 45, 45, 26, 45},
        {170'000, 19, 19, 16, 19}, {180'000, 8, 8, 7, 8},
    }};
    if (middle.size() != stages.front().size || enlarged.size() < stages.back().size) {
        throw std::runtime_error("incorrect middle pool size");
    }
    auto old = build_old_support(later, make_buckets(middle));
    unsigned processed = 0;
    for (const auto& [size, expected_holes, expected_underfilled, expected_mod_p, expected_mod_p2] : stages) {
        const unsigned end = size - middle.size();
        if (end != processed) {
            const std::vector<Word> tranche(additions.begin() + processed, additions.begin() + end);
            extend_old_support(old, later, make_buckets(tranche));
            processed = end;
        }
        const auto [absent, underfilled, projection] = coarse_fibres(old);
        std::array<bool, p> mod_p{};
        for (unsigned r = 0; r < lower; ++r) {
            mod_p[r % p] |= projection[r] != 0;
        }
        const unsigned mod_p_size = std::count(mod_p.begin(), mod_p.end(), true);
        const unsigned projected_size = std::count(projection.begin(), projection.end(), 1);
        if (absent != 0 || old.holes != expected_holes || underfilled != expected_underfilled ||
            mod_p_size != expected_mod_p || projected_size != expected_mod_p2) {
            throw std::runtime_error("unexpected hole profile at middle size " + std::to_string(size));
        }
        std::cout << "Middle " << size << ", holes " << old.holes
                  << ", underfilled coarse fibres " << underfilled
                  << ", projected modulo 41: " << mod_p_size << ", modulo 41^2: " << projected_size << '\n';
        if (size == 160'000) {
            for (unsigned r = 0; r < lower; ++r) {
                if (projection[r] && projection[(r + binary_shift % lower) % lower]) {
                    throw std::runtime_error("projected holes meet their binary translate");
                }
            }
            if (count_holes(old, {0, binary_shift}) != 0) {
                throw std::runtime_error("exact binary coverage failed");
            }
            std::cout << "Verified the binary repair using shift " << binary_shift << '\n';
            auto chosen = middle;
            chosen.insert(chosen.end(), additions.begin(), additions.begin() + end);
            const Word smallest = minimum_imbalance_floor(later, make_buckets(chosen));
            if (smallest <= 3'621 * imbalance_scale) {
                throw std::runtime_error("unexpected minimum conditional imbalance");
            }
            std::cout << "All mod-41^2 fibres have a normalized imbalance sum above 3621.\n";
        }
        if (size == 170'000) {
            if (projected_outer_size <= projected_size) {
                throw std::runtime_error("projected outer pool does not exceed the projected hole count");
            }
            std::cout << "Verified the projected size criterion with " << projected_outer_size
                      << " outer residues for " << projected_size << " projected holes.\n";
        }
    }
}

int main(int argc, char** argv) {
    try {
        const bool calibrated = argc == 5 && std::string(argv[1]) == "--projected-calibration";
        if (argc != 3 && !calibrated) {
            throw std::runtime_error("pass outer and middle mask files, optionally with --projected-calibration first and an enlarged middle mask file last, and pipe the size-nine masks into stdin");
        }
        const Weights weights = factorial_weights();
        verify_ordinary_anchors(weights);
        const int offset = calibrated ? 1 : 0;
        std::ifstream outer_file(argv[1 + offset]);
        std::ifstream middle_file(argv[2 + offset]);
        const auto outer = read_values(outer_file, weights, 0, prefix, 37);
        const auto middle = read_values(middle_file, weights, prefix, prefix, 7'269);
        const auto later = make_buckets(read_values(std::cin, weights, 2 * prefix, 2 * p, 550'455));
        if (calibrated) {
            std::ifstream enlarged_file(argv[4]);
            const auto enlarged = read_values(enlarged_file, weights, prefix, prefix, 306'824);
            verify_projected_calibration(outer, middle, enlarged, later);
            return 0;
        }
        const auto old = build_old_support(later, make_buckets(middle));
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
