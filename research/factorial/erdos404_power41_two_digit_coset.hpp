#pragma once

#include <bit>
#include <cstdint>
#include <vector>
#include <array>

namespace erdos404_two_digit_coset {
using Word = std::uint64_t;
constexpr unsigned p = 41;
constexpr unsigned p2 = p * p;
constexpr unsigned bucket_count = p2;
constexpr unsigned words_per_bucket = (p2 * p2 + 63) / 64;
constexpr Word full_digit_set = (Word(1) << p) - 1;
constexpr unsigned sparse_limit = 64;

struct CosetSupport {
    std::vector<Word> pairs = std::vector<Word>(Word(bucket_count) * words_per_bucket);
    std::array<unsigned, bucket_count> pending{};
    std::array<std::vector<unsigned>, bucket_count> sparse{};
    std::array<bool, bucket_count> has_points{};
    unsigned complete = 0;
    Word missing_count = Word(bucket_count) * p2 * p2;

    CosetSupport() {
        pending.fill(p2 * p2);
    }

    // The mask gives residue + p^2 * t * slope modulo p^4.
    bool add(unsigned residue, unsigned slope) {
        const unsigned prefix = residue % p2;
        const unsigned intercept = residue / p2;
        if (pending[prefix] == 0) return false;
        if (!sparse[prefix].empty()) {
            auto& points = sparse[prefix];
            bool added = false;
            for (std::size_t k = 0; k < points.size();) {
                const unsigned t = points[k] / p2;
                const unsigned x = points[k] % p2;
                if ((intercept + t * slope) % p2 == x) {
                    points[k] = points.back();
                    points.pop_back();
                    --pending[prefix];
                    added = true;
                } else ++k;
            }
            return added;
        }
        const unsigned id = intercept * p2 + slope;
        auto& dst = pairs[Word(prefix) * words_per_bucket + id / 64];
        const Word bit = Word(1) << (id % 64);
        const bool changed = (dst & bit) == 0;
        dst |= bit;
        has_points[prefix] = true;
        return changed;
    }

    void examine() {
        Word missing = 0;
        unsigned done = 0;
#ifdef _OPENMP
#pragma omp parallel for reduction(+:missing,done)
#endif
        for (unsigned prefix = 0; prefix < bucket_count; ++prefix) {
            if (has_points[prefix] && pending[prefix] != 0 && sparse[prefix].empty()) examine_bucket(prefix);
            missing += pending[prefix];
            done += pending[prefix] == 0;
        }
        missing_count = missing;
        complete = done;
    }

    // For a fresh bucket, the caller may also accumulate exact hole counts by
    // the parameter t = t0 + p*t1.
    void examine_bucket(unsigned prefix, Word* parameter_holes = nullptr) {
        // For each initial parameter digit and intercept digit, store
        // the possible high digits separately for each high-parameter slope.
        std::array<Word, p * p * p> zeros{};
        const Word* input = &pairs[Word(prefix) * words_per_bucket];
        for (unsigned w = 0; w < words_per_bucket; ++w) {
            Word bits = input[w];
            while (bits != 0) {
                const unsigned id = 64 * w + std::countr_zero(bits);
                unsigned x = id / p2;
                const unsigned slope = id % p2;
                const unsigned s0 = slope % p;
                for (unsigned t0 = 0; t0 < p; ++t0) {
                    zeros[(t0 * p + x % p) * p + s0] |= Word(1) << (x / p);
                    x += slope;
                    if (x >= p2) x -= p2;
                }
                bits &= bits - 1;
            }
        }
        // In the row for (t0,x0), a line with intercept digit x1 and
        // slope s0 supplies x1 + t1*s0 at the second parameter digit.
        std::array<unsigned, sparse_limit> first{};
        unsigned count = 0;
        for (unsigned t0 = 0; t0 < p; ++t0) {
            for (unsigned x0 = 0; x0 < p; ++x0) {
                const auto* row = &zeros[(t0 * p + x0) * p];
                for (unsigned t1 = 0; t1 < p; ++t1) {
                    Word support = 0;
                    unsigned shift = 0;
                    for (unsigned s0 = 0; s0 < p; ++s0) {
                        const Word bits = row[s0];
                        support |= ((bits << shift) | (bits >> (p - shift))) & full_digit_set;
                        if (support == full_digit_set) break;
                        shift += t1;
                        if (shift >= p) shift -= p;
                    }
                    Word absent = full_digit_set ^ support;
                    if (parameter_holes) {
                        parameter_holes[t0 + p * t1] += std::popcount(absent);
                    }
                    if (count < sparse_limit) {
                        while (absent != 0 && count < sparse_limit) {
                            const unsigned x1 = std::countr_zero(absent);
                            first[count++] = (t0 + p * t1) * p2 + x0 + p * x1;
                            absent &= absent - 1;
                        }
                    }
                    count += std::popcount(absent);
                }
            }
        }
        pending[prefix] = count;
        if (count != 0 && count <= sparse_limit) {
            sparse[prefix].assign(first.begin(), first.begin() + count);
        }
    }

    Word missing() const {
        return missing_count;
    }
};
}
