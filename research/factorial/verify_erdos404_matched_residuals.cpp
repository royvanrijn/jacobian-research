#include <algorithm>
#include <charconv>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace {

using Word = std::uint64_t;
using Wide = unsigned __int128;
constexpr Word absent = std::numeric_limits<Word>::max();

Word power(Word base, unsigned exponent) {
    Word result = 1;
    for (unsigned j = 0; j < exponent; ++j) {
        result *= base;
    }
    return result;
}

Word multiply(Word a, Word b, Word modulus) {
    return static_cast<Word>(Wide(a) * b % modulus);
}

Word inverse_unit(Word a, Word p, Word modulus) {
    Word exponent = modulus - modulus / p - 1;
    Word result = 1;
    for (; exponent != 0; exponent >>= 1) {
        if (exponent & 1) {
            result = multiply(result, a, modulus);
        }
        a = multiply(a, a, modulus);
    }
    return result;
}

std::vector<Word> weights(unsigned first, unsigned width, Word boundary, Word modulus) {
    std::vector<Word> values(first, 1);
    for (unsigned j = 1; j < first; ++j) {
        const Word factor = (boundary + modulus - width % modulus + j) % modulus;
        values[j] = multiply(values[j - 1], factor, modulus);
    }
    return values;
}

struct Witnesses {
    std::vector<unsigned> digit;
    unsigned sites;
};

Witnesses coarse_witnesses(const std::vector<Word>& values, Word coarse, Word full,
                           unsigned bank, unsigned banks) {
    std::vector<Word> witness(coarse, absent);
    std::vector<unsigned> labels{0};
    labels.reserve(coarse);
    witness[0] = 0;
    unsigned used = 0;
    for (unsigned j = bank; labels.size() < coarse && j < values.size(); j += banks) {
        ++used;
        const Word weight = values[j], low = weight % coarse;
        const auto count = labels.size();
        for (std::size_t k = 0; k < count; ++k) {
            const unsigned start = labels[k];
            const Word sum = start + low;
            const unsigned end = sum - (sum >= coarse) * coarse;
            if (witness[end] == absent) {
                const Word sum_full = witness[start] + weight;
                witness[end] = sum_full - (sum_full >= full) * full;
                labels.push_back(end);
            }
        }
    }
    if (labels.size() != coarse) {
        return {{}, used};
    }
    Witnesses result{{}, used};
    result.digit.reserve(coarse);
    for (Word value : witness) {
        result.digit.push_back(value / coarse);
    }
    return result;
}

std::vector<unsigned> anchors(unsigned p) {
    if (p == 101) {
        return {6, 7, 27, 33, 55, 59, 63};
    }
    if (p == 257) {
        return {4, 9, 43, 115, 143, 165, 199, 211, 234};
    }
    const auto values = weights(p, 2 * p, 0, Word(p) * p);
    const auto prefix = coarse_witnesses(values, p, Word(p) * p, 0, 1);
    std::vector<unsigned> result;
    for (unsigned j = 0; j < prefix.sites; ++j) {
        result.push_back(j);
    }
    return result;
}

std::vector<Word> mask_sums(const std::vector<Word>& values,
                           const std::vector<unsigned>& sites,
                           unsigned start, unsigned end, Word full) {
    std::vector<Word> result{0};
    result.reserve(std::size_t{1} << (end - start));
    for (unsigned j = start; j < end; ++j) {
        const auto size = result.size();
        for (std::size_t k = 0; k < size; ++k) {
            result.push_back((result[k] + values[sites[j]]) % full);
        }
    }
    return result;
}

struct Point {
    unsigned low;
    unsigned high;
    unsigned count;
};

struct Carries {
    std::vector<Point> points;
    Word total;
};

Carries guarded_carries(unsigned p, Word full, Word coarse, Word parameter,
                        const std::vector<unsigned>& sites) {
    const Word modulus = p * full;
    const auto values = weights(p + 1, 2 * p, full * parameter, modulus);
    const Word multiplier = values[p];
    if (multiplier % p != 0 || multiplier / p % p == 0) {
        throw std::runtime_error("invalid factorial normalization at the cut");
    }
    const Word inverse = inverse_unit(multiplier / p, p, full);
    const auto left = mask_sums(values, sites, 0, sites.size() / 2, modulus);
    const auto right = mask_sums(values, sites, sites.size() / 2, sites.size(), modulus);
    std::vector<std::vector<Word>> by_low(p);
    for (Word x : right) {
        by_low[(p - x % p) % p].push_back(x);
    }

    std::vector<Word> sums;
    sums.reserve((left.size() * right.size()) / p + 1);
    for (Word x : left) {
        for (Word y : by_low[x % p]) {
            sums.push_back(multiply((x + y) % modulus / p, inverse, full));
        }
    }

    Carries carries{{}, sums.size()};
    if (full <= (Word{1} << 20)) {
        std::vector<unsigned> counts(full);
        for (Word sum : sums) {
            ++counts[sum];
        }
        for (Word sum = 0; sum < full; ++sum) {
            if (counts[sum]) {
                carries.points.push_back({unsigned(sum % coarse), unsigned(sum / coarse), counts[sum]});
            }
        }
    } else {
        std::sort(sums.begin(), sums.end());
        for (std::size_t i = 0, j; i < sums.size(); i = j) {
            for (j = i + 1; j < sums.size() && sums[j] == sums[i]; ++j) {}
            carries.points.push_back({unsigned(sums[i] % coarse), unsigned(sums[i] / coarse),
                                      unsigned(j - i)});
        }
    }
    return carries;
}

std::string decimal(Wide value) {
    std::string result;
    do {
        result.push_back('0' + value % 10);
        value /= 10;
    } while (value != 0);
    std::reverse(result.begin(), result.end());
    return result;
}

struct Worst {
    Wide collisions = 0;
    Word mask_count = 0;
    Word passes = 0;
    Word trials = 0;
    unsigned min_support = std::numeric_limits<unsigned>::max();
    unsigned parameter = 0;
    unsigned target = 0;

    bool worse(Wide squares, Word count, unsigned u, unsigned b) const {
        if (mask_count == 0) {
            return true;
        }
        // Every tested parameter has the same guard population modulo p.
        if (count != mask_count) {
            std::terminate();
        }
        return squares > collisions || (squares == collisions &&
               (u < parameter || (u == parameter && b < target)));
    }

    void observe(Wide squares, Word count, unsigned support,
                 unsigned u, unsigned b, unsigned p) {
        min_support = std::min(min_support, support);
        ++trials;
        passes += (p - 1) * squares < Wide(count) * count;
        if (worse(squares, count, u, b)) {
            collisions = squares;
            mask_count = count;
            parameter = u;
            target = b;
        }
    }

    void merge(const Worst& other) {
        if (!other.trials) {
            return;
        }
        min_support = std::min(min_support, other.min_support);
        passes += other.passes;
        trials += other.trials;
        if (worse(other.collisions, other.mask_count, other.parameter, other.target)) {
            collisions = other.collisions;
            mask_count = other.mask_count;
            parameter = other.parameter;
            target = other.target;
        }
    }

    void print(const char* label, unsigned p) const {
        const long double normalized = (static_cast<long double>(collisions) * p /
                                     (static_cast<long double>(mask_count) * mask_count) - 1) * (p - 1);
        std::cout << label << ": " << passes << '/' << trials
                  << " pass, min support " << min_support << ", worst "
                  << decimal(collisions) << '/' << mask_count << "^2"
                  << ", scaled excess " << std::setprecision(10) << normalized
                  << " at u=" << parameter << ", target=" << target << '\n';
    }
};

std::vector<unsigned> samples(unsigned size, unsigned count) {
    count = std::min(size, count);
    if (count == 1) {
        return {0};
    }
    if (count == 2) {
        return {0, 1};
    }
    std::vector<unsigned> result{0, 1};
    for (unsigned j = 1; j <= count - 2; ++j) {
        result.push_back(1 + Word(j) * (size - 2) / (count - 2));
    }
    return result;
}

void observe_row(Worst& result, const std::vector<Word>& histogram,
                 Word total, unsigned parameter, unsigned target, unsigned p) {
    Wide squares = 0;
    Word counted = 0;
    unsigned support = 0;
    for (Word count : histogram) {
        squares += Wide(count) * count;
        counted += count;
        support += count != 0;
    }
    if (counted != total) {
        std::terminate();
    }
    result.observe(squares, total, support, parameter, target, p);
}

void match_row(const Carries& carry, const std::vector<unsigned>& dense,
               const std::vector<unsigned>& witness, unsigned target, unsigned p,
               unsigned coarse, std::vector<Word>& histogram) {
    std::fill(histogram.begin(), histogram.end(), 0);
    if (!dense.empty()) {
        for (unsigned low = 0; low < coarse; ++low) {
            const bool wrap = target < low;
            const unsigned label = target + wrap * coarse - low;
            const unsigned shift = witness[label] + wrap;
            const unsigned start = shift ? p - shift : 0;
            const auto* row = dense.data() + Word(2) * p * low + start;
            for (unsigned z = 0; z < p; ++z) {
                histogram[z] += row[z];
            }
        }
        return;
    }
    for (const Point& point : carry.points) {
        const bool wrap = target < point.low;
        const unsigned label = target + wrap * coarse - point.low;
        const unsigned digit = point.high + witness[label] + wrap;
        histogram[digit - p * (digit >= p)] += point.count;
    }
}

void measure(unsigned p, unsigned depth, unsigned bits, unsigned bank_count,
             unsigned parameter_count, unsigned target_count) {
    const Word full = power(p, depth);
    const Word coarse = full / p;
    const auto lower_anchors = anchors(p);
    const auto lower_units = weights(p, 2 * p, 0, p);
    std::vector<Word> anchor_values;
    for (unsigned j : lower_anchors) {
        anchor_values.push_back(lower_units[j]);
    }
    if (coarse_witnesses(anchor_values, p, p, 0, 1).digit.empty()) {
        throw std::runtime_error("first-layer anchors are incomplete");
    }

    std::vector<unsigned> sites;
    for (unsigned j = 0; sites.size() < bits && j < p; ++j) {
        if (std::find(lower_anchors.begin(), lower_anchors.end(), j) == lower_anchors.end()) {
            sites.push_back(j);
        }
    }
    if (sites.size() != bits) {
        throw std::runtime_error("not enough sites for carries");
    }

    const auto tail = weights(p, p, 0, full);
    std::vector<Witnesses> banks;
    std::cout << "p=" << p << " depth=" << depth << " bits=" << bits
              << " interleaved=" << bank_count << " complete bank prefixes:";
    for (unsigned bank = 0; bank < bank_count; ++bank) {
        auto witness = coarse_witnesses(tail, coarse, full, bank, bank_count);
        if (!witness.digit.empty()) {
            std::cout << ' ' << bank << '=' << witness.sites;
            banks.push_back(std::move(witness));
        }
    }
    std::cout << '\n';
    if (banks.empty()) {
        throw std::runtime_error("no complete independent predecessor bank");
    }

    const auto parameters = samples(p, parameter_count);
    const auto targets = samples(coarse, target_count);
    Worst single, pair, dozen, pooled;
#ifdef _OPENMP
#pragma omp parallel
#endif
    {
        Worst local_single, local_pair, local_dozen, local_pooled;
        std::vector<Word> histogram(p), sum(p);
#ifdef _OPENMP
#pragma omp for schedule(dynamic)
#endif
        for (std::size_t row = 0; row < parameters.size(); ++row) {
            const unsigned u = parameters[row];
            const auto carry = guarded_carries(p, full, coarse, u, sites);
            std::vector<unsigned> dense;
            if (full <= (Word{1} << 20) && carry.points.size() > full / 2) {
                dense.resize(2 * full);
                for (const Point& point : carry.points) {
                    const Word index = Word(2) * p * point.low + point.high;
                    dense[index] = dense[index + p] = point.count;
                }
            }
            for (unsigned target : targets) {
                std::fill(sum.begin(), sum.end(), 0);
                for (std::size_t j = 0; j < banks.size(); ++j) {
                    match_row(carry, dense, banks[j].digit, target, p, coarse, histogram);
                    if (j == 0) {
                        observe_row(local_single, histogram, carry.total, u, target, p);
                    }
                    for (unsigned z = 0; z < p; ++z) {
                        sum[z] += histogram[z];
                    }
                    if (j == 1) {
                        observe_row(local_pair, sum, 2 * carry.total, u, target, p);
                    }
                    if (j == 11) {
                        observe_row(local_dozen, sum, 12 * carry.total, u, target, p);
                    }
                }
                observe_row(local_pooled, sum, banks.size() * carry.total, u, target, p);
            }
        }
#ifdef _OPENMP
#pragma omp critical
#endif
        {
            single.merge(local_single);
            pair.merge(local_pair);
            dozen.merge(local_dozen);
            pooled.merge(local_pooled);
        }
    }
    single.print("first bank", p);
    if (pair.trials) {
        pair.print("first two", p);
    }
    if (dozen.trials && banks.size() > 12) {
        dozen.print("first twelve", p);
    }
    pooled.print("all complete", p);
}

unsigned argument(const char* value) {
    const std::string_view input(value);
    unsigned result = 0;
    const auto parsed = std::from_chars(input.data(), input.data() + input.size(), result);
    if (parsed.ec != std::errc{} || parsed.ptr != input.data() + input.size() || result == 0) {
        throw std::runtime_error("expected a positive integer argument");
    }
    return result;
}

}

int main(int argc, char** argv) {
    try {
        if (argc != 7) {
            throw std::runtime_error("usage: matched_residuals prime depth bits banks parameters targets");
        }
        const unsigned p = argument(argv[1]);
        const unsigned depth = argument(argv[2]);
        const unsigned bits = argument(argv[3]);
        if ((p != 101 && p != 257 && p != 521) || depth < 2 || depth > 4 || bits > 30) {
            throw std::runtime_error("supported primes: 101,257,521; depths: 2-4; at most 30 carry bits");
        }
        const unsigned banks = argument(argv[4]);
        if (banks > p) {
            throw std::runtime_error("the number of banks cannot exceed the number of layer sites");
        }
        measure(p, depth, bits, banks, argument(argv[5]), argument(argv[6]));
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 2;
    }
}
