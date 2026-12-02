#include "erdos404_power41_two_digit_coset.hpp"
#include "erdos404_prime41_size12_weights.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {
using erdos404_two_digit_coset::CosetSupport;
constexpr unsigned inner_width = 8 * p;
constexpr unsigned late_width = 2 * p;
constexpr Wide depth_twelve_modulus = powers[18] * p;
constexpr Word derivative_modulus = powers[7];

struct Jet {
    Wide constant = 0;
    Word derivative = 0;
};

template <unsigned terms>
std::array<Jet, terms> jets_at_zero(Wide c_limit, Word d_limit) {
    std::array<Jet, terms> result{};
    result[0].constant = 1;
    for (unsigned j = 1; j < terms; ++j) {
        const Wide factor = terms - j;
        const auto [a, b] = result[j - 1];
        result[j] = {
            ((c_limit - a) * factor) % c_limit,
            Word((a + (d_limit - b) * factor) % d_limit),
        };
    }
    return result;
}

template <typename Visit>
void each_site(const std::string& line, unsigned span, Visit visit) {
    if (line.size() != (span + 3) / 4) throw std::runtime_error("incorrect mask length");
    for (unsigned digit = 0; digit < line.size(); ++digit) {
        unsigned bits = hex_digit(line[line.size() - 1 - digit]);
        while (bits) {
            const unsigned k = 4 * digit + std::countr_zero(bits);
            if (k >= span) throw std::runtime_error("mask leaves its reservoir");
            visit(k);
            bits &= bits - 1;
        }
    }
}

// For fixed A modulo the projection, store the remaining four digits and B.
// After projection, the affine value in the fibre is a + p^2 u B mod p^4.
using Point = std::pair<unsigned, unsigned>;
using Buckets = std::vector<std::vector<Point>>;

Buckets read_points(std::istream& input, const std::array<Jet, inner_width>& jets,
                    Wide constant_modulus, unsigned projection,
                    unsigned offset, unsigned span, unsigned expected = 0) {
    Buckets output(projection);
    std::string previous;
    unsigned count = 0;
    for (std::string line; std::getline(input, line);) {
        if (!(previous < line)) throw std::runtime_error("incorrect mask order");
        ++count;
        previous = line;
        Jet value;
        each_site(line, span, [&](unsigned k) {
            const unsigned site = offset + k;
            if (std::find(anchor_offsets.begin(), anchor_offsets.end(), site % p)
                != anchor_offsets.end()) {
                throw std::runtime_error("mask intersects an anchor");
            }
            value.constant += jets[site].constant;
            value.derivative += jets[site].derivative;
        });
        value.constant %= constant_modulus;
        value.derivative %= derivative_modulus;
        if (value.constant % powers[13] || value.derivative % powers[5]) {
            throw std::runtime_error("mask misses strengthened constant or derivative guard");
        }
        const Word a = value.constant / powers[13];
        const unsigned b = value.derivative / powers[5];
        output[a % projection].emplace_back(a / projection, b);
    }
    if (!input.eof() || count == 0 || (expected && count != expected)) {
        throw std::runtime_error("incomplete mask input");
    }
    unsigned distinct = 0;
    for (auto& bucket : output) {
        std::sort(bucket.begin(), bucket.end());
        bucket.erase(std::unique(bucket.begin(), bucket.end()), bucket.end());
        distinct += bucket.size();
    }
    std::cout << "Mask offsets " << offset << ".." << offset + span - 1 << ": "
              << count << " masks, " << distinct << " distinct affine pairs\n";
    return output;
}

using HoleProfile = std::array<Word, lower>;

HoleProfile projected_fibre(unsigned q, const Buckets& middle, const Buckets& late) {
    CosetSupport support;
    const unsigned projection = middle.size();
    Word pairs = 0;
#ifdef _OPENMP
    #pragma omp parallel for reduction(+:pairs) schedule(dynamic)
#endif
    for (unsigned a = 0; a < projection; ++a) {
        const unsigned carry = q < a;
        const unsigned b = q + carry * projection - a;
        pairs += Word(middle[a].size()) * late[b].size();
        for (const auto& [x, slope1] : middle[a]) {
            for (const auto& [y, slope2] : late[b]) {
                unsigned sum = x + y + carry;
                if (sum >= upper) sum -= upper;
                const unsigned slope = slope1 + slope2;
                const unsigned id = (sum / lower) * lower + slope - lower * (slope >= lower);
                Word& word = support.pairs[Word(sum % lower) *
                    erdos404_two_digit_coset::words_per_bucket + id / 64];
                std::atomic_ref<Word>(word).fetch_or(Word(1) << (id % 64), std::memory_order_relaxed);
            }
        }
    }
    HoleProfile profile{};
#ifdef _OPENMP
    #pragma omp parallel
#endif
    {
        HoleProfile local{};
#ifdef _OPENMP
        #pragma omp for schedule(dynamic)
#endif
        for (unsigned row = 0; row < lower; ++row) {
            support.examine_bucket(row, local.data());
        }
#ifdef _OPENMP
        #pragma omp critical
#endif
        for (unsigned u = 0; u < lower; ++u) profile[u] += local[u];
    }
    const unsigned complete = std::count(profile.begin(), profile.end(), 0);
    Word missing = 0;
    for (Word holes : profile) missing += holes;
    std::cout << "Projected class " << q << ": " << pairs << " admissible affine sums, "
              << missing << " missing pairs, " << complete << '/' << lower
              << " parameters complete, maximum holes per parameter "
              << *std::max_element(profile.begin(), profile.end()) << std::endl;
    return profile;
}

template<unsigned outer_width>
Point projected_shift(std::istream& input, unsigned projection) {
    constexpr unsigned outer_prefix = outer_width - inner_width;
    constexpr unsigned shift = outer_prefix - prefix;
    constexpr Wide cutoff = shift == 0 ? low_cutoff : low_cutoff * p;
    std::string positive, negative, third, extra;
    if (!std::getline(input, positive) || !std::getline(input, negative)) {
        throw std::runtime_error("expected two outer masks");
    }
    if (std::getline(input, third)) {
        // The size-eleven archive begins with a selection line that is
        // unrelated to the two early masks and is ignored here.
        if (std::getline(input, extra)) throw std::runtime_error("unexpected outer mask lines");
        positive = std::move(negative);
        negative = std::move(third);
    }
    const Wide c_limit = cutoff * projection;
    const Word d_limit = powers[6] * projection;
    const auto jets = jets_at_zero<outer_width>(c_limit, d_limit);
    std::array<bool, outer_prefix> used{};
    const auto sum = [&](const std::string& encoded) {
        Jet value;
        each_site(encoded, prefix, [&](unsigned index) {
            const unsigned site = index + shift;
            if (used[site]) throw std::runtime_error("signed supports overlap");
            used[site] = true;
            value.constant += jets[site].constant;
            value.derivative += jets[site].derivative;
        });
        return Jet{value.constant % c_limit, value.derivative % d_limit};
    };
    const Jet left = sum(positive);
    const Jet right = sum(negative);
    const Wide a = (c_limit + left.constant - right.constant) % c_limit;
    const Word b = (d_limit + left.derivative - right.derivative) % d_limit;
    if (a % cutoff || b % powers[6]) {
        throw std::runtime_error("early masks do not share their lower class");
    }

    constexpr Word full = (Word(1) << p) - 1;
    for (unsigned layer = 0; layer < outer_width / p - 1; ++layer) {
        Word support = 1;
        for (unsigned j = layer * p; j < (layer + 1) * p; ++j) {
            if (j < outer_prefix) {
                if (used[j]) continue;
            } else if (std::find(anchor_offsets.begin(), anchor_offsets.end(), j % p)
                       == anchor_offsets.end()) continue;
            if (jets[j].constant % powers[layer]) throw std::runtime_error("invalid early valuation");
            const unsigned digit = jets[j].constant / powers[layer] % p;
            support |= ((support << digit) | (support >> (p - digit))) & full;
        }
        if (support != full) throw std::runtime_error("early complement misses an anchor digit");
    }
    // Transport by the inverse of the window multiplier's unit part.
    // At either depth that unit part is fixed modulo the projected order.
    constexpr Wide multiplier_valuation = powers[outer_prefix / p];
    if (jets[outer_prefix].constant % multiplier_valuation)
        throw std::runtime_error("unexpected multiplier valuation");
    const unsigned unit = jets[outer_prefix].constant / multiplier_valuation % projection;
    unsigned inverse = 1;
    while (inverse < projection && Word(unit) * inverse % projection != 1) ++inverse;
    if (inverse == projection) throw std::runtime_error("invalid multiplier unit");
    const unsigned base = a / cutoff * inverse % projection;
    const unsigned slope = b / powers[6] * inverse % projection;
    if (base % p == 0 || slope % p != 0) throw std::runtime_error("projected shift needs a fixed unit low digit");
    if constexpr (shift != 0) {
        if (slope != 0) throw std::runtime_error("depth thirteen requires a constant projected shift");
    }
    return {base, slope};
}

void binary_cover(const Buckets& middle, const Buckets& late, const Point& shift) {
    const unsigned projection = middle.size();
    std::vector<bool> checked(projection);
    std::vector<std::array<bool, lower>> complete(projection);
    unsigned class_count = 0;
    const auto check = [&](unsigned q) {
        if (checked[q]) return;
        const auto holes = projected_fibre(q, middle, late);
        for (unsigned u = 0; u < lower; ++u) complete[q][u] = holes[u] == 0;
        checked[q] = true;
        ++class_count;
    };
    // Take even positions on the cycle generated by the shift. A constant
    // unit shift gives a cycle modulo the projection. A shift with constant low digit
    // gives a cycle modulo p, and we take every lift of each chosen digit.
    const unsigned cycle = shift.second == 0 ? projection : p;
    for (unsigned k = 0; k < cycle; k += 2) {
        const unsigned base = Word(k) * shift.first % cycle;
        for (unsigned q = base; q < projection; q += cycle) check(q);
    }
    for (unsigned q = 0; q < projection; ++q) {
        for (unsigned u = 0; u < lower; ++u) {
            const unsigned delta = (shift.first + Word(shift.second) * u) % projection;
            const unsigned alternate = (q + projection - delta) % projection;
            if (complete[q][u] || complete[alternate][u]) continue;
            check(q);
            if (complete[q][u]) continue;
            check(alternate);
            if (!complete[alternate][u]) {
                throw std::runtime_error("both projected alternatives have holes at q " +
                                         std::to_string(q) + " and parameter " + std::to_string(u));
            }
        }
    }
    std::cout << "Verified all " << projection << " projected classes at every parameter "
              << "using " << class_count << " late projected fibre replays.\n";
}
}

int main(int argc, char** argv) {
    try {
        if (argc < 3) {
            throw std::runtime_error("pass a sorted middle mask file, optional --depth-thirteen, "
                                     "and projected classes, --check-switch [outer mask file], "
                                     "or --binary-cover [outer mask file]; "
                                     "pipe sorted late masks into stdin");
        }
        const bool deeper = std::string(argv[2]) == "--depth-thirteen";
        int first_class = deeper ? 3 : 2;
        if (argc <= first_class) throw std::runtime_error("missing projected class");
        const Wide constant_modulus = deeper ? depth_twelve_modulus * p : depth_twelve_modulus;
        const unsigned projection = deeper ? lower * p : lower;
        const std::string mode = argv[first_class];
        Point shift{};
        if (mode == "--binary-cover" || mode == "--check-switch") {
            if (argc <= first_class + 1) throw std::runtime_error("missing early mask file");
            std::ifstream outer(argv[first_class+1]);
            shift = deeper ? projected_shift<14*p>(outer, projection)
                           : projected_shift<13*p>(outer, projection);
            std::cout << "Projected shift " << shift.first << " + " << shift.second << "u\n";
            if (mode == "--check-switch") first_class += 2;
        }
        if (argc == first_class) return 0;
        const auto jets = jets_at_zero<inner_width>(constant_modulus, derivative_modulus);
        std::ifstream input(argv[1]);
        const auto middle = read_points(input, jets, constant_modulus, projection, 0, prefix);
        const auto late = read_points(std::cin, jets, constant_modulus, projection, prefix, late_width,
                                      deeper ? 0 : 550'455);
        if (mode == "--binary-cover") {
            if (argc != first_class+2) throw std::runtime_error("binary cover takes only the outer mask file");
            binary_cover(middle, late, shift);
            return 0;
        }
        const bool require_full = first_class < argc && std::string(argv[first_class]) == "--require-fibres";
        if (require_full) ++first_class;
        if (first_class == argc) throw std::runtime_error("missing projected class");
        std::array<bool, lower> certified{};
        for (int i = first_class; i < argc; ++i) {
            std::size_t end;
            const auto q = std::stoul(argv[i], &end);
            if (argv[i][end] || q >= projection) throw std::runtime_error("invalid projected class");
            auto holes = projected_fibre(q, middle, late);
            if (require_full && std::any_of(holes.begin(), holes.end(), [](Word h) { return h != 0; })) {
                throw std::runtime_error("a required projected fibre has holes");
            }
            for (unsigned u = 0; u < lower; ++u) certified[u] |= holes[u] == 0;
        }
        const unsigned covered = std::count(certified.begin(), certified.end(), true);
        std::cout << "Certified parameter union " << covered << '/' << lower
                  << " modulo " << lower << " (upper order " << Word(projection)*upper << ")\n";
        if (covered != lower) {
            std::cout << "Uncertified parameters:";
            for (unsigned u = 0; u < lower; ++u) if (!certified[u]) std::cout << ' ' << u;
            std::cout << '\n';
        }
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
