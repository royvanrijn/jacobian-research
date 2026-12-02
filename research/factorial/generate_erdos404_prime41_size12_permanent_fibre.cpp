#include "erdos404_prime41_size12_weights.hpp"
#include "erdos404_power41_two_digit_coset.hpp"

#include <algorithm>
#include <bit>
#include <fstream>
#include <iostream>
#include <string>
#include <utility>
#include <vector>
#include <memory>
#include <numeric>
#include <random>

namespace {
#ifdef ERDOS404_DENSE_FIBRES
constexpr unsigned local_width = 11 * p;
constexpr unsigned count_free = 293;
constexpr unsigned cap = 1U << 24;
constexpr unsigned high_divisor = 1;
constexpr unsigned goal = upper - 1;
#else
constexpr unsigned local_width = width;
constexpr unsigned count_free = 363;
constexpr unsigned cap = 1U << 23;
constexpr unsigned high_divisor = lower;
constexpr unsigned goal = upper;
#endif
using PackedMask = std::array<unsigned char, (count_free + 7) / 8>;

struct Derivatives {
    std::array<unsigned, width> weight{};
    unsigned modulus;
    unsigned free_prefix;
};
using TwoDigitCoset = erdos404_two_digit_coset::CosetSupport;
constexpr unsigned bucket_count = p * p * p;
constexpr Word full_digit_set = (Word(1) << p) - 1;

struct CosetSupport {
    struct Bucket {
        std::array<Word, p> digits{};
        bool complete = false;
    };
    std::vector<Bucket> buckets = std::vector<Bucket>(bucket_count);
    unsigned complete = 0;

    bool add(unsigned residue, unsigned slope) {
        auto& bucket = buckets[residue % bucket_count];
        if (bucket.complete) return false;
        unsigned digit = residue / bucket_count;
        bool added = false;
        Word intersection = full_digit_set;
        for (auto& row : bucket.digits) {
            const Word bit = Word(1) << digit;
            added |= (row & bit) == 0;
            row |= bit;
            intersection &= row;
            digit += slope;
            if (digit >= p) digit -= p;
        }
        if (intersection == full_digit_set) {
            bucket.complete = true;
            ++complete;
        }
        return added;
    }

    Word missing() const {
        Word result = 0;
        for (const auto& bucket : buckets) {
            for (Word row : bucket.digits) result += p - std::popcount(row);
        }
        return result;
    }
};

constexpr auto wide_powers = [] {
    std::array<Wide, 21> values{1};
    for (unsigned j = 1; j < values.size(); ++j) values[j] = p * values[j - 1];
    return values;
}();

// Use the checked radix-p^18 representation in exact accumulation.
Wide low_mod(Residue residue, unsigned digits) {
    if (digits <= 18) return residue.low % wide_powers[digits];
    return residue.low + low_cutoff * (residue.high % Word(wide_powers[digits - 18]));
}

Residue negative(Residue residue) {
    if (residue.low == 0) return {0, residue.high == 0 ? 0 : upper_order - residue.high};
    return {low_cutoff - residue.low, upper_order - 1 - residue.high};
}

std::vector<unsigned> available_offsets(const char* palette_path) {
    std::array<bool, width> reserved{};
    for (unsigned layer = 0; layer < local_width / p - 1; ++layer) {
        for (unsigned off : anchor_offsets) reserved[layer * p + off] = true;
    }
    for (unsigned t = local_width - p; t < local_width; ++t) reserved[t] = true;
    std::ifstream input(palette_path);
    if (!input) throw std::runtime_error("missing fixed palette");
    std::string line;
    unsigned sites = 0;
    for (unsigned row = 0; row < p + lower; ++row) {
        if (!(input >> line) || line.size() != 21) throw std::runtime_error("invalid palette input");
        if (row < p) continue;
        for (unsigned j = 0; j < 21; ++j) {
            unsigned bits = hex_digit(line[20 - j]);
            while (bits != 0) {
                const unsigned k = 4 * j + std::countr_zero(bits);
                if (k >= 2 * p) throw std::runtime_error("palette enters final block");
                const unsigned index = local_width - 3 * p + k;
                if (!reserved[index]) ++sites;
                reserved[index] = true;
                bits &= bits - 1;
            }
        }
    }
    if (sites != 57) throw std::runtime_error("palette footprint does not have 57 sites");
    std::vector<unsigned> available;
    for (unsigned j = 0; j < local_width; ++j)
        if (!reserved[j]) available.push_back(j);
    if (available.size() != count_free) throw std::runtime_error("incorrect available sites");
    return available;
}

struct Plan {
    unsigned first, last, digits;
    int left = -1;
    int right = -1;
};

#ifdef ERDOS404_DENSE_FIBRES
constexpr std::array<Plan, 37> plan{{
    {0,7,0},
    {7,29,0},
    {0,29,1,0,1},
    {29,36,0},
    {36,58,1},
    {29,58,1,3,4},
    {0,58,6,2,5},
    {58,65,1},
    {65,85,1},
    {58,85,2,7,8},
    {85,109,2},
    {58,109,6,9,10},
    {0,109,10,6,11},
    {109,119,3},
    {119,143,3},
    {109,143,5,13,14},
    {143,150,4},
    {150,172,4},
    {143,172,5,16,17},
    {109,172,10,15,18},
    {0,172,14,12,19},
    {172,186,5},
    {186,210,5},
    {172,210,7,21,22},
    {210,217,6},
    {217,237,6},
    {210,237,7,24,25},
    {172,237,11,23,26},
    {237,244,6},
    {244,264,6},
    {237,264,7,28,29},
    {264,271,7},
    {271,293,7},
    {264,293,7,31,32},
    {237,293,11,30,33},
    {172,293,15,27,34},
    {0,293,18,20,35},
}};
#else
constexpr std::array<Plan, 43> plan{{
    {0,21,0}, {21,43,0}, {0,43,4,0,1},
    {43,50,1}, {50,70,1}, {43,70,2,3,4}, {70,81,2}, {43,81,4,5,6},
    {0,81,8,2,7},
    {81,91,2}, {91,113,2}, {81,113,4,9,10},
    {113,120,3}, {120,140,3}, {113,140,4,12,13},
    {81,140,8,11,14}, {0,140,12,8,15},
    {140,161,4}, {161,183,4}, {140,183,8,17,18},
    {183,190,5}, {190,210,5}, {183,210,6,20,21}, {210,220,6}, {183,220,8,22,23},
    {140,220,12,19,24}, {0,220,16,16,25},
    {220,241,6}, {241,263,6}, {220,263,10,27,28},
    {263,280,8}, {280,301,8}, {263,301,10,30,31}, {220,301,14,29,32},
    {301,312,8}, {312,334,8}, {301,334,10,34,35},
    {334,341,9}, {341,363,9}, {334,363,10,37,38},
    {301,363,14,36,39}, {220,363,18,33,40},
    {0,363,20,26,41},
}};
#endif
constexpr const Plan& root = plan.back();

struct Node {
    const Plan& spec;
    std::vector<Residue> values;
    std::vector<Word> traces;
    std::vector<std::uint16_t> slopes;
    std::unique_ptr<Node> left, right;
};
using Pointer = std::unique_ptr<Node>;

void enumerate_leaf(Node& node, const Weights& weights, const std::vector<unsigned>& available, const Derivatives* slopes) {
    const unsigned size = 1U << (node.spec.last - node.spec.first);
    std::vector<Residue> negs;
    for (unsigned i = node.spec.first; i < node.spec.last; ++i)
        negs.push_back(negative(weights[available[i]]));
    node.values.reserve(size);
    node.traces.reserve(size);
    Residue sum;
    unsigned mask = 0;
    unsigned slope = 0;
    const bool track_slope = slopes && node.spec.first < slopes->free_prefix;
    for (unsigned i = 0; i < size; ++i) {
        if (i != 0) {
            const unsigned change = std::countr_zero(i);
            mask ^= 1U << change;
            if (track_slope) {
                const unsigned delta = slopes->weight[available[node.spec.first + change]];
                slope += ((mask >> change) & 1U) ? delta : slopes->modulus - delta;
                if (slope >= slopes->modulus) slope -= slopes->modulus;
            }
            sum = sum + (((mask >> change) & 1U) ? weights[available[node.spec.first + change]] : negs[change]);
        }
        if (low_mod(sum, node.spec.digits) == 0) {
            node.values.push_back(sum);
            node.traces.push_back(mask);
            if (track_slope) node.slopes.push_back(slope);
        }
    }
}

template <typename Callback>
void join(const Node& left, const Node& right, unsigned digits, Callback&& cb) {
    const unsigned shared = std::min(left.spec.digits, right.spec.digits);
    const Wide normalize = wide_powers[shared];
    const unsigned period = unsigned(wide_powers[digits - shared]);
    std::vector<unsigned> starts(period + 1);
    std::vector<unsigned> right_keys;
    right_keys.reserve(right.values.size());
    for (const Residue& value : right.values) {
        const unsigned forward = unsigned(low_mod(value, digits) / normalize);
        const unsigned key = forward == 0 ? 0 : period - forward;
        right_keys.push_back(key);
        ++starts[key + 1];
    }
    std::partial_sum(starts.begin(), starts.end(), starts.begin());
    std::vector<unsigned> positions = starts;
    std::vector<unsigned> table(right.values.size());
    for (unsigned i = 0; i < right_keys.size(); ++i) table[positions[right_keys[i]]++] = i;
    for (unsigned i = 0; i < left.values.size(); ++i) {
        const unsigned key = unsigned(low_mod(left.values[i], digits) / normalize);
        for (unsigned t = starts[key]; t < starts[key + 1]; ++t) cb(i, table[t]);
    }
}


unsigned slope_at(const Node& node, unsigned id) {
    return node.slopes.empty() ? 0 : node.slopes[id];
}

Pointer build(unsigned id, const Weights& weights, const std::vector<unsigned>& available,
              const Derivatives* slopes, std::mt19937_64& rng) {
    const Plan& spec = plan[id];
    auto node = std::make_unique<Node>(Node{spec, {}, {}, {}, {}, {}});
    if (spec.left < 0) {
        enumerate_leaf(*node, weights, available, slopes);
        return node;
    }
    node->left = build(spec.left, weights, available, slopes, rng);
    node->right = build(spec.right, weights, available, slopes, rng);
    if (node->left->spec.first != spec.first || node->right->spec.last != spec.last ||
        node->left->spec.last != node->right->spec.first)
        throw std::runtime_error("non-disjoint tree ranges");
    node->values.reserve(cap);
    node->traces.reserve(cap);
    Word accepted = 0;
    const bool track_slope = slopes && spec.first < slopes->free_prefix;
    join(*node->left, *node->right, spec.digits, [&](unsigned i, unsigned j) {
        ++accepted;
        Word index = node->values.size();
        if (index >= cap) {
            index = std::uniform_int_distribution<Word>(0, accepted - 1)(rng);
            if (index >= cap) return;
        }
        const Residue sum = node->left->values[i] + node->right->values[j];
        const Word trace = i | (Word(j) << 32);
        const unsigned slope = track_slope
            ? (slope_at(*node->left, i) + slope_at(*node->right, j)) % slopes->modulus : 0;
        if (index == node->values.size()) {
            node->values.push_back(sum);
            node->traces.push_back(trace);
            if (track_slope) node->slopes.push_back(slope);
        } else {
            node->values[index] = sum;
            node->traces[index] = trace;
            if (track_slope) node->slopes[index] = slope;
        }
    });
    std::vector<Residue>().swap(node->left->values);
    std::vector<Residue>().swap(node->right->values);
    std::vector<std::uint16_t>().swap(node->left->slopes);
    std::vector<std::uint16_t>().swap(node->right->slopes);
    std::cerr << spec.first << '-' << spec.last << " div " << spec.digits
              << ": " << accepted << " accepted, " << node->values.size() << " kept\n";
    return node;
}

void replay(const Node& node, unsigned id, const Weights& weights, const std::vector<unsigned>& available,
            const std::array<unsigned, width>& site_labels, Residue& sum, PackedMask& selected) {
    const Word trace = node.traces[id];
    if (node.spec.left < 0) {
        Word mask = trace;
        while (mask != 0) {
            const unsigned bit = std::countr_zero(mask);
            const unsigned site = available[node.spec.first + bit];
            sum = sum + weights[site];
            const unsigned label = site_labels[site];
            selected[label / 8] |= 1U << (label % 8);
            mask &= mask - 1;
        }
    } else {
        replay(*node.left, unsigned(trace), weights, available, site_labels, sum, selected);
        replay(*node.right, unsigned(trace >> 32), weights, available, site_labels, sum, selected);
    }
}

std::pair<Word, Word> examine_two_digits(const Node& left, const Node& right,
                                        const Weights& weights, const std::vector<unsigned>& available,
                                        const std::vector<unsigned>& sorted_available,
                                        const std::array<unsigned, width>& site_labels,
                                        const Derivatives& slopes, TwoDigitCoset& support) {
    struct Match {
        unsigned left, right;
        std::uint16_t top, slope;
    };
    constexpr unsigned prefixes = erdos404_two_digit_coset::bucket_count;
    std::vector<std::vector<Match>> by_prefix(prefixes);
    Word total = 0;
    join(left, right, root.digits, [&](unsigned i, unsigned j) {
        ++total;
        const Residue sum = left.values[i] + right.values[j];
        if (sum.low != 0 || sum.high % high_divisor != 0) throw std::runtime_error("wrong root match");
        const unsigned residue = unsigned(sum.high / high_divisor % upper);
        const unsigned prefix = residue % prefixes;
        if (support.pending[prefix] != 0) {
            const unsigned slope = (slope_at(left, i) + slope_at(right, j)) % slopes.modulus;
            by_prefix[prefix].push_back({i, j, static_cast<std::uint16_t>(residue / prefixes),
                                        static_cast<std::uint16_t>(slope)});
        }
    });

    Word emitted = 0;
    unsigned errors = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 4) reduction(+:emitted,errors)
#endif
    for (unsigned prefix = 0; prefix < prefixes; ++prefix) {
        std::string witnesses;
        for (const Match& match : by_prefix[prefix]) {
            const unsigned residue = prefix + prefixes * match.top;
            if (!support.add(residue, match.slope)) continue;
            Residue reconstructed;
            PackedMask selected{};
            replay(left, match.left, weights, available, site_labels, reconstructed, selected);
            replay(right, match.right, weights, available, site_labels, reconstructed, selected);
            unsigned checked_slope = 0;
            for (unsigned bit = 0; bit < slopes.free_prefix; ++bit) {
                if ((selected[bit / 8] >> (bit % 8)) & 1U)
                    checked_slope += slopes.weight[sorted_available[bit]];
            }
            if (reconstructed.low != 0 || reconstructed.high % high_divisor != 0 ||
                reconstructed.high / high_divisor % upper != residue ||
                checked_slope % slopes.modulus != match.slope) ++errors;
            witnesses.append(reinterpret_cast<const char*>(selected.data()), selected.size());
            ++emitted;
        }
        if (!witnesses.empty()) {
#ifdef _OPENMP
#pragma omp critical
#endif
            std::cout.write(witnesses.data(), witnesses.size());
        }
    }
    if (errors) throw std::runtime_error("two-digit mask reconstruction mismatch");
    return {total, emitted};
}

std::pair<Word, Word> examine_seed(Word seed, const Weights& weights,
                                  const std::vector<unsigned>& sorted_available,
                                  std::vector<unsigned char>& reached, unsigned remaining,
                                  const Derivatives* slopes, CosetSupport* coset,
                                  TwoDigitCoset* two_digit) {
    std::mt19937_64 rng(seed);
    auto available = sorted_available;
    for (auto i = available.begin(); i != available.end();) {
        auto e = i + 1;
        while (e != available.end() && *e / p == *i / p) ++e;
        std::shuffle(i, e, rng);
        i = e;
    }
    std::array<unsigned, width> site_labels{};
    for (unsigned i = 0; i < sorted_available.size(); ++i) site_labels[sorted_available[i]] = i;
    const auto left = build(root.left, weights, available, slopes, rng);
    const auto right = build(root.right, weights, available, slopes, rng);
    if (two_digit)
        return examine_two_digits(*left, *right, weights, available, sorted_available,
                                 site_labels, *slopes, *two_digit);
    Word total = 0;
    Word extra = 0;
    join(*left, *right, root.digits, [&](unsigned i, unsigned j) {
        ++total;
        if (coset ? coset->complete == bucket_count : extra == remaining) return;
        const Residue sum = left->values[i] + right->values[j];
        if (sum.low != 0 || sum.high % high_divisor != 0) throw std::runtime_error("wrong root match");
        const unsigned residue = unsigned(sum.high / high_divisor % upper);
        const unsigned slope = slopes ? (slope_at(*left, i) + slope_at(*right, j)) % slopes->modulus : 0;
        if (coset ? !coset->add(residue, slope) : reached[residue] != 0) return;
        Residue reconstructed;
        PackedMask selected{};
        replay(*left, i, weights, available, site_labels, reconstructed, selected);
        replay(*right, j, weights, available, site_labels, reconstructed, selected);
        if (reconstructed.low != sum.low || reconstructed.high != sum.high)
            throw std::runtime_error("reconstruction mismatch");
        if (slopes) {
            unsigned checked_slope = 0;
            for (unsigned bit = 0; bit < slopes->free_prefix; ++bit) {
                if ((selected[bit / 8] >> (bit % 8)) & 1U) {
                    checked_slope += slopes->weight[sorted_available[bit]];
                }
            }
            if (checked_slope % slopes->modulus != slope) throw std::runtime_error("mask derivative disagreement");
        } else {
            reached[residue] = 1;
        }
        ++extra;
        std::cout.write(reinterpret_cast<const char*>(selected.data()), selected.size());
    });
    return {total, extra};
}

Word read_number(const std::string& input) {
    std::size_t parsed = 0;
    if (input.empty() || !std::all_of(input.begin(), input.end(), [](char ch) {
            return '0' <= ch && ch <= '9';
        })) {
        throw std::runtime_error("invalid parameter or generator seed");
    }
    const Word number = std::stoull(input, &parsed);
    if (parsed != input.size()) throw std::runtime_error("invalid parameter or generator seed");
    return number;
}

Weights actual_weights(Word parameter) {
    const Wide boundary = wide_powers[12] * parameter;
    Weights result{};
    result[0].low = 1;
    for (unsigned j = 1; j < local_width; ++j) {
        result[j] = parameter
            ? multiply(result[j - 1], boundary - local_width + j)
            : negative(multiply(result[j - 1], local_width - j));
    }
    return result;
}

Derivatives first_derivatives(unsigned digits) {
    const unsigned modulus = wide_powers[digits];
    const unsigned active_layers = digits + 1;
    Derivatives result{{}, modulus, active_layers * (p - static_cast<unsigned>(anchor_offsets.size()))};
    unsigned constant = 1;
    for (unsigned j = 1; j < local_width; ++j) {
        const unsigned factor = (modulus - (local_width - j) % modulus) % modulus;
        result.weight[j] = (result.weight[j - 1] * factor + constant) % modulus;
        constant = (constant * factor) % modulus;
        if (j >= active_layers * p && result.weight[j] != 0)
            throw std::runtime_error("unexpected nonzero derivative outside the active layers");
    }
    return result;
}
}

int main(int argc, char** argv) {
    try {
        const std::string mode = argc > 1 ? argv[1] : "";
        const bool wide_mode = mode == "--boundary-two-digits";
        const bool coset_mode = mode == "--boundary-coset";
        const bool vary_boundary = coset_mode || wide_mode;
        const int palette_arg = vary_boundary ? 3 : 1;
        if (argc <= palette_arg + 1)
            throw std::runtime_error("pass [--boundary-coset u0 | --boundary-two-digits u0] palette seed...");
        if (wide_mode && local_width != 11 * p)
            throw std::runtime_error("two-digit boundary cosets require the 451-term layout");
        std::ios::sync_with_stdio(false);
        const Word parameter = vary_boundary ? read_number(argv[2]) : 1;
        if (parameter >= wide_powers[local_width / p - (wide_mode ? 3 : 2)])
            throw std::runtime_error("boundary representative exceeds the coset modulus");
        const auto weights = actual_weights(parameter);
        const auto available = available_offsets(argv[palette_arg]);
        const auto derivatives = first_derivatives(wide_mode ? 2 : 1);
        const auto coset = coset_mode ? std::make_unique<CosetSupport>() : nullptr;
        const auto two_digit = wide_mode ? std::make_unique<TwoDigitCoset>() : nullptr;
        std::vector<unsigned char> reached(upper);
        unsigned total_reached = 0;
        for (int i = palette_arg + 1; i < argc; ++i) {
            const Word seed = read_number(argv[i]);
            const auto [high_matches, extra] = examine_seed(seed, weights, available, reached,
                                                            goal - total_reached,
                                                            vary_boundary ? &derivatives : nullptr,
                                                            coset.get(), two_digit.get());
            if (!std::cout) throw std::runtime_error("failed to write witness stream");
            std::cerr << "seed " << seed << ": " << high_matches << " exact masks, ";
            if (two_digit) {
                two_digit->examine();
                std::cerr << extra << " checked contributions, missing " << two_digit->missing() << '\n';
                if (two_digit->missing() == 0) return 0;
            } else if (coset) {
                std::cerr << extra << " checked contributions, " << coset->complete
                          << '/' << bucket_count << " buckets complete, missing "
                          << coset->missing() << '\n';
                if (coset->complete == bucket_count) return 0;
            } else {
                total_reached += extra;
                std::cerr << extra << " new residues, " << total_reached << '/' << goal << '\n';
                if (total_reached == goal) return 0;
            }
        }
        throw std::runtime_error("insufficient projected fibre support");
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
