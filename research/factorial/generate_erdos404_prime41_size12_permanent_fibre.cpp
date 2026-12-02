#include "erdos404_prime41_size12_weights.hpp"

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
constexpr unsigned count_free = 363;
constexpr unsigned cap = 1U << 23;
using PackedMask = std::array<unsigned char, (count_free + 7) / 8>;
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
    for (unsigned layer = 0; layer < 13; ++layer) {
        for (unsigned off : anchor_offsets) reserved[layer * p + off] = true;
    }
    for (unsigned t = 12 * p; t < width; ++t) reserved[t] = true;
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
                const unsigned index = 10 * p + k;
                if (!reserved[index]) ++sites;
                reserved[index] = true;
                bits &= bits - 1;
            }
        }
    }
    if (sites != 57) throw std::runtime_error("palette footprint does not have 57 sites");
    std::vector<unsigned> available;
    for (unsigned j = 0; j < width; ++j)
        if (!reserved[j]) available.push_back(j);
    if (available.size() != count_free) throw std::runtime_error("incorrect available sites");
    return available;
}

struct Plan {
    unsigned first, last, digits;
    int left = -1;
    int right = -1;
};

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
constexpr const Plan& root = plan.back();

struct Node {
    const Plan& spec;
    std::vector<Residue> values;
    std::vector<Word> traces;
    std::unique_ptr<Node> left, right;
};
using Pointer = std::unique_ptr<Node>;

void enumerate_leaf(Node& node, const Weights& weights, const std::vector<unsigned>& available) {
    const unsigned size = 1U << (node.spec.last - node.spec.first);
    std::vector<Residue> negs;
    for (unsigned i = node.spec.first; i < node.spec.last; ++i)
        negs.push_back(negative(weights[available[i]]));
    node.values.reserve(size);
    node.traces.reserve(size);
    Residue sum;
    unsigned mask = 0;
    for (unsigned i = 0; i < size; ++i) {
        if (i != 0) {
            const unsigned change = std::countr_zero(i);
            mask ^= 1U << change;
            sum = sum + (((mask >> change) & 1U) ? weights[available[node.spec.first + change]] : negs[change]);
        }
        if (low_mod(sum, node.spec.digits) == 0) {
            node.values.push_back(sum);
            node.traces.push_back(mask);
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

Pointer build(unsigned id, const Weights& weights, const std::vector<unsigned>& available, std::mt19937_64& rng) {
    const Plan& spec = plan[id];
    auto node = std::make_unique<Node>(Node{spec, {}, {}, {}, {}});
    if (spec.left < 0) {
        enumerate_leaf(*node, weights, available);
        return node;
    }
    node->left = build(spec.left, weights, available, rng);
    node->right = build(spec.right, weights, available, rng);
    if (node->left->spec.first != spec.first || node->right->spec.last != spec.last ||
        node->left->spec.last != node->right->spec.first)
        throw std::runtime_error("non-disjoint tree ranges");
    node->values.reserve(cap);
    node->traces.reserve(cap);
    Word accepted = 0;
    join(*node->left, *node->right, spec.digits, [&](unsigned i, unsigned j) {
        ++accepted;
        Word index = node->values.size();
        if (index >= cap) {
            index = std::uniform_int_distribution<Word>(0, accepted - 1)(rng);
            if (index >= cap) return;
        }
        const Residue sum = node->left->values[i] + node->right->values[j];
        const Word trace = i | (Word(j) << 32);
        if (index == node->values.size()) {
            node->values.push_back(sum);
            node->traces.push_back(trace);
        } else {
            node->values[index] = sum;
            node->traces[index] = trace;
        }
    });
    std::vector<Residue>().swap(node->left->values);
    std::vector<Residue>().swap(node->right->values);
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

std::pair<Word, Word> examine_seed(Word seed, const Weights& weights,
                                  const std::vector<unsigned>& sorted_available,
                                  std::vector<unsigned char>& reached) {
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
    const auto left = build(root.left, weights, available, rng);
    const auto right = build(root.right, weights, available, rng);
    Word total = 0;
    Word extra = 0;
    join(*left, *right, root.digits, [&](unsigned i, unsigned j) {
        ++total;
        const Residue sum = left->values[i] + right->values[j];
        if (sum.low != 0 || sum.high % lower != 0) throw std::runtime_error("wrong root match");
        const unsigned residue = unsigned(sum.high / lower);
        if (reached[residue]) return;
        Residue reconstructed;
        PackedMask selected{};
        replay(*left, i, weights, available, site_labels, reconstructed, selected);
        replay(*right, j, weights, available, site_labels, reconstructed, selected);
        if (reconstructed.low != sum.low || reconstructed.high != sum.high)
            throw std::runtime_error("reconstruction mismatch");
        reached[residue] = 1;
        ++extra;
        std::cout.write(reinterpret_cast<const char*>(selected.data()), selected.size());
    });
    return {total, extra};
}
}

int main(int argc, char** argv) {
    try {
        if (argc < 3) throw std::runtime_error("pass the palette and one or more generator seeds");
        std::ios::sync_with_stdio(false);
        const auto weights = factorial_weights();
        verify_ordinary_anchors(weights);
        const auto available = available_offsets(argv[1]);
        std::vector<unsigned char> reached(upper);
        unsigned total_reached = 0;
        for (int i = 2; i < argc; ++i) {
            std::size_t parsed = 0;
            const std::string input(argv[i]);
            if (input.empty() || !std::all_of(input.begin(), input.end(), [](char ch) {
                    return '0' <= ch && ch <= '9';
                })) {
                throw std::runtime_error("invalid generator seed");
            }
            const Word seed = std::stoull(input, &parsed);
            if (parsed != input.size()) throw std::runtime_error("invalid generator seed");
            const auto [high_matches, extra] = examine_seed(seed, weights, available, reached);
            total_reached += extra;
            std::cerr << "seed " << seed << ": " << high_matches << " exact masks, "
                      << extra << " new residues, " << total_reached << '/' << upper << '\n';
            if (!std::cout) throw std::runtime_error("failed to write witness stream");
            if (total_reached == upper) return 0;
        }
        throw std::runtime_error("incomplete projected fibre");
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
