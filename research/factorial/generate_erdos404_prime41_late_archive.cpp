#include "erdos404_prime41_size12_weights.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
constexpr unsigned sites_per_layer = p - anchor_offsets.size();
constexpr unsigned local_width = 3*p;
constexpr Word modulus = powers[8];
constexpr Word child_cut = powers[2];
constexpr Word root_period = modulus/child_cut;
constexpr unsigned left_sites = 38;
constexpr unsigned right_sites = 2*sites_per_layer-left_sites;

struct Entry {
    Word key;
    Word mask;
    auto operator<=>(const Entry&) const = default;
};

using Buckets = std::array<std::vector<Entry>, child_cut>;

std::vector<Entry> leaf(const std::vector<unsigned>& sites, const std::array<Word, local_width>& weights,
                        unsigned start, unsigned stop, bool inverse) {
    const unsigned size = 1U << (stop-start);
    std::vector<Entry> result(size);
    for (unsigned i = 1; i < size; ++i) {
        const unsigned bit = std::countr_zero(i);
        const Word next = result[i&(i-1)].key + weights[sites[start+bit]];
        result[i] = {next < modulus ? next : next-modulus, i};
    }
    // The low guard is the primary sort key; the remaining value is
    // available for the following join.
    for (auto& entry : result) {
        if (inverse && entry.key) entry.key = modulus-entry.key;
        const Word high = entry.key/child_cut;
        entry.key = (entry.key%child_cut)*root_period+high;
    }
    std::sort(result.begin(), result.end());
    return result;
}

template<typename Callback>
void join(const std::vector<Entry>& a, const std::vector<Entry>& b, Word radix, Callback cb) {
    std::size_t i = 0, j = 0;
    while (i < a.size() && j < b.size()) {
        const Word x = a[i].key/radix, y = b[j].key/radix;
        if (x < y) { ++i; continue; }
        if (x > y) { ++j; continue; }
        std::size_t i_end = i+1, j_end = j+1;
        while (i_end < a.size() && a[i_end].key/radix == x) ++i_end;
        while (j_end < b.size() && b[j_end].key/radix == x) ++j_end;
        for (auto u = i; u < i_end; ++u) {
            for (auto v = j; v < j_end; ++v) cb(a[u], b[v]);
        }
        i = i_end;
        j = j_end;
    }
}

template<unsigned site_count>
Buckets child(const std::vector<unsigned>& sites, const std::array<Word, local_width>& weights,
              unsigned offset, bool inverse, unsigned effective_cut) {
    constexpr unsigned half = site_count/2;
    const auto a = leaf(sites, weights, offset, offset+half, false);
    const auto b = leaf(sites, weights, offset+half, offset+site_count, true);
    Buckets result;
    const Word estimate = (Word(1) << site_count) / effective_cut;
    for (auto& bucket : result) bucket.reserve((estimate/child_cut)*11/10);
    Word count = 0;
    join(a, b, root_period, [&](const Entry& x, const Entry& y) {
        const Word high_x = x.key%root_period, high_y = y.key%root_period;
        Word key = (high_x >= high_y) ? high_x-high_y : root_period+high_x-high_y;
        if (inverse && key) key = root_period-key;
        result[key%child_cut].push_back({key/child_cut, x.mask|(y.mask<<half)});
        ++count;
    });
    std::cerr << "Retained " << count << " masks on " << site_count << " sites at the p^2 guard.\n";
    return result;
}

std::string encode(Word a, Word b, const std::vector<unsigned>& sites) {
    std::array<unsigned, (2*p+3)/4> digits{};
    const auto mark = [&](Word mask, unsigned start) {
        while (mask) {
            const unsigned site = sites[start+std::countr_zero(mask)];
            digits[site/4] |= 1U << (site%4);
            mask &= mask-1;
        }
    };
    mark(a, 0);
    mark(b, left_sites);
    std::string result;
    constexpr char alphabet[] = "0123456789abcdef";
    for (auto it = digits.rbegin(); it != digits.rend(); ++it) result += alphabet[*it];
    return result + '\n';
}
}

int main(int argc, char** argv) {
    try {
        if (argc > 2) throw std::runtime_error("pass an optional nonzero shuffle seed");
        const unsigned seed = (argc == 2) ? std::stoul(argv[1]) : 0;
        std::vector<unsigned> sites;
        for (unsigned i = 0; i < 2*p; ++i) {
            if (std::find(anchor_offsets.begin(), anchor_offsets.end(), i%p) == anchor_offsets.end()) {
                sites.push_back(i);
            }
        }
        if (seed != 0) {
            std::mt19937 rng(seed);
            std::shuffle(sites.begin()+sites_per_layer, sites.end(), rng);
        }
        std::array<Word, local_width> weights{1};
        for (unsigned i = 1; i < local_width; ++i) {
            const Word next = weights[i-1]*(local_width-i)%modulus;
            weights[i] = next ? modulus-next : 0;
        }
        auto left = child<left_sites>(sites, weights, 0, false, child_cut);
        auto right = child<right_sites>(sites, weights, left_sites, true, p);
        Word count = 0;
#ifdef _OPENMP
        #pragma omp parallel for ordered schedule(dynamic) reduction(+:count)
#endif
        for (unsigned i = 0; i < child_cut; ++i) {
            std::sort(left[i].begin(), left[i].end());
            std::sort(right[i].begin(), right[i].end());
            std::string buffered;
            join(left[i], right[i], 1, [&](const Entry& a, const Entry& b) {
                buffered += encode(a.mask, b.mask, sites);
                ++count;
            });
#ifdef _OPENMP
            #pragma omp ordered
#endif
            std::cout << buffered;
        }
        std::cerr << "Emitted " << count << " masks at the p^8 guard.\n";
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
