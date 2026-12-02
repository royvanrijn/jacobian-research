#include <algorithm>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <set>
#include <stdexcept>
#include <vector>

namespace {
using Word = std::uint64_t;
using Wide = unsigned __int128;

std::vector<unsigned> layer_weights(unsigned p) {
    std::vector<unsigned> weights(p, 1);
    const unsigned modulus = p*p*p;
    for (unsigned j = 1; j < p; ++j) {
        weights[j] = Word(weights[j-1])*j % modulus;
    }
    return weights;
}

void check_anchors(const std::vector<unsigned>& anchors, const std::vector<unsigned>& weights, unsigned p) {
    std::vector<bool> support(p);
    support[0] = true;
    for (unsigned j : anchors) {
        auto old = support;
        for (unsigned x = 0; x < p; ++x) {
            const unsigned y = (x+weights[j])%p;
            support[y] = support[y] || old[x];
        }
    }
    if (std::count(support.begin(), support.end(), true) != p) {
        throw std::runtime_error("ordinary layer does not cover");
    }
}

struct Profile {
    unsigned largest, zero, distinct;
    Word full_collision, coarse_collision;
};

Profile profile(const std::vector<unsigned>& sites, const std::vector<unsigned>& weights, unsigned p) {
    const unsigned high = p*p;
    const unsigned full = high*p;
    if (sites.size() >= 32) throw std::runtime_error("collision counts exceed the word budget");
    std::vector<Word> counts(full), merged(full);
    counts[0] = 1;
    for (unsigned site : sites) {
        const unsigned shift = weights[site];
        for (unsigned x = 0; x < shift; ++x) {
            merged[x] = counts[x]+counts[x+full-shift];
        }
        for (unsigned x = shift; x < full; ++x) {
            merged[x] = counts[x]+counts[x-shift];
        }
        counts.swap(merged);
    }
    std::vector<Word> coarse(p);
    std::vector<unsigned> sizes(p);
    std::vector<std::vector<Word>> supports(p, std::vector<Word>((high+63)/64));
    Word full_collision = 0, coarse_collision = 0;
    for (unsigned x = 0; x < full; ++x) {
        const Word multiplicity = counts[x];
        if (!multiplicity) continue;
        const unsigned b = x%p, digit = x/p;
        ++sizes[b];
        coarse[b] += multiplicity;
        full_collision += multiplicity*multiplicity;
        supports[b][digit/64] |= Word(1) << (digit%64);
    }
    for (Word n : coarse) coarse_collision += n*n;
    if (std::accumulate(coarse.begin(), coarse.end(), Word(0)) != (Word(1)<<sites.size())) {
        throw std::runtime_error("lost masks in exact convolution");
    }
    std::set<std::vector<Word>> distinct(supports.begin(), supports.end());
    distinct.erase(std::vector<Word>((high+63)/64));
    return {*std::max_element(sizes.begin(), sizes.end()), sizes[0], unsigned(distinct.size()),
            full_collision, coarse_collision};
}

void check(unsigned p, const std::vector<unsigned>& anchors) {
    const auto weights = layer_weights(p);
    check_anchors(anchors, weights, p);
    std::vector<unsigned> free;
    for (unsigned j = 0; j < p; ++j) {
        if (std::find(anchors.begin(), anchors.end(), j) == anchors.end()) free.push_back(j);
    }
    const unsigned quota = std::min<unsigned>(free.size()/2, 29);
    std::cout << "p=" << p << ", " << anchors.size() << " anchors, two reservoirs of "
              << quota << " sites\n";
    for (bool alternate : {true, false}) {
        std::vector<unsigned> b, c;
        for (unsigned j = 0; j < quota; ++j) {
            b.push_back(free[alternate ? 2*j : j]);
            c.push_back(free[alternate ? 2*j+1 : quota+j]);
        }
        const auto first = profile(b, weights, p), second = profile(c, weights, p);
        std::cout << (alternate ? "alternating" : "contiguous") << '\n';
        for (const auto& stats : {first, second}) {
            std::cout << "  max " << stats.largest << ", zero " << stats.zero
                      << ", distinct nonempty supports " << stats.distinct
                      << ", collision ratio " << stats.full_collision
                      << '/' << stats.coarse_collision
                      << ", p^2 R=" << double(p*p)*stats.full_collision/stats.coarse_collision
                      << '\n';
        }
        const bool density = first.largest+second.largest > p*p;
        const auto passes = [&](const Profile& data) {
            return Wide(p*p)*data.full_collision < Wide(2)*data.coarse_collision;
        };
        std::cout << "  high-support test " << (density ? "passes" : "inconclusive")
                  << ", symmetric collision test "
                  << (passes(first) && passes(second) ? "passes" : "inconclusive") << '\n';
        if (alternate && !density) throw std::runtime_error("candidate split loses coverage");
    }
}
}

int main() {
    check(41, {0, 2, 3, 4, 5, 10});
    check(101, {6, 7, 27, 33, 55, 59, 63});
    check(257, {4, 9, 43, 115, 143, 165, 199, 211, 234});
}
