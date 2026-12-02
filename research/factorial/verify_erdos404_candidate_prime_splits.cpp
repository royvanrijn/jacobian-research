#include <algorithm>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <set>
#include <stdexcept>
#include <utility>
#include <vector>

namespace {
using Word = std::uint64_t;
using Wide = unsigned __int128;

std::vector<unsigned> layer_weights(unsigned p) {
    std::vector<unsigned> weights(p, 1);
    const unsigned modulus = p*p*p;
    for (unsigned j = 1; j < p; ++j) {
        // The boundary is zero modulo p^3 and the window begins at N-p.
        weights[j] = Word(weights[j-1])*(modulus+j-p) % modulus;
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
    std::vector<unsigned> fibre_sizes;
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
            full_collision, coarse_collision, std::move(sizes)};
}

std::vector<std::vector<unsigned>> partition(
    const std::vector<unsigned>& sites, unsigned families, unsigned quota, bool alternate
) {
    if (families*quota > sites.size()) throw std::runtime_error("insufficient sites");
    std::vector<std::vector<unsigned>> groups(families);
    for (unsigned i = 0; i < families; ++i) {
        for (unsigned j = 0; j < quota; ++j) {
            groups[i].push_back(sites[alternate ? families*j+i : quota*i+j]);
        }
    }
    return groups;
}

void check_many(const std::vector<unsigned>& sites, const std::vector<unsigned>& weights,
                unsigned p, unsigned families, unsigned quota) {
    const unsigned high = p*p;
    const unsigned threshold = p+families-2;
    std::cout << families << " reservoirs of " << quota << " sites at p=" << p << '\n';
    for (bool alternate : {true,false}) {
        bool collision = true;
        unsigned good_increment = 0;
        unsigned best_sum = 0;
        bool nonempty = true;
        std::cout << (alternate ? "alternating\n" : "contiguous\n");
        for (const auto& group : partition(sites,families,quota,alternate)) {
            const auto stats = profile(group,weights,p);
            const auto good = std::count_if(stats.fibre_sizes.begin(),stats.fibre_sizes.end(),
                [&](unsigned size) { return families*size > p*threshold; });
            nonempty &= good != 0;
            if (good) good_increment += good-1;
            best_sum += stats.largest;
            collision &= Wide(threshold)*high*stats.full_collision <
                Wide(families)*p*stats.coarse_collision;
            std::cout << "  max " << stats.largest << ", good labels " << good
                      << ", p^2 R=" << double(high)*stats.full_collision/stats.coarse_collision
                      << '\n';
        }
        std::cout << "  largest-support sum " << best_sum
                  << ", symmetric collision test " << (collision ? "passes" : "inconclusive")
                  << ", good-class coarse test "
                  << (nonempty && good_increment >= p-1 ? "passes" : "inconclusive")
                  << '\n';
    }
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
        const auto groups = partition(free,2,quota,alternate);
        const auto first = profile(groups[0], weights, p), second = profile(groups[1], weights, p);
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
    if (p == 101) {
        check_many(free,weights,p,4,19);
        check_many(free,weights,p,4,23);
    }
    if (p == 257) {
        check_many(free,weights,p,10,21);
        check_many(free,weights,p,10,24);
    }
}
}

int main() {
    std::cout << std::fixed << std::setprecision(6);
    check(41, {0, 2, 3, 4, 5, 10});
    check(101, {6, 7, 27, 33, 55, 59, 63});
    check(257, {4, 9, 43, 115, 143, 165, 199, 211, 234});
}
