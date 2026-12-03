#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <unordered_map>
#include <vector>

namespace {
using Word = std::uint64_t;
constexpr Word p = 257;
constexpr Word coarse = p*p*p;
constexpr Word full = coarse*p;
constexpr Word internal = p*p;
constexpr std::array<unsigned,9> ordinary_anchors{4,9,43,115,143,165,199,211,234};
constexpr std::array<unsigned,3> reserved{0,1,256};

struct Entry {
    Word value;
    std::uint32_t mask;
};

struct Witness {
    Word value = 0;
    Word mask = 0;
    bool found = false;
};

using Catalogue = std::array<Witness,p>;
using Layer = std::array<Word,p>;

Layer actual_weights(Word boundary) {
    Layer layer{1};
    for (unsigned j = 1; j < p; ++j)
        layer[j] = Word(__uint128_t(layer[j-1])*(boundary-p+j)%full);
    return layer;
}

Layer specialized_weights() {
    Layer layer{1};
    for (unsigned j = 1; j < p; ++j) {
        const Word absolute = layer[j-1]*(p-j)%full;
        layer[j] = absolute == 0 ? 0 : full-absolute;
    }
    return layer;
}

std::vector<Entry> half_masks(const std::vector<Word>& weights,
                              unsigned begin, unsigned count) {
    std::vector<Entry> sums{{0,0}};
    sums.reserve(Word{1}<<count);
    for (unsigned j = 0; j < count; ++j) {
        const auto size = sums.size();
        for (std::size_t z = 0; z < size; ++z) {
            sums.push_back({(sums[z].value+weights[begin+j])%full,
                            sums[z].mask|(std::uint32_t{1}<<j)});
        }
    }
    return sums;
}

std::vector<Entry> sorted_right_half(const std::vector<Word>& weights) {
    auto right = half_masks(weights, 20, 20);
    std::sort(right.begin(), right.end(), [](const Entry& a, const Entry& b) {
        return a.value%coarse < b.value%coarse;
    });
    return right;
}

auto lower_endpoint(const std::vector<Entry>& right, Word low) {
    return std::lower_bound(right.begin(), right.end(), low,
                            [](const Entry& entry, Word limit) {
                                return entry.value%coarse < limit;
                            });
}

Witness join(const Entry& a, const Entry& b, unsigned half_size) {
    return {(a.value+b.value)%full, Word{a.mask}|(Word{b.mask}<<half_size), true};
}

Catalogue quadratic_tags(const std::vector<Word>& weights, Word factor) {
    const auto left = half_masks(weights, 0, 20);
    const auto right = sorted_right_half(weights);
    Catalogue result{};
    result[0].found = true;
    unsigned missing = p-1;
    Word joins = 0;
    const auto scan = [&](const Entry& a, Word begin, Word end) {
        for (auto it = lower_endpoint(right, begin);
             it != right.end() && it->value%coarse < end && missing; ++it) {
            ++joins;
            const auto candidate = join(a, *it, 20);
            const Word v = candidate.value%coarse;
            if (v >= p) throw std::runtime_error("Incorrect tag projection.");
            if (!result[v].found && candidate.value/coarse == factor*v*v%p) {
                result[v] = candidate;
                --missing;
            }
        }
    };
    for (const Entry& a : left) {
        const Word begin = (coarse-a.value%coarse)%coarse;
        const Word end = begin+p;
        scan(a, begin, std::min(end, coarse));
        if (end > coarse) scan(a, 0, end-coarse);
        if (!missing) break;
    }
    if (missing) throw std::runtime_error("A quadratic tag is missing.");
    std::cout << "Tag " << factor << ": " << p << " values, "
              << joins << " visited joins\n";
    return result;
}

Catalogue prefix(const std::vector<Word>& weights, Word stride) {
    const auto left = half_masks(weights, 0, 15);
    const auto right = half_masks(weights, 15, 15);
    std::unordered_map<Word,Entry> index;
    index.reserve(right.size());
    for (const auto& b : right) index.try_emplace(b.value%coarse, b);
    Catalogue result{};
    result[0].found = true;
    for (Word v = 1; v < p; ++v) {
        const Word target = v*stride;
        for (const auto& a : left) {
            const auto it = index.find((target+coarse-a.value%coarse)%coarse);
            if (it == index.end()) continue;
            result[v] = join(a, it->second, 15);
            break;
        }
        if (!result[v].found) throw std::runtime_error("A prefix value is missing.");
    }
    std::cout << "Prefix stride " << stride << ": " << p-1
              << " nonzero projected values\n";
    return result;
}

Catalogue fine_palette(const std::vector<Word>& weights) {
    const auto left = half_masks(weights, 0, 20);
    const auto right = sorted_right_half(weights);
    Catalogue result{};
    result[0].found = true;
    unsigned missing = p-2;
    Word joins = 0;
    for (const Entry& a : left) {
        const Word low = (coarse-a.value%coarse)%coarse;
        for (auto it = lower_endpoint(right, low);
             it != right.end() && it->value%coarse == low && missing; ++it) {
            ++joins;
            const auto candidate = join(a, *it, 20);
            const Word digit = candidate.value/coarse;
            if (digit != p-1 && !result[digit].found) {
                result[digit] = candidate;
                --missing;
            }
        }
        if (!missing) break;
    }
    if (missing) throw std::runtime_error("The fine palette is missing a required shift.");
    std::cout << "Fine palette: " << p-1 << " shifts, "
              << joins << " visited joins\n";
    return result;
}

template <Word modulus>
Word support_size(const std::vector<Word>& weights) {
    std::vector<Word> bits((modulus+63)/64), shifted(bits.size());
    bits[0] = 1;
    for (Word weight : weights) {
        const Word shift = weight%modulus;
        if (shift == 0) continue;
        const Word left_words = shift/64, right_words = (modulus-shift)/64;
        const unsigned left_bits = shift%64, right_bits = (modulus-shift)%64;
        for (Word i = 0; i < bits.size(); ++i) {
            Word value = bits[i];
            if (i >= left_words) value |= bits[i-left_words]<<left_bits;
            if (left_bits && i > left_words)
                value |= bits[i-left_words-1]>>(64-left_bits);
            if (i+right_words < bits.size()) value |= bits[i+right_words]>>right_bits;
            if (right_bits && i+right_words+1 < bits.size())
                value |= bits[i+right_words+1]<<(64-right_bits);
            shifted[i] = value;
        }
        shifted.back() &= (Word{1}<<(modulus%64))-1;
        bits.swap(shifted);
    }
    Word occupied = 0;
    for (Word word : bits) occupied += std::popcount(word);
    return occupied;
}

void replay(const std::vector<Word>& weights, const Catalogue& catalogue,
            unsigned required = p) {
    for (unsigned v = 0; v < required; ++v) {
        const auto& witness = catalogue[v];
        if (!witness.found || witness.mask>>weights.size())
            throw std::runtime_error("A witness uses an invalid mask.");
        Word sum = 0;
        for (unsigned i = 0; i < weights.size(); ++i) {
            if ((witness.mask>>i)&1) sum = (sum+weights[i])%full;
        }
        if (sum != witness.value) throw std::runtime_error("A literal mask failed replay.");
    }
}

void check_differences(const Catalogue& tags_a, const Catalogue& tags_b,
                       const Catalogue& interval, const Catalogue& grid) {
    const auto lift = [&](Word u, int v) {
        if (u < p) return (interval[u].value+tags_a[v].value)%full;
        if (u%p == 0) return (grid[u/p].value+tags_b[v].value)%full;
        throw std::runtime_error("An internal prefix point is unavailable.");
    };
    for (Word delta = 1; delta < coarse; ++delta) {
        const int e = int(delta%p);
        const int low = e <= int(p/2) ? e : e-int(p);
        const int start = std::max(0,-low);
        const Word inner = Word(std::int64_t(delta+coarse)-low)/p%internal;
        Word u = 0, w = 0;
        if (inner != 0) {
            const Word j = std::min(inner,internal-inner);
            u = p*((j+p-1)/p);
            w = u-j;
            if (j != inner) std::swap(u,w);
        }
        const Word first = (lift(u,start+low)+full-lift(w,start))%full;
        bool doubled = false;
        for (int v = start+1; v < start+3; ++v) {
            const Word z = (lift(u,v+low)+full-lift(w,v))%full;
            if (z%coarse != delta || first%coarse != delta)
                throw std::runtime_error("A witness has the wrong projected difference.");
            doubled |= z != first;
        }
        if (!doubled) throw std::runtime_error("A difference was not doubled.");
    }
    std::cout << "All " << coarse-1 << " nonzero directions have doubled fine lifts.\n";
}

void check_overlapping_differences(const Layer& layer,
                                   const std::vector<unsigned>& available) {
    constexpr unsigned group_count = 5;
    std::array<std::vector<Word>, group_count> anchors;
    std::vector<Word> weights;
    for (unsigned rank = 0; rank < available.size(); ++rank) {
        if (176 <= rank && rank < 216) continue;
        const Word weight = layer[available[rank]];
        anchors[weights.size()%group_count].push_back(weight);
        weights.push_back(weight);
    }
    for (const auto& group : anchors) {
        if (group.size() != 41 || support_size<coarse>(group) != coarse)
            throw std::runtime_error("An overlapping anchor group omits a label.");
    }

    std::vector<Word> sums{0};
    for (unsigned i = 0; i < weights.size(); ++i) {
        sums.push_back(weights[i]);
        for (unsigned j = i+1; j < weights.size(); ++j)
            sums.push_back((weights[i]+weights[j])%full);
    }
    const auto physical_masks = sums.size();
    std::sort(sums.begin(), sums.end());
    sums.erase(std::unique(sums.begin(), sums.end()), sums.end());
    constexpr std::uint16_t unseen = p, doubled = p+1;
    std::vector<std::uint16_t> first(coarse/2+1, unseen);
    Word visits = 0;
    for (auto i = sums.begin(); i != sums.end(); ++i) {
        for (auto j = i+1; j != sums.end(); ++j) {
            ++visits;
            const Word delta = *j-*i;
            Word low = delta%coarse;
            Word high = delta/coarse;
            if (low == 0) continue;
            if (low > coarse/2) {
                low = coarse-low;
                high = p-1-high;
            }
            auto& tag = first[low];
            if (tag == unseen) tag = std::uint16_t(high);
            else if (tag != high) tag = doubled;
        }
    }
    if (!std::all_of(first.begin()+1, first.end(),
                     [](auto tag) { return tag == doubled; }))
        throw std::runtime_error("An overlapping difference direction is not doubled.");
    const auto repair_offset = ordinary_anchors.front();
    if (layer[repair_offset]%coarse == 0)
        throw std::runtime_error("The overlapping repair has zero coarse shift.");
    std::cout << "Shared anchor sites: five 41-site covers, "
              << physical_masks << " masks of size at most two, " << sums.size()
              << " full values, " << visits << " unordered pairs. All " << coarse-1
              << " nonzero directions doubled. Repair offset " << repair_offset << ".\n";
}
}

int main() {
    const Layer layer = actual_weights(full);
    if (layer != specialized_weights() || layer != actual_weights(p*full))
        throw std::runtime_error("Specialization disagrees with literal boundary products.");
    std::vector<Word> ordinary_weights;
    std::vector<unsigned> available;
    for (unsigned j = 0; j < p; ++j) {
        if (std::binary_search(ordinary_anchors.begin(), ordinary_anchors.end(), j))
            ordinary_weights.push_back(layer[j]);
        else if (!std::binary_search(reserved.begin(), reserved.end(), j))
            available.push_back(j);
    }
    if (ordinary_weights.size() != ordinary_anchors.size() || available.size() != 245
        || support_size<p>(ordinary_weights) != p)
        throw std::runtime_error("An ordinary anchor or reserved site is incorrect.");
    std::array<bool,p> used{};
    const auto pool = [&](unsigned begin, unsigned end) {
        std::vector<Word> weights;
        for (unsigned rank = begin; rank < end; ++rank) {
            const auto offset = available.at(rank);
            if (used[offset]) throw std::runtime_error("The pools overlap.");
            used[offset] = true;
            weights.push_back(layer[offset]);
        }
        return weights;
    };
    const auto weights_a = pool(0,40), weights_b = pool(40,80);
    const auto weights_c = pool(80,110), weights_d = pool(110,140);
    const auto anchors = pool(140,176), palette_sites = pool(176,216);
    const auto final_shift = pool(216,217);
    if (final_shift.front()%coarse == 0)
        throw std::runtime_error("The final shift fixes every coarse label.");
    std::cout << "Literal products checked at " << full << " and " << p*full
              << "; the disjoint pools avoid the nine ordinary anchors and three reserved sites.\n";

    const auto tags_a = quadratic_tags(weights_a,1), tags_b = quadratic_tags(weights_b,2);
    const auto interval = prefix(weights_c,p), grid = prefix(weights_d,p*p);
    replay(weights_a,tags_a);
    replay(weights_b,tags_b);
    replay(weights_c,interval);
    replay(weights_d,grid);
    const Word occupied = support_size<coarse>(anchors);
    if (occupied != coarse) throw std::runtime_error("The coarse anchor cover has a hole.");
    std::cout << "Coarse cover: " << occupied << " residues\n";
    const auto palette = fine_palette(palette_sites);
    replay(palette_sites,palette,p-1);
    check_differences(tags_a,tags_b,interval,grid);
    std::cout << "Disjoint repair: offset " << available[216] << " shifts the coarse label by "
              << final_shift.front()%coarse << ".\n";
    check_overlapping_differences(layer, available);
}
