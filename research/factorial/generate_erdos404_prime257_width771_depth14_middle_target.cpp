#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

// Reconstruct middle masks only when the projected label matches an early mask.

namespace {
using Word = std::uint64_t;
using Wide = unsigned __int128;
using Index = std::uint32_t;
constexpr Word prime = 257;
constexpr unsigned leaf_bits = 14;
constexpr std::array<unsigned,9> anchors{4,9,43,115,143,165,199,211,234};
constexpr Wide power(unsigned exponent) {
    Wide value = 1;
    for (unsigned j = 0; j < exponent; ++j) value *= prime;
    return value;
}

constexpr Wide modulus = power(14);
struct Weight {
    Wide value;
    unsigned derivative;
};

std::vector<Weight> weights() {
    std::vector<Weight> values(prime);
    values[0] = {1, 0};
    for (unsigned j = 1; j < prime; ++j) {
        const auto factor = 2*prime-j;
        const auto [value, derivative] = values[j-1];
        const Wide magnitude = value*factor % modulus;
        values[j] = {magnitude ? modulus-magnitude : 0,
                     unsigned((value % prime + prime*prime - (factor % prime)*derivative) % prime)};
    }
    return values;
}

struct Entry {
    Word key;
    Wide high;
    unsigned derivative;
    Index left, right;
    bool operator<(const Entry& other) const {
        return std::tie(key, high, derivative, left, right) <
               std::tie(other.key, other.high, other.derivative, other.left, other.right);
    }
};

struct Group {
    std::vector<Entry> list;
    const Group *left = nullptr, *right = nullptr;
    unsigned offset = 0;
};

Entry entry(Wide value, unsigned derivative, Index left, Index right,
            Word low, bool attach_derivative) {
    const Word key = value % low;
    return {attach_derivative ? key*prime+derivative : key, value / low, derivative, left, right};
}

Group leaf(const std::vector<unsigned>& sites, const std::vector<Weight>& values,
           unsigned offset, bool negate) {
    Group result;
    result.offset = offset;
    result.list.resize(1U << leaf_bits);
    Wide residue = 0;
    unsigned derivative = 0;
    Index mask = 0;
    for (Index k = 1; k < result.list.size(); ++k) {
        const unsigned bit = std::countr_zero(k);
        const Index flag = Index{1} << bit;
        const auto [value, rate] = values[sites[offset+bit]];
        if (mask & flag) {
            residue += modulus-value;
            derivative += prime-rate;
        } else {
            residue += value;
            derivative += rate;
        }
        if (residue >= modulus) residue -= modulus;
        if (derivative >= prime) derivative -= prime;
        mask ^= flag;
        result.list[k] = entry(negate && residue ? modulus-residue : residue,
                              negate && derivative ? prime-derivative : derivative,
                              mask, 0, prime, false);
    }
    std::sort(result.list.begin(), result.list.end());
    return result;
}

template<class Take>
bool join(const Group& left, const Group& right, Word low, Word target,
          Wide high_order, Take take) {
    const auto& a = left.list;
    const auto& b = right.list;
    // At a nonzero target, the wraparound portion subtracts one high unit.
    const auto pass = [&](Word first, Word last, Word right_first, unsigned borrow) {
        const auto at = [](const std::vector<Entry>& list, Word key) {
            return std::lower_bound(list.begin(),list.end(),key,
                                    [](const Entry& e, Word k) { return e.key < k; })-list.begin();
        };
        auto i = at(a, first);
        auto j = at(b, right_first);
        while (i < static_cast<std::ptrdiff_t>(a.size()) && a[i].key < last &&
               j < static_cast<std::ptrdiff_t>(b.size())) {
            const auto key = a[i].key;
            const auto wanted = (key+low-target)%low;
            if (wanted < b[j].key) {
                ++i;
                continue;
            }
            if (wanted > b[j].key) {
                ++j;
                continue;
            }
            const auto start_j = j;
            do { ++j; } while (j < static_cast<std::ptrdiff_t>(b.size()) && b[j].key == wanted);
            do {
                for (auto k = start_j; k < j; ++k) {
                    Wide q = a[i].high+high_order-b[k].high-borrow;
                    if (q >= high_order) q -= high_order;
                    const unsigned derivative = (a[i].derivative+prime-b[k].derivative)%prime;
                    if (!take(q, derivative, i, k)) return false;
                }
                ++i;
            } while (i < static_cast<std::ptrdiff_t>(a.size()) && a[i].key == key);
        }
        return true;
    };
    return pass(target, low, 0, 0) && (!target || pass(0, target, low-target, 1));
}

Group merge(const Group& left, const Group& right, Word low, Word target,
            Wide high_order, Word next_low, bool next_guard,
            std::size_t cap, bool negate) {
    Group result;
    result.left = &left;
    result.right = &right;
    result.list.reserve(cap);
    join(left, right, low, target, high_order, [&](Wide q, unsigned derivative, Index a, Index b) {
        if (negate) {
            q = (high_order-q-(target!=0)) % high_order;
            if (derivative) derivative = prime-derivative;
        }
        result.list.push_back(entry(q,derivative,a,b,next_low,next_guard));
        return result.list.size() < cap;
    });
    std::sort(result.list.begin(), result.list.end());
    return result;
}

using Mask = std::array<Word,5>;
void recover(const Group& group, Index at, const std::vector<unsigned>& sites, Mask& mask) {
    const auto& record = group.list[at];
    if (group.left) {
        recover(*group.left, record.left, sites, mask);
        recover(*group.right, record.right, sites, mask);
        return;
    }
    for (unsigned j = 0; j < leaf_bits; ++j) {
        if ((record.left >> j) & 1) {
            const auto pos = sites[group.offset+j];
            mask[pos/64] |= Word{1} << (pos%64);
        }
    }
}

constexpr Word projection=power(4);
constexpr Word embedding_unit() {
    Word unit=projection-2;
    for (unsigned j=1;j<prime;++j) unit=Wide(unit)*(projection-3*prime+j)%projection;
    return unit;
}
constexpr Word unit=embedding_unit();

std::vector<Word> early_matches(const char* path) {
    std::ifstream input(path,std::ios::binary);
    if (!input) throw std::runtime_error("Missing early input");
    std::vector<Word> flags((projection+63)/64);
    std::array<Word,2> pair;
    Word n=0,distinct=0;
    while (input.read(reinterpret_cast<char*>(pair.data()),sizeof(pair))) {
        const Word a=pair[0]%projection;
        const Word t=a?projection-a:0;
        auto& word=flags[t/64];
        const Word bit=Word{1}<<(t%64);
        distinct+=(word&bit)==0;
        word|=bit;
        ++n;
    }
    if (input.gcount()) throw std::runtime_error("Incomplete early input");
    std::cerr << n << " early points enable " << distinct << " projected labels\n";
    return flags;
}

void generate(std::size_t cap, unsigned iterations, const std::vector<Word>& wanted) {
    if (cap < 1 || cap > 17'000'000 ||
        iterations < 1 || iterations > power(3)) {
        throw std::invalid_argument("Depth must be 9 or 10, with a positive bounded cap and batch count");
    }
    std::vector<unsigned> sites;
    for (unsigned j = 0; j < prime; ++j) {
        if (std::find(anchors.begin(), anchors.end(), j) == anchors.end()) sites.push_back(j);
    }
    const auto values = weights();
    std::array<Group,16> leaves;
    std::array<Group,8> first;
    std::array<Group,4> second;
    for (unsigned j = 0; j < leaves.size(); ++j) {
        leaves[j] = leaf(sites, values, leaf_bits*j, j%2 != 0);
    }
    for (unsigned j = 0; j < first.size(); ++j) {
        first[j] = merge(leaves[2*j], leaves[2*j+1], prime, 0, power(13), power(2),
                         false, 1'100'000, j%2 != 0);
        std::cerr << "First parent " << j << ' ' << first[j].list.size() << '\n';
    }
    for (unsigned j = 0; j < second.size(); ++j) {
        second[j] = merge(first[2*j], first[2*j+1], power(2), 0, power(11), power(3),
                          false, cap, j%2 != 0);
        std::cerr << "Second parent " << j << ' ' << second[j].list.size() << '\n';
    }

    Word seen = 0, emitted = 0;
    for (unsigned t = 0; t < iterations; ++t) {
        const Word right_target = t ? power(3)-t : 0;
        const auto left = merge(second[0], second[1], power(3), t, power(8), power(3),
                                false, 17'000'000, false);
        const auto right = merge(second[2], second[3], power(3), right_target, power(8), power(3),
                                 false, 17'000'000, true);
        join(left, right, power(3), 0, power(5), [&](Wide q, unsigned, Index a, Index b) {
            ++seen;
            const Word projected=Wide(unit)*q%projection;
            if ((wanted[projected/64]>>(projected%64))&1) {
                Mask mask{};
                recover(left,a,sites,mask);
                recover(right,b,sites,mask);
                std::cout << std::hex << mask.back();
                for (auto k=mask.rbegin()+1;k!=mask.rend();++k) std::cout << std::setfill('0') << std::setw(16) << *k;
                std::cout << '\n';
                ++emitted;
            }
            return true;
        });
        std::cerr << "Batch " << t << ": third parents " << left.list.size() << '/' << right.list.size()
                  << ", cumulative root matches " << seen << ", emitted witnesses " << emitted << '\n';
    }
}
}

int main(int argc, char** argv) {
    static_assert(std::endian::native==std::endian::little);
    try {
        std::ios::sync_with_stdio(false);
        if (argc!=4) throw std::invalid_argument("Expected second parent cap, batch count, and early points");
        const auto wanted=early_matches(argv[3]);
        generate(std::stoull(argv[1]), std::stoul(argv[2]), wanted);
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
