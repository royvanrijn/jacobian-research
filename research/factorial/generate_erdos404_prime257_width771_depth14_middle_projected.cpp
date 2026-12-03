#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

// Store the constant quotient and slope modulo p for the derivative-free join.
// ERDOS404_PROJECTED_EXTRA_DIGIT=1 retains the extra digit for the depth-15 bitmap.
// ERDOS404_FIRST_DEPTH15_CORE=1 packs the expanded join for N=257^15.
// In that build, ERDOS404_DEPTH15_AFFINE=1 retains the derivative.

namespace {
using Word = std::uint64_t;
using Wide = unsigned __int128;
using Index = std::uint32_t;
constexpr Word prime = 257;
#ifndef ERDOS404_PROJECTED_EXTRA_DIGIT
#define ERDOS404_PROJECTED_EXTRA_DIGIT 0
#endif
constexpr unsigned extra=ERDOS404_PROJECTED_EXTRA_DIGIT;
static_assert(extra<=1);
#ifndef ERDOS404_FIRST_DEPTH15_CORE
#define ERDOS404_FIRST_DEPTH15_CORE 0
#endif
constexpr bool first_depth15_core = ERDOS404_FIRST_DEPTH15_CORE;
#ifndef ERDOS404_DEPTH15_AFFINE
#define ERDOS404_DEPTH15_AFFINE 0
#endif
constexpr bool affine=ERDOS404_DEPTH15_AFFINE;
static_assert(!affine || first_depth15_core);
static_assert(!first_depth15_core || extra==1);
constexpr unsigned leaf_bits = first_depth15_core ? 15 : 14;
constexpr std::size_t join_cap = first_depth15_core ? 34'000'000 : 17'000'000;
constexpr std::size_t first_parent_cap = first_depth15_core ? 4'300'000 : 1'100'000;
constexpr std::array<unsigned,9> anchors{4,9,43,115,143,165,199,211,234};
constexpr Wide power(unsigned exponent) {
    Wide value = 1;
    for (unsigned j = 0; j < exponent; ++j) value *= prime;
    return value;
}

constexpr Wide quotient_order = power(14+extra);
struct Weight {
    Wide high;
    Word low;
    unsigned derivative;
};

Wide multiply_small(Wide value, unsigned factor) {
    Wide product=0;
    while (factor) {
        if (factor&1) product=(product+value)%quotient_order;
        value=(value+value)%quotient_order;
        factor>>=1;
    }
    return product;
}

std::vector<Weight> weights() {
    std::vector<Weight> values(prime);
    values[0] = {0, 1, 0};
    for (unsigned j = 1; j < prime; ++j) {
        const auto factor = 2*prime-j;
        const auto [high, low, derivative] = values[j-1];
        const auto product=low*factor;
        const Wide new_high=(multiply_small(high,factor)+product/prime)%quotient_order;
        const auto new_low=product%prime;
        values[j] = {(quotient_order-new_high-(new_low!=0))%quotient_order,
                     (prime-new_low)%prime,
                     unsigned((low+prime*prime-(factor%prime)*derivative)%prime)};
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
    Wide upper = 0;
    Word lower=0;
    unsigned derivative = 0;
    Index mask = 0;
    for (Index k = 1; k < result.list.size(); ++k) {
        const unsigned bit = std::countr_zero(k);
        const Index flag = Index{1} << bit;
        const auto [high, low, rate] = values[sites[offset+bit]];
        if (mask & flag) {
            upper += quotient_order-high-1;
            lower += prime-low;
            derivative += prime-rate;
        } else {
            upper += high;
            lower += low;
            derivative += rate;
        }
        if (lower>=prime) {lower-=prime;++upper;}
        upper%=quotient_order;
        if (derivative >= prime) derivative -= prime;
        mask ^= flag;
        if (negate) {
            result.list[k]={(prime-lower)%prime,(quotient_order-upper-(lower!=0))%quotient_order,
                            unsigned((prime-derivative)%prime),mask,0};
        } else {
            result.list[k]={lower,upper,derivative,mask,0};
        }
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

template<bool Affine>
auto first_depth15_point(Word quotient, unsigned derivative) {
    constexpr Word order = power(7);
    constexpr Word projection = power(3);
    constexpr Word unit=[] {
        Word value = order-2;
        for (unsigned j=1;j<prime;++j)
            value=Wide(value)*(order-3*prime+j)%order;
        return value;
    }();
    // Embed the second layer in the 771-term normalization before
    // evaluating its affine term at N=257^15. Its constant has guard p^9.
    const Word shift=Wide(unit)*quotient%order;
    const Word slope=(unit%prime)*derivative%prime;
    const Word label=(projection-shift%projection)%projection;
    if constexpr (Affine) {
        const Word high=shift/projection;
        return std::array<Index,3>{Index(label),Index(high),Index((slope<<1)|(high>>32))};
    } else {
        const Word value=(shift+power(6)*slope)%order;
        return (label<<33)|(value/projection);
    }
}

void generate(std::size_t cap, unsigned iterations, bool witness) {
    if (cap < 1 || cap > join_cap ||
        iterations < 1 || iterations > power(3)) {
        throw std::invalid_argument("Invalid second parent cap or batch count");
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
        first[j] = merge(leaves[2*j], leaves[2*j+1], prime, 0, power(14+extra), power(2),
                         false, first_parent_cap, j%2 != 0);
        std::cerr << "First parent " << j << ' ' << first[j].list.size() << '\n';
    }
    for (unsigned j = 0; j < second.size(); ++j) {
        second[j] = merge(first[2*j], first[2*j+1], power(2), 0, power(12+extra), power(3),
                          false, cap, j%2 != 0);
        std::cerr << "Second parent " << j << ' ' << second[j].list.size() << '\n';
    }

    std::vector<decltype(first_depth15_point<affine>(0,0))> packed_points;
    if constexpr (first_depth15_core) packed_points.reserve(1U<<20);
    const auto write_points = [&] {
        std::cout.write(reinterpret_cast<const char*>(packed_points.data()),
            packed_points.size()*sizeof(packed_points[0]));
        if (!std::cout) throw std::runtime_error("middle stream write failed");
        packed_points.clear();
    };
    Word seen = 0, emitted = 0;
    for (unsigned t = 0; t < iterations; ++t) {
        const Word right_target = t ? power(3)-t : 0;
        const auto left = merge(second[0], second[1], power(3), t, power(9+extra), power(3),
                                false, join_cap, false);
        const auto right = merge(second[2], second[3], power(3), right_target, power(9+extra), power(3),
                                 false, join_cap, true);
        join(left, right, power(3), 0, power(6+extra), [&](Wide q, unsigned derivative, Index a, Index b) {
            ++seen;
            if (!witness) {
                if constexpr (first_depth15_core) {
                    packed_points.push_back(first_depth15_point<affine>(Word(q),derivative));
                    if (packed_points.size()==packed_points.capacity()) write_points();
                } else {
                    const std::array<Word,2> item{Word(q),derivative};
                    std::cout.write(reinterpret_cast<const char*>(item.data()),sizeof(item));
                }
                if (seen<=5 || seen%100003==0) {
                    Mask mask{};
                    recover(left,a,sites,mask);
                    recover(right,b,sites,mask);
                    std::cerr << "Middle sample " << seen << ' ' << Word(q) << ' ' << derivative << ' ' << std::hex << mask.back();
                    for (auto k=mask.rbegin()+1;k!=mask.rend();++k) std::cerr << std::setfill('0') << std::setw(16) << *k;
                    std::cerr << std::dec << '\n';
                }
            } else if (q%prime==0) {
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
        if (!packed_points.empty()) write_points();
        std::cerr << "Batch " << t << ": third parents " << left.list.size() << '/' << right.list.size()
                  << ", cumulative root matches " << seen << ", emitted witnesses " << emitted << '\n';
    }
}
}

int main(int argc, char** argv) {
    static_assert(std::endian::native==std::endian::little);
    try {
        std::ios::sync_with_stdio(false);
        if (argc != 3 && (argc!=4 || std::string(argv[3])!="--witness"))
            throw std::invalid_argument("Expected second parent cap, batch count, and optional --witness");
        generate(std::stoull(argv[1]), std::stoul(argv[2]), argc==4);
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
