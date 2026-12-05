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
// ERDOS404_FIRST_DEPTH16_CORE=1 with EXTRA_DIGIT=2 evaluates at N=257^16*u.
// ERDOS404_DEPTH16_PARAMETER selects u and defaults to 1.
// ERDOS404_DEPTH16_STABLE_MIDS=1 keeps capped physical mask order independent of u.

namespace {
using Word = std::uint64_t;
using Wide = unsigned __int128;
using Index = std::uint32_t;
constexpr Word prime = 257;
#ifndef ERDOS404_PROJECTED_EXTRA_DIGIT
#define ERDOS404_PROJECTED_EXTRA_DIGIT 0
#endif
constexpr unsigned extra=ERDOS404_PROJECTED_EXTRA_DIGIT;

#ifndef ERDOS404_FIRST_DEPTH15_CORE
#define ERDOS404_FIRST_DEPTH15_CORE 0
#endif
constexpr bool first_depth15_core = ERDOS404_FIRST_DEPTH15_CORE;
#ifndef ERDOS404_DEPTH15_AFFINE
#define ERDOS404_DEPTH15_AFFINE 0
#endif
constexpr bool affine=ERDOS404_DEPTH15_AFFINE;
#ifndef ERDOS404_FIRST_DEPTH16_CORE
#define ERDOS404_FIRST_DEPTH16_CORE 0
#endif
#ifndef ERDOS404_DEPTH16_PARAMETER
#define ERDOS404_DEPTH16_PARAMETER 1
#endif
constexpr unsigned depth16_parameter=ERDOS404_DEPTH16_PARAMETER;
static_assert(depth16_parameter < 257*257);
#ifndef ERDOS404_DEPTH16_STABLE_MIDS
#define ERDOS404_DEPTH16_STABLE_MIDS 0
#endif
constexpr bool stable_mids=ERDOS404_DEPTH16_STABLE_MIDS;
constexpr bool depth16=ERDOS404_FIRST_DEPTH16_CORE;
static_assert(!stable_mids || depth16);
constexpr bool expanded_core=first_depth15_core||depth16;
static_assert(!affine || first_depth15_core);
static_assert(!first_depth15_core || extra==1);
static_assert(depth16 ? extra==2 && !first_depth15_core : extra<=1);
constexpr unsigned leaf_bits = expanded_core ? 15 : 14;
constexpr std::size_t join_cap = expanded_core ? 34'000'000 : 17'000'000;
constexpr std::size_t first_parent_cap = expanded_core ? 4'300'000 : 1'100'000;
constexpr std::array<unsigned,9> anchors{4,9,43,115,143,165,199,211,234};
constexpr Wide power(unsigned exponent) {
    Wide value = 1;
    for (unsigned j = 0; j < exponent; ++j) value *= prime;
    return value;
}

#if ERDOS404_FIRST_DEPTH16_CORE
// The local modulus is p^17. In the first stage use two limbs of
// moduli p^14 and p^3; after the first guard there are p^16 values.
// Dividing the two following guard digits leaves p^14, fitting Wide.
constexpr Wide leaf_low_order = power(14);
constexpr Word leaf_top_order = power(3);
constexpr Wide first_low_order = power(13);

struct Weight {
    Wide lower;
    Word upper;
};

std::array<Weight,prime> weights() {
    std::array<Weight,prime> values{};
    values[0] = {1, 0};
    for (unsigned j = 1; j < prime; ++j) {
        const Word factor=2*prime-j;
        const auto [low,high]=values[j-1];
        const Wide product=low*factor;
        const auto rem=product%leaf_low_order;
        const Word quotient=(high*factor+product/leaf_low_order+(rem!=0))%leaf_top_order;
        const Word correction=(power(2)*(low%prime)*depth16_parameter)%leaf_top_order;
        values[j]={rem?leaf_low_order-rem:0,(leaf_top_order-quotient+correction)%leaf_top_order};
    }
    return values;
}

#else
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

#endif

struct Entry {
    Word key;
    Wide high;
    unsigned derivative;
    Index left, right;
    bool operator<(const Entry& other) const {
        if constexpr (stable_mids) {
            // The depth-sixteen join guards use precision at most p^9.
            // Their keys are unchanged by shifts in p^16. Physical child
            // indices break ties before the cap, preserving the mask order.
            return std::tie(key, left, right) <
                   std::tie(other.key, other.left, other.right);
        }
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

#if ERDOS404_FIRST_DEPTH16_CORE
Group leaf(const std::vector<unsigned>& sites, const std::array<Weight,prime>& values,
           unsigned offset, bool negate) {
    Group result;
    result.offset = offset;
    result.list.resize(1U << leaf_bits);
    Wide lower=0;
    Word upper=0;
    Index mask=0;
    for (Index k=1;k<result.list.size();++k) {
        const unsigned bit=std::countr_zero(k);
        const Index flag=Index{1}<<bit;
        const auto [lo,hi]=values[sites[offset+bit]];
        if (mask&flag) {
            lower+=leaf_low_order-lo;
            upper+=leaf_top_order-hi-1;
        } else {
            lower+=lo;
            upper+=hi;
        }
        if (lower>=leaf_low_order) {lower-=leaf_low_order;++upper;}
        if (upper>=leaf_top_order) upper-=leaf_top_order;
        mask^=flag;
        const Wide signed_low=negate?(leaf_low_order-lower)%leaf_low_order:lower;
        const Word signed_high=negate?(leaf_top_order-upper-(lower!=0))%leaf_top_order:upper;
        // The 'derivative' field is only a second quotient limb at leaves.
        result.list[k]={Word(signed_low%prime),signed_low/prime,unsigned(signed_high),mask,0};
    }
    std::sort(result.list.begin(),result.list.end());
    return result;
}

Group first_merge(const Group& left,const Group& right,std::size_t cap,bool negate) {
    Group out;
    out.left=&left;
    out.right=&right;
    out.list.reserve(cap);
    const auto& a=left.list;
    const auto& b=right.list;
    std::size_t i=0,j=0;
    while (i<a.size()&&j<b.size()) {
        if (a[i].key<b[j].key) {++i;continue;}
        if (a[i].key>b[j].key) {++j;continue;}
        const std::size_t i0=i,j0=j;
        const Word label=a[i].key;
        while (i<a.size()&&a[i].key==label) ++i;
        while (j<b.size()&&b[j].key==label) ++j;
        for (std::size_t s=i0;s<i;++s) for (std::size_t t=j0;t<j;++t) {
            const bool borrow=a[s].high<b[t].high;
            Wide lower=(a[s].high+first_low_order-b[t].high)%first_low_order;
            Word upper=(a[s].derivative+leaf_top_order-b[t].derivative-borrow)%leaf_top_order;
            if (negate) {
                upper=(leaf_top_order-upper-(lower!=0))%leaf_top_order;
                lower=(first_low_order-lower)%first_low_order;
            }
            const Wide high=lower/power(2)+upper*power(11);
            out.list.push_back({Word(lower%power(2)),high,0,Index(s),Index(t)});
            if (out.list.size()==cap) {
                std::sort(out.list.begin(),out.list.end());
                return out;
            }
        }
    }
    std::sort(out.list.begin(),out.list.end());
    return out;
}

#else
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

#endif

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

#if ERDOS404_FIRST_DEPTH16_CORE
std::array<Index,3> depth16_point(Wide quotient) {
    constexpr Word projection=power(4);
    constexpr Wide order=power(8);
    const Wide unit=[] {
        Wide value=order-2;
        for (unsigned j=1;j<prime;++j) value=(order-value*(3*prime-j)%order)%order;
        return value;
    }();
    const Wide bottom=(unit%projection)*(quotient%projection);
    const Word low=bottom%projection;
    const Word high=(bottom/projection+(unit%projection)*(quotient/projection)
                     +(unit/projection)*(quotient%projection))%projection;
    return {Index(low),Index(high),Index((low>>32)|((high>>32)<<1))};
}

#endif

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
#if ERDOS404_FIRST_DEPTH16_CORE
        first[j] = first_merge(leaves[2*j], leaves[2*j+1], first_parent_cap, j%2 != 0);
#else
        first[j] = merge(leaves[2*j], leaves[2*j+1], prime, 0, power(14+extra), power(2),
                         false, first_parent_cap, j%2 != 0);
#endif
        std::cerr << "First parent " << j << ' ' << first[j].list.size() << '\n';
    }
    for (unsigned j = 0; j < second.size(); ++j) {
        second[j] = merge(first[2*j], first[2*j+1], power(2), 0, power(12+extra), power(3),
                          false, cap, j%2 != 0);
        std::cerr << "Second parent " << j << ' ' << second[j].list.size() << '\n';
    }

#if ERDOS404_FIRST_DEPTH16_CORE
    std::vector<std::array<Index,3>> packed_points;
#else
    std::vector<decltype(first_depth15_point<affine>(0,0))> packed_points;
#endif
    if constexpr (expanded_core) packed_points.reserve(1U<<20);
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
                if constexpr (expanded_core) {
#if ERDOS404_FIRST_DEPTH16_CORE
                    packed_points.push_back(depth16_point(q));
#else
                    packed_points.push_back(first_depth15_point<affine>(Word(q),derivative));
#endif
                    if (packed_points.size()==packed_points.capacity()) write_points();
                } else {
                    const std::array<Word,2> item{Word(q),derivative};
                    std::cout.write(reinterpret_cast<const char*>(item.data()),sizeof(item));
                }
                if (seen<=5 || seen%100003==0) {
                    Mask mask{};
                    recover(left,a,sites,mask);
                    recover(right,b,sites,mask);
                    std::cerr << "Middle sample " << seen << ' ';
                    if constexpr (depth16) std::cerr << Word(q>>64) << ' ' << Word(q);
                    else std::cerr << Word(q) << ' ' << derivative;
                    std::cerr << ' ' << std::hex << mask.back();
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
