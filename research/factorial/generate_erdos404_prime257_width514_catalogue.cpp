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

constexpr Wide modulus = power(11);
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

void generate(unsigned depth, std::size_t cap, unsigned iterations) {
    if ((depth != 9 && depth != 10) || cap < 1 || cap > 17'000'000 ||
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
        first[j] = merge(leaves[2*j], leaves[2*j+1], prime, 0, power(10), power(2),
                         false, 1'100'000, j%2 != 0);
        std::cerr << "First parent " << j << ' ' << first[j].list.size() << '\n';
    }
    for (unsigned j = 0; j < second.size(); ++j) {
        second[j] = merge(first[2*j], first[2*j+1], power(2), 0, power(8), power(3),
                          false, cap, j%2 != 0);
        std::cerr << "Second parent " << j << ' ' << second[j].list.size() << '\n';
    }

    const Word order = power(depth-8);
    std::vector<Mask> answer(order);
    std::vector<bool> known(order), fine(power(2));
    Word found = 0, seen = 0, fine_found = 0;
    for (unsigned t = 0; t < iterations; ++t) {
        const Word right_target = t ? power(3)-t : 0;
        const auto left = merge(second[0], second[1], power(3), t, power(5), power(3),
                                true, 17'000'000, false);
        const auto right = merge(second[2], second[3], power(3), right_target, power(5), power(3),
                                 true, 17'000'000, true);
        join(left, right, power(4), 0, power(2), [&](Wide q, unsigned derivative, Index a, Index b) {
            if (derivative != 0) throw std::logic_error("Unmatched derivative");
            ++seen;
            if (!fine[q]) {
                fine[q] = true;
                ++fine_found;
            }
            const Word shift = q % order;
            if (!known[shift]) {
                known[shift] = true;
                ++found;
                recover(left,a,sites,answer[shift]);
                recover(right,b,sites,answer[shift]);
            }
            return depth == 9 || found != order;
        });
        std::cerr << "Batch " << t << ": third parents " << left.list.size() << '/' << right.list.size()
                  << ", root matches " << seen << ", high support " << found << '/' << order
                  << ", two-digit support " << fine_found << '\n';
        if (found == order) break;
    }
    if (found != order) throw std::runtime_error("Incomplete high support");
    for (const auto& mask : answer) {
        std::cout << std::hex << mask.back();
        for (auto k = mask.rbegin()+1; k != mask.rend(); ++k) {
            std::cout << std::setfill('0') << std::setw(16) << *k;
        }
        std::cout << '\n';
    }
}
}

int main(int argc, char** argv) {
    try {
        if (argc != 4) throw std::invalid_argument("Expected depth, second parent cap and batch count");
        generate(std::stoul(argv[1]), std::stoull(argv[2]), std::stoul(argv[3]));
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
