#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <memory>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

using W = std::uint64_t;
using U = unsigned __int128;
constexpr std::array<U, 18> pp = [] {
    std::array<U, 18> a{1};
    for (unsigned i = 1; i < a.size(); ++i) a[i] = a[i - 1] * 41;
    return a;
}();
constexpr W D = pp[4];
constexpr U C = pp[13];
constexpr U cmask = (U{1} << 70) - 1;
constexpr unsigned cap = 3'400'000;
std::array<std::pair<U, W>, 205> jets;
std::array<W, 6> derivative_unit;
std::vector<unsigned> free_offsets;
std::mt19937 rng;

U pack(U c, W d) { return c | (U(d) << 70); }
U neg(U item) {
    U c = item & cmask;
    W d = item >> 70;
    return pack(c ? C - c : 0, d ? D - d : 0);
}
U add(U a, U b) {
    U c = (a & cmask) + (b & cmask);
    W d = (a >> 70) + (b >> 70);
    return pack(c >= C ? c - C : c, d >= D ? d - D : d);
}

W pow_mod(W x, W k, W q) {
    W answer = 1;
    for (; k; k >>= 1, x = x * x % q)
        if (k & 1) answer = answer * x % q;
    return answer;
}

U key(U item, unsigned cut) {
    U c = item & cmask;
    W d = item >> 70;
    // At cut 12 the constant has eight fixed digits and the derivative four.
    if (cut >= 11) return c % pp[cut - 4] + pp[cut - 4] * d;
    unsigned level = cut / 2;
    W q = pp[level];
    W correction = (c / q * derivative_unit[level]) % q;
    return (c % q) + q * ((d + q - correction) % q);
}

class Node {
  public:
    unsigned a, b;
    std::vector<U> values;
    std::vector<W> traces;
    std::unique_ptr<Node> left, right;

    Node(unsigned start, unsigned end): a(start), b(end) {
        values.reserve(W{1} << (b - a));
        values.push_back(0);
        for (unsigned j = a; j < b; ++j) {
            unsigned end = values.size();
            auto [c, d] = jets[free_offsets[j]];
            U term = pack(c, d);
            for (unsigned i = 0; i < end; ++i) values.push_back(add(values[i], term));
        }
        if (values.size() > cap) values.resize(cap);
    }

    Node(std::unique_ptr<Node> first, std::unique_ptr<Node> second)
        : a(first->a), b(second->b), left(std::move(first)), right(std::move(second)) {}

    void recover(unsigned i, std::vector<unsigned>& output) const {
        if (left) {
            left->recover(unsigned(traces[i]), output);
            right->recover(traces[i] >> 32, output);
        } else {
            for (unsigned j = a; j < b; ++j)
                if ((i >> (j - a)) & 1) output.push_back(free_offsets[j]);
        }
    }
};
using N = std::unique_ptr<Node>;

std::vector<U> order(const Node& node, unsigned cut, bool inverse) {
    std::vector<U> entries;
    entries.reserve(node.values.size());
    for (unsigned i = 0; i < node.values.size(); ++i) {
        U item = inverse ? neg(node.values[i]) : node.values[i];
        entries.push_back((key(item, cut) << 32) | i);
    }
    std::sort(entries.begin(), entries.end());
    return entries;
}

template <class Fun>
void matched(const Node& left, const Node& right, unsigned cut, Fun accept) {
    auto l = (cut == 18 ? std::vector<U>{} : order(left, cut, false));
    if (cut == 18) {
        // Both children have constant precision eight and derivative precision four.
        l.reserve(left.values.size());
        for (unsigned i = 0; i < left.values.size(); ++i) {
            U item = left.values[i];
            if (item >> 70 || (item & cmask) % pp[8]) throw std::runtime_error("incorrect H12");
            l.push_back((((item & cmask) / pp[8]) << 32) | i);
        }
        std::sort(l.begin(), l.end());
    }
    auto r = (cut == 18 ? std::vector<U>{} : order(right, cut, true));
    if (cut == 18) {
        r.reserve(right.values.size());
        for (unsigned i = 0; i < right.values.size(); ++i) {
            U item = neg(right.values[i]);
            if (item >> 70 || (item & cmask) % pp[8]) throw std::runtime_error("incorrect H12");
            r.push_back((((item & cmask) / pp[8]) << 32) | i);
        }
        std::sort(r.begin(), r.end());
    }
    std::size_t i = 0, j = 0;
    while (i < l.size() && j < r.size()) {
        U x = l[i] >> 32, y = r[j] >> 32;
        if (x < y) { ++i; continue; }
        if (x > y) { ++j; continue; }
        std::size_t ie = i + 1, je = j + 1;
        while (ie < l.size() && l[ie] >> 32 == x) ++ie;
        while (je < r.size() && r[je] >> 32 == y) ++je;
        for (std::size_t u = i; u < ie; ++u) for (std::size_t v = j; v < je; ++v)
            accept(unsigned(l[u]), unsigned(r[v]));
        i = ie;
        j = je;
    }
}

N leaf(unsigned a, unsigned b) { return std::make_unique<Node>(a, b); }

N merge(N left, N right, unsigned cut) {
    auto result = std::make_unique<Node>(std::move(left), std::move(right));
    result->traces.reserve(cap);
    result->values.reserve(cap);
    W seen = 0;
    matched(*result->left, *result->right, cut, [&](unsigned i, unsigned j) {
        U value = add(result->left->values[i], result->right->values[j]);
        if (key(value, cut)) throw std::runtime_error("wrong lattice congruence");
        W trace = i | (W(j) << 32);
        if (++seen <= cap) {
            result->values.push_back(value);
            result->traces.push_back(trace);
        } else {
            W slot = std::uniform_int_distribution<W>(0, seen - 1)(rng);
            if (slot < cap) {
                result->values[slot] = value;
                result->traces[slot] = trace;
            }
        }
    });
    std::vector<U>().swap(result->left->values);
    std::vector<U>().swap(result->right->values);
    std::cerr << result->a << '-' << result->b << " h=" << cut << " accepted " << seen
              << " retained " << result->values.size() << '\n';
    return result;
}

void init() {
    constexpr std::array<unsigned, 6> anchors{0, 2, 3, 4, 5, 10};
    for (unsigned offset = 0; offset < 205; ++offset) {
        if (std::find(anchors.begin(), anchors.end(), offset % 41) == anchors.end())
            free_offsets.push_back(offset);
    }
    for (unsigned layer = 0; layer < 5; ++layer)
        std::shuffle(free_offsets.begin() + 35 * layer, free_offsets.begin() + 35 * (layer + 1), rng);

    U c = 1;
    W d = 0;
    jets[0] = {c, d};
    for (unsigned j = 1; j <= 205; ++j) {
        unsigned factor = 328 - j;
        d = (c + W(factor) * D - W(factor) * d) % D;
        c = (C * factor - c * factor) % C;
        if (j < 205) jets[j] = {c, d};
        if (j % 41 != 0) continue;
        unsigned index = j / 41;
        W q = pp[index];
        W c_unit = (c / q) % q;
        if (c_unit % 41 == 0) throw std::runtime_error("nonunit layer coefficient");
        derivative_unit[index] = pow_mod(c_unit, q - q / 41 - 1, q) * d % q;
    }
}

int main(int argc, char** argv) {
    if (argc != 2) throw std::runtime_error("pass one generator seed");
    const unsigned seed = std::stoul(argv[1]);
    rng.seed(seed);
    init();
    N left_prefix = merge(merge(leaf(0, 22), leaf(22, 44), 4),
                          merge(leaf(44, 55), leaf(55, 76), 4), 8);
    N left_suffix = merge(leaf(76, 98), leaf(98, 120), 8);
    N left = merge(std::move(left_prefix), std::move(left_suffix), 12);
    N right_prefix = merge(leaf(120, 131), leaf(131, 153), 8);
    N right = merge(std::move(right_prefix), leaf(153, 175), 12);

    constexpr char alphabet[] = "0123456789abcdef";
    unsigned accepted = 0;
    matched(*left, *right, 18, [&](unsigned i, unsigned j) {
        if (add(left->values[i], right->values[j])) throw std::runtime_error("incorrect final match");
        std::vector<unsigned> offsets;
        left->recover(i, offsets);
        right->recover(j, offsets);
        std::sort(offsets.begin(), offsets.end());
        U value = 0;
        std::array<unsigned, 52> digits{};
        for (unsigned offset : offsets) {
            auto [c, d] = jets[offset];
            value = add(value, pack(c, d));
            digits[offset / 4] |= 1U << (offset % 4);
        }
        if (value) throw std::runtime_error("incorrect reconstructed match");
        std::string mask;
        mask.reserve(digits.size());
        for (auto digit = digits.rbegin(); digit != digits.rend(); ++digit) {
            mask.push_back(alphabet[*digit]);
        }
        std::cout << mask << '\n';
        ++accepted;
    });
    std::cerr << "Final masks " << accepted << '\n';
}
