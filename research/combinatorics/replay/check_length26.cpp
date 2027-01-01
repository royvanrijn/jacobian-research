// Finite checks for the 26-position obstructions, using C++20 and no solver.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <utility>
#include <vector>

using U = std::uint32_t;
using Graph = std::array<U, 8>;
using Row = std::pair<U, U>;

void check(bool value) {
    if (!value) throw std::runtime_error("finite check failed");
}

int first(U x) { return std::countr_zero(x); }
int size_of(U x) { return std::popcount(x); }

// Can k disjoint edges be chosen inside S?
bool matching(const Graph& g, U S, int k) {
    if (!k) return true;
    if (size_of(S) < 2*k) return false;
    int i = first(S);
    S ^= 1u << i;
    for (U q = g[i] & S; q; q &= q-1)
        if (matching(g, S ^ (q & -q), k-1)) return true;
    return matching(g, S, k);
}

// Edges are shared pairs. All other pairs are private.
std::uint64_t cases[9][3]{};
void verify(const Graph& g, int w) {
    int twice = 0, charge = 0;
    bool isolated = false;
    for (int i = 0; i < w; ++i) {
        int d = size_of(g[i]);
        twice += d;
        charge += std::min(4, w-1-d);
        isolated |= !d;
    }
    int edges = twice/2, own = w*(w-1)/2 - edges;
    if (w == 8 && isolated && edges >= 18) {
        check(own >= 7 && charge >= 11);
        ++cases[w][2];
    } else if (charge < 20) {
        check(charge >= 18 && own >= 11 && edges >= 10);
        ++cases[w][1];
    } else {
        check(own >= 10);
        ++cases[w][0];
    }
}

void graphs() {
    // All labelled graphs up to seven vertices. For eight vertices,
    // a perfect matching must pair the last vertex with some i.
    for (int w = 5; w <= 7; ++w) {
        U all = (1u << w)-1;
        for (U bits = 0; bits < (1u << (w*(w-1)/2)); ++bits) {
            Graph g{};
            int p = 0;
            for (int i = 1; i < w; ++i)
                for (int j = 0; j < i; ++j)
                    if (bits & (1u << p++)) {
                        g[i] |= 1u << j;
                        g[j] |= 1u << i;
                    }
            if (!matching(g, all, w-4)) verify(g, w);
            if (w != 7) continue;
            U allowed = 0;
            for (int i = 0; i < 7; ++i)
                if (!matching(g, all ^ (1u << i), 3)) allowed |= 1u << i;
            for (U s = allowed; ; s = (s-1) & allowed) {
                Graph h = g;
                h[7] = s;
                for (U left = s; left; left &= left-1) h[first(left)] |= 128u;
                verify(h, 8);
                if (!s) break;
            }
        }
    }
    for (int w = 5; w <= 8; ++w)
        std::cout << "weight " << w << " (regular, A, B): "
                  << cases[w][0] << " " << cases[w][1] << " " << cases[w][2] << "\n";
    for (std::int64_t k = 3; k <= 128; ++k) {
        auto twice = 2*(20+3*k);
        check(twice*twice*twice < (186*k)*(186*k));
    }
}

constexpr U full = (1u << 26)-1;
U shift(U b, int i) { return ((b >> i) | (b << (26-i))) & full; }

// Each support has a unique least translate, since gcd(9,26) = 1.
std::vector<Row> seeds() {
    std::vector<Row> even;
    int valid = 0;
    for (U s = 511; s <= full; ) {
        bool least = true;
        for (int i = 1; i < 26; ++i)
            if (shift(s, i) < s) { least = false; break; }
        if (least) {
            for (U a = s; ; a = (a-1) & s) {
                U b = s ^ a;
                bool ok = true, zero_singles = true;
                for (int i = 1; i <= 13; ++i) {
                    int hits = size_of(a & shift(a, i)) + size_of(b & shift(b, i));
                    if (hits > 2) { ok = false; break; }
                    if (hits == 1) zero_singles = false;
                }
                valid += ok;
                if (ok && zero_singles) even.emplace_back(a, b);
                if (!a) break;
            }
        }
        // Next larger bit mask with nine set bits.
        U bit = s & -s, carry = s + bit;
        s = carry | (((s ^ carry) >> 2) / bit);
    }
    check(valid == 5370652 && even.size() == 4200);
    std::cout << valid << " valid shift orbits, " << even.size() << " with no singles\n";
    return even;
}

void cyclic() {
    auto rows = seeds();
    int minimum = 26, pairs = 0;
    for (std::size_t i = 0; i < rows.size(); ++i)
        for (std::size_t j = 0; j < i; ++j) {
            auto [a, b] = rows[i];
            auto [c, d] = rows[j];
            bool ok = true;
            int singles = 0;
            for (int k = 0; k < 26; ++k) {
                int hits = size_of(a & shift(c, k)) + size_of(b & shift(d, k));
                if (hits > 2) { ok = false; break; }
                singles += hits == 1;
            }
            if (ok) {
                ++pairs;
                minimum = std::min(minimum, singles);
            }
        }
    check(pairs == 7464 && minimum == 4);
    std::cout << pairs << " compatible pairs, minimum " << minimum << " single shifts\n";
}

int main() {
    graphs();
    cyclic();
}
