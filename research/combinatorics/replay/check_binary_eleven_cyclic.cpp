// Append one row and four columns to a once-punctured power graph.
// g++ -O3 -march=native -std=c++17 -Wall -Wextra check_binary_eleven_cyclic.cpp -o eleven_cyclic
#include <algorithm>
#include <cstdlib>
#include <bitset>
#include <cassert>
#include <iostream>
#include <utility>
#include <vector>

using namespace std;
using Row = unsigned;
int wt(Row x) { return __builtin_popcount(x); }
int dot(Row x, Row y) { return wt(x & y) & 1; }

int mul(int x, int y) { // F_2[T]/(T^5 + T^2 + 1)
    int z = 0;
    while (y) {
        if (y & 1) z ^= x;
        x = (x << 1) ^ ((x & 16) ? 37 : 0);
        y >>= 1;
    }
    return z;
}

using Pairs = bitset<512>;
struct Choice {
    Pairs hits;
    unsigned long long misses;
    int count;
};

// The remaining columns must jointly hit each uncovered pair.
// No two can both miss the preferred bit at one of the near-endpoints.
bool covers(vector<Choice>& choices, Pairs uncovered, int left) {
    if (choices.empty()) return false;
    sort(choices.begin(), choices.end(), [](const Choice& a, const Choice& b) {
        return a.count > b.count;
    });
    if (left == 1) return choices.front().hits == uncovered;
    vector<Choice> next;
    for (size_t i = 0; i < choices.size(); ++i) {
        const Choice& c = choices[i];
        if (left * c.count < int(uncovered.count())) break;
        Pairs rest = uncovered & ~c.hits;
        next.clear();
        // Keep the suffix including i, allowing repeated columns.
        for (size_t j = i; j < choices.size(); ++j) {
            const Choice& d = choices[j];
            if (c.misses & d.misses) continue;
            auto hit = d.hits & rest;
            if (left == 2) {
                if (hit == rest) return true;
            } else {
                next.push_back({hit, d.misses, int(hit.count())});
            }
        }
        if (left > 2 && covers(next, rest, left - 1)) return true;
    }
    return false;
}

struct Search {
    Row word[1024] = {}, pivot[30] = {}, mask = 0;
    vector<pair<Row, Row>> old;
    int orbits = 0, feasible = 0, failures = 0;

    Row reduce(Row v) const {
        while (v & mask) v ^= pivot[__builtin_ctz(v & mask)];
        return v;
    }

    void test(Row x) {
        Row y = x;
        for (int j = 1; j < 5; ++j) {
            Row z = 0;
            for (int i = 2; i < 32; ++i)
                if (y >> (i-2) & 1) z |= 1u << (mul(i, i) - 2);
            y = reduce(z);
            if (y < x) return;
        }
        ++orbits;
        vector<Row> fixed, near;
        for (Row u = 0; u < 1024; ++u) {
            int b = wt(word[u] ^ x);
            if (b < 7 || b > 24) return;
            Row equation = u | 1024 | (b <= 8 ? 2048 : 0);
            if (b == 7 || b == 24) fixed.push_back(equation);
            if (b == 8 || b == 23) near.push_back(equation);
        }
        ++feasible;
        assert(near.size() <= 64);
        vector<pair<Row, Row>> bad = old;
        for (Row u = 0; u < 1024; ++u) {
            Row v = x ^ word[u];
            // Mixed disjoint words sum to a new word of weight <= 24,
            // and the old one weighs >= 9. Two new words sum to
            // an old word of weight at most 20, and both weigh >= 7.
            if (wt(v) <= 15)
                for (Row t = 1; t < 1024; ++t)
                    if (!(v & word[t])) bad.emplace_back(u | 1024, t);
            if (wt(v) <= 13)
                for (Row t = 0; t < u; ++t)
                    if (!(v & (x ^ word[t]))) bad.emplace_back(u | 1024, t | 1024);
        }
        Pairs all;
        for (size_t j = 0; j < bad.size(); ++j) all.set(j);
        vector<Choice> choices;
        for (Row a = 0; a < 2048; ++a) {
            if (any_of(fixed.begin(), fixed.end(), [a](Row q) {
                return dot(a | 2048, q);
            })) continue;
            unsigned long long misses = 0;
            for (size_t j = 0; j < near.size(); ++j)
                if (dot(a | 2048, near[j])) misses |= 1ULL << j;
            Pairs hit;
            for (size_t j = 0; j < bad.size(); ++j)
                if (dot(a, bad[j].first) & dot(a, bad[j].second)) hit.set(j);
            choices.push_back({hit, misses, int(hit.count())});
        }
        if (covers(choices, all, 4)) {
            ++failures;
            cout << "survivor " << x << endl;
        }
    }

    void run(int d) {
        for (int i = 2; i < 32; ++i) {
            int y = 1;
            for (int e = 0; e < d; ++e) y = mul(y, i);
            for (int u = 0; u < 1024; ++u)
                word[u] |= dot(u, i | (y << 5)) << (i-2);
        }
        for (int i = 0; i < 10; ++i) {
            Row v = reduce(word[1 << i]);
            assert(v != 0);
            pivot[__builtin_ctz(v)] = v;
            mask |= v & -v;
        }
        for (int u = 1; u < 1024; ++u)
            assert(wt(word[u]) >= 9 && wt(word[u]) <= 20);
        for (Row u = 1; u < 1024; ++u)
            for (Row v = 1; v < u; ++v)
                if (!(word[u] & word[v])) old.emplace_back(u, v);
        Row free = ((1u << 30) - 1) ^ mask;
        assert(wt(free) == 20);
        for (Row x = free; ; x = (x - 1) & free) {
            test(x);
            if (!x) break;
        }
        cout << d << " " << orbits << " " << feasible << " " << failures << endl;
    }
};

int main(int argc, char** argv) {
    // Positive and negative controls for exact covering and conflicting bits.
    vector<Choice> toy = {{Pairs(1), 0, 1}, {Pairs(2), 0, 1},
                          {Pairs(4), 0, 1}, {Pairs(8), 0, 1}};
    assert(covers(toy, Pairs(15), 4));
    assert(!covers(toy, Pairs(15), 3));
    toy[0].misses = toy[1].misses = 1;
    assert(!covers(toy, Pairs(15), 4));
    int selected = argc == 1 ? 0 : atoi(argv[1]);
    if (argc > 1 && selected != 3 && selected != 5 && selected != 15) return 2;
    for (int d : {3, 5, 15}) {
        if (selected && d != selected) continue;
        Search s;
        s.run(d);
        if (s.failures || s.orbits != 209728) return 1;
    }
}
