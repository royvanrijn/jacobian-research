// W23. Reduce reflection words by certified Hurwitz equivalences.
// Input is the conjugation table constructed by check_weil_hurwitz.py.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <numeric>
#include <utility>
#include <vector>

#ifdef NDEBUG
#error "Run with assertions enabled"
#endif

constexpr int n = 126;
using Perm = std::array<unsigned char, n>;
using Word = std::vector<int>;
Perm identity, conjugate[n];

Perm compose(const Perm &a, const Perm &b) {
    Perm c;
    for (int i = 0; i < n; ++i) c[i] = a[b[i]];
    return c;
}

Perm inverse(const Perm &a) {
    Perm b;
    for (int i = 0; i < n; ++i) b[a[i]] = i;
    return b;
}

// Count the conjugates of the entries under the subgroup they generate.
int closure(const Word &w) {
    bool seen[n] = {};
    Word queue;
    auto visit = [&](int x) {
        if (!seen[x]) {
            seen[x] = true;
            queue.push_back(x);
        }
    };
    for (int s : w) visit(s);
    for (size_t i = 0; i < queue.size(); ++i)
        for (int s : w) visit(conjugate[s][queue[i]]);
    return int(queue.size());
}

struct Transition {
    int dest;  // -1 for a discarded nongenerating word
    Perm p;    // conjugate the extended word by p, then braid to dest
};
struct State {
    Word word;
    std::vector<Perm> loops;
    std::array<Transition, n> append;
};
using Layer = std::vector<State>;

// Every edge label is a simultaneous conjugation followed by a braid.
// Retaining only some loops can leave extra representatives, never lose one.
struct Forest {
    static constexpr int limit = 20;
    std::vector<int> parent, size;
    std::vector<Perm> up, down;
    std::vector<std::vector<Perm>> loops;
    explicit Forest(int count) : parent(count), size(count, 1),
        up(count, identity), down(count, identity), loops(count) {
        std::iota(parent.begin(), parent.end(), 0);
    }
    int find(int a) {
        int b = parent[a];
        if (b == a) return a;
        int r = find(b);
        if (b != r) {
            up[a] = compose(up[b], up[a]);
            down[a] = compose(down[a], down[b]);
            parent[a] = r;
        }
        return r;
    }
    void keep(int x, const Perm &p) {
        auto &v = loops[x];
        if (v.size() < limit && p != identity &&
            std::find(v.begin(), v.end(), p) == v.end()) v.push_back(p);
    }
    void join(int a, int b, const Perm &p) {
        int x = find(a), y = find(b);
        if (x == y && loops[x].size() == limit) return;
        Perm h = compose(up[b], compose(p, down[a]));  // root x to root y
        if (x == y) {
            keep(x, h);
            return;
        }
        if (size[x] > size[y]) {
            std::swap(x, y);
            h = inverse(h);
        }
        parent[x] = y;
        size[y] += size[x];
        up[x] = h;
        down[x] = inverse(h);
        for (const auto &q : loops[x]) keep(y, compose(h, compose(q, down[x])));
    }
};

Layer extend(const Layer &previous, Layer &current, int length,
             bool census = false) {
    assert(census || current.size() <= 400);
    int count = n * int(current.size());
    Forest forest(count);
    for (int i = 0; i < int(current.size()); ++i)
        for (const auto &h : current[i].loops)
            for (int r = 0; r < n; ++r)
                forest.join(i*n + r, i*n + h[r], h);

    for (const auto &v : previous) {
        // With generating prefix v, all doubled suffixes are equivalent.
        if (census && !v.word.empty()) {
            // W33 counts by subgroup and product ONLY. For letters already
            // present these two invariants agree on vrr and vss.
            int r = v.word.front();
            const auto &a = v.append[r];
            for (int s : v.word) {
                const auto &b = v.append[s];
                forest.join(a.dest*n + a.p[r], b.dest*n + b.p[s],
                            compose(b.p, inverse(a.p)));
            }
        } else if (!census && closure(v.word) == n) {
            const auto &a = v.append[0];
            for (int s = 1; s < n; ++s) {
                const auto &b = v.append[s];
                assert(a.dest >= 0 && b.dest >= 0);
                forest.join(a.dest*n + a.p[0], b.dest*n + b.p[s],
                            compose(b.p, inverse(a.p)));
            }
        }
        // (v,r,s) -> (v,s,srs), after reducing each length-(k-1) prefix.
        for (int r = 0; r < n; ++r)
            for (int s = 0; s < n; ++s) {
                const auto &a = v.append[r], &b = v.append[s];
                if (a.dest < 0 || b.dest < 0) continue;
                int i = a.dest*n + a.p[s], j = b.dest*n + b.p[conjugate[s][r]];
                forest.join(i, j, compose(b.p, inverse(a.p)));
            }
    }
    Layer result;
    std::vector<int> index(count, -1);
    for (int i = 0; i < count; ++i) {
        if (forest.find(i) != i) continue;
        Word w = current[i/n].word;
        w.push_back(i%n);
        if (!census && length > 7 && closure(w) != n) continue;
        index[i] = int(result.size());
        result.emplace_back();
        result.back().word = std::move(w);
        result.back().loops = std::move(forest.loops[i]);
    }
    for (int i = 0; i < count; ++i) {
        int r = forest.find(i);
        current[i/n].append[i%n] = {index[r], forest.up[i]};
    }
    if (length == 7) {
        // In each component find a word with redundant final entry.
        std::vector<bool> redundant(result.size());
        for (const auto &v : current) {
            int before = closure(v.word);
            for (const auto &a : v.append) {
                assert(a.dest >= 0);
                if (before == closure(result[a.dest].word)) redundant[a.dest] = true;
            }
        }
        assert(std::all_of(redundant.begin(), redundant.end(), [](bool x){return x;}));
    }
    return result;
}

void read_table() {
    std::iota(identity.begin(), identity.end(), 0);
    for (auto &p : conjugate) {
        for (auto &x : p) {
            int a;
            assert(std::cin >> a && 0 <= a && a < n);
            x = a;
        }
        assert(compose(p, p) == identity);
    }
}

#ifndef WEIL_LIFT_CENSUS
int main() {
    read_table();
    Layer previous, current(1);
    for (const auto &p : conjugate) current[0].loops.push_back(p);
    for (int k = 1; k <= 20; ++k) {
        Layer next = extend(previous, current, k);
        std::cerr << ' ' << next.size();
        if (k == 18 || k == 20)
            for (const auto &v : next) {
                assert(closure(v.word) == n);
                for (int x : v.word) std::cout << x << ' ';
                std::cout << '\n';
            }
        previous = std::move(current);
        current = std::move(next);
    }
    std::cerr << '\n';
}
#endif
