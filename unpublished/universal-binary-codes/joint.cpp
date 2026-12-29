// Finite exclusions for Appendix C. Build with an optimizing C++17
// compiler, with assertions enabled. Masks use the low bit first.
#ifdef NDEBUG
#error Enable assertions to replay the exclusions
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <vector>
using namespace std;
using Line = array<int, 3>;
using Vec = vector<int>;
int wt(int x) { return __builtin_popcount(x); }
int rankof(const Vec &v) {
    int p[22] = {}, r = 0;
    for (int x : v)
        while (x) {
            int i = __builtin_ctz(x);
            if (!p[i]) {
                p[i] = x;
                r++;
                break;
            }
            x ^= p[i];
        }
    return r;
}
Line line(int a, int b) {
    Line l = {a, b, a ^ b};
    sort(l.begin(), l.end());
    return l;
}

// Normalise a group of T modulo the six chosen zero columns.
// Scores are half the absolute signed sums at each set of flipped bits.
struct Group {
    Vec points;
    array<int, 64> score;
    int units;
};
// The exceptional two triples partition the six bits as 7 and 56.
// Every normalised four-group balanced on the indicated flips has a
// unit difference. Appendix C.2 excludes it at a second maximum word.
void two_triples() {
    int count = 0;
    for (int a = 1; a < 64; ++a) if (wt(a) % 2 == 0)
        for (int v = 1; v < 64; ++v) if (wt(v) % 2)
            for (int w = v + 1; w < 64; ++w) if (wt(w) % 2) {
                bool balanced = true;
                for (int x = 0; x < 64; ++x)
                    if (wt(x & 7) <= 1 && wt(x & 56) <= 1) {
                        int mask = x ^ 63;
                        if (wt(a & mask) % 2 + wt(v & mask) % 2 +
                            wt(w & mask) % 2 != 2)
                            balanced = false;
                    }
                if (balanced) {
                    assert(wt(v) == 1 || wt(w) == 1);
                    ++count;
                }
            }
    cout << "Two triples, " << count << " options, all have a unit\n";
}
void groups(int e, int wide) {
    Vec pairs;
    for (int i = 0; i < e; i++)
        pairs.push_back(1 << i);
    // Last pair difference has width 1, 3 or 5. All others have width 1.
    pairs.back() = ((1 << wide) - 1) << (e - 1);
    array<int, 64> budget;
    for (int x = 0; x < 64; x++) {
        budget[x] = wt(x);
        for (int y : pairs)
            budget[x] -= wt(x & y) % 2;
        assert(budget[x] >= 0);
    }
    vector<Group> options;
    auto add = [&](Vec a) {
        array<int, 64> cost;
        for (int x = 0; x < 64; x++) {
            int s = 0;
            for (int u : a)
                s += 1 - 2 * (wt(u & (63 ^ x)) % 2);
            cost[x] = abs(s) / 2;
            if (cost[x] > budget[x])
                return;
        }
        int units = 0;
        for (int v : a)
            for (int w : a)
                if (wt(v ^ w) == 1)
                    units |= v ^ w;
        options.push_back({a, cost, units});
    };
    Vec E, O;
    for (int i = 1; i < 64; i++)
        (wt(i) % 2 ? O : E).push_back(i);
    if (e == 3) {
        for (int a : E)
            for (int b : E)
                if (a < b)
                    for (int c : O)
                        for (int d : O)
                            if (c < d)
                                for (int f : O)
                                    if (d < f)
                                        add({0, a, b, c, d, f});
    } else {
        for (int a : E)
            for (int b : O)
                for (int c : O)
                    if (b < c)
                        add({0, a, b, c});
    }
    // Three distinct unit differences in three different groups give
    // independent lines. Otherwise all within-group differences must span.
    int used = (1 << (e - (wide > 1))) - 1;
    auto check = [&](const Group &A, const Group &B) {
        for (int x = 0; x < 64; x++)
            if (A.score[x] + B.score[x] > budget[x])
                return;
        int i = A.units & ~used, j = B.units & ~used;
        if (wt(used) == 2 && (i || j))
            return;
        if (wt(used) == 1 && i && j && wt(i | j) >= 2)
            return;
        Vec differences = pairs;
        for (auto g : {&A, &B})
            differences.insert(differences.end(), g->points.begin(), g->points.end());
        assert(rankof(differences) < 6);
    };
    for (auto &A : options) {
        if (e == 3)
            check(A, Group{});
        else
            for (auto &B : options)
                check(A, B);
    }
    cout << "Groups " << e << " " << wide << " options " << options.size() << ", no exception\n";
}

// Enumerate invertible linear maps by successively choosing basis images.
template <class Callback> void linear_maps(int K, Callback use) {
    Vec image(K);
    auto rec = [&](auto &self, int j) -> void {
        if (j == K) {
            use(image);
            return;
        }
        for (int x = 1; x < K; x++)
            if (find(image.begin(), image.begin() + j, x) == image.begin() + j) {
                for (int z = 0; z < j; z++)
                    image[j + z] = image[z] ^ x;
                self(self, 2 * j);
            }
    };
    rec(rec, 1);
}

int multiplicity(int h, int K, int x, const Vec &extra) {
    int a = h - int(extra.size());
    for (int u : extra)
        a += 2 * (wt(u & x) % 2);
    if (a < 0 || a % (K / 2))
        return -1;
    return a / (K / 2);
}

void cover(int h, const vector<Vec> &seeds) {
    int K = 1 << (h - 6), excess = (3 * h - 10) * K / 2 - h * (K - 1);
    set<Vec> covered;
    linear_maps(K, [&](const Vec &image) {
        for (auto &seed : seeds) {
            Vec y;
            for (int a : seed)
                y.push_back(image[a]);
            sort(y.begin(), y.end());
            covered.insert(y);
        }
    });
    int valid = 0;
    Vec x;
    auto rec = [&](auto &self, int lo) -> void {
        if (int(x.size()) == excess) {
            for (int j = 1; j < K; j++)
                if (multiplicity(h, K, j, x) < 0)
                    return;
            assert(covered.count(x));
            ++valid;
            return;
        }
        for (int j = lo; j < K; j++) {
            x.push_back(j);
            self(self, j);
            x.pop_back();
        }
    };
    rec(rec, 1);
    assert(valid == int(covered.size()));
    cout << "h=" << h << ", " << valid << " labelled excess multisets covered\n";
}

struct Case {
    int h, d, n, M, K;
    Vec G, basis, hi, cols;
    vector<Vec> p;
    vector<Line> L;
    vector<int> reps;
    vector<unsigned char> ok;
    Vec id;
    vector<int8_t> cache;
    int red(int a) { return a ^ hi[a >> (n - d)]; }
    void aut() {
        // Swaps between equal columns preserve the shortened code.
        vector<int> pos(1 << d);
        for (int i = 0; i < n; i++)
            if (pos[cols[i]]++) {
                int j = 0;
                while (j < i && cols[j] != cols[i])
                    j++;
                auto v = Vec(n);
                iota(v.begin(), v.end(), 0);
                swap(v[i], v[j]);
                p.push_back(v);
            }
        // Lift a linear symmetry of the column multiset by matching copies in order.
        vector<Vec> perm;
        linear_maps(K, [&](const Vec &image) {
            for (int i = 1; i < K; i++)
                if (pos[image[i]] != pos[i])
                    return;
            Vec v(n), freq(K);
            for (int k = 0; k < n; k++) {
                int a = image[cols[k]], b = freq[a]++;
                for (int i = 0; i < n; i++)
                    if (cols[i] == a && b-- == 0) {
                        v[k] = i;
                        break;
                    }
            }
            perm.push_back(v);
        });
        cout << " aut " << perm.size() << " ";
        // A subgroup suffices. Discard permutations already generated.
        set<Vec> subgroup;
        for (const auto &v : perm)
            if (!subgroup.count(v)) {
                p.push_back(v);
                vector<Vec> todo(subgroup.begin(), subgroup.end());
                todo.push_back(v);
                subgroup.insert(v);
                for (unsigned i = 0; i < todo.size(); i++)
                    for (const auto &gen : p) {
                        // The equal-column swaps need not enter the subgroup calculation.
                        if (gen == v || subgroup.count(gen)) {
                            Vec u(n);
                            for (int k = 0; k < n; k++)
                                u[k] = gen[todo[i][k]];
                            if (subgroup.insert(u).second)
                                todo.push_back(u);
                        }
                    }
            }
        vector<Vec> tab;
        for (const auto &v : p) {
            // Verify every permutation before identifying any candidates.
            set<int> all(v.begin(), v.end());
            assert(int(all.size()) == n && *all.begin() == 0 && *all.rbegin() == n - 1);
            for (int a : G) {
                int x = 0;
                for (int i = 0; i < n; i++)
                    if (a >> i & 1)
                        x |= 1 << v[i];
                assert(red(x) == 0);
            }
            Vec t(M);
            for (int a = 1; a < M; a++)
                t[a] = t[a & (a - 1)] ^ red(1 << v[__builtin_ctz(a)]);
            tab.push_back(t);
        }
        cout << "gens " << p.size() << flush;
        vector<char> seen(L.size());
        map<Line, int> ids;
        for (int i = 0; i < (int)L.size(); i++)
            ids[L[i]] = i;
        for (int i = 0; i < (int)L.size(); i++)
            if (!seen[i]) {
                reps.push_back(i);
                Vec todo = {i};
                seen[i] = 1;
                for (unsigned j = 0; j < todo.size(); j++) {
                    auto l = L[todo[j]];
                    for (auto &v : tab) {
                        int id = ids.at(line(v[l[0]], v[l[1]]));
                        if (!seen[id]) {
                            todo.push_back(id);
                            seen[id] = 1;
                        }
                    }
                }
            }
    }
    Case(int h, Vec excess) : h(h), d(h - 6), n(3 * h - 10), M(1 << (n - d)), K(1 << d) {
        for (int i = 1; i < K; i++) {
            int x = multiplicity(h, K, i, excess);
            assert(x >= 0);
            for (int j = 0; j < x; j++) {
                auto t = basis;
                t.push_back(i);
                if (rankof(t) > (int)basis.size())
                    basis.push_back(i);
                else
                    cols.push_back(i);
            }
        }
        cols.insert(cols.end(), basis.begin(), basis.end());
        assert((int)cols.size() == n);
        assert(int(basis.size()) == d);
        // Put a basis last so that the last d coordinates give a coset reduction.
        hi.resize(K);
        for (int u = 0; u < K; u++) {
            int v = 0;
            for (int j = 0; j < n; j++)
                if (wt(u & cols[j]) % 2)
                    v |= 1 << j;
            G.push_back(v);
            hi[v >> (n - d)] = v;
        }
        for (int i = 0; i < K; i++)
            assert((hi[i] >> (n - d)) == i);
        // Bit j means that the coset passes the necessary tests for j active lines.
        Vec good;
        ok.resize(M);
        for (int i = 1; i < M; i++) {
            int lo = n, up = 0;
            bool meet = true;
            for (int g : G) {
                lo = min(lo, wt(g ^ i));
                up = max(up, wt(g ^ i));
                for (int f : G)
                    if (f && !(f & (g ^ i)))
                        meet = false;
            }
            if (!meet)
                continue;
            for (int j = 1; j <= 3; j++)
                if (lo >= h - 2 * j && up <= n + 9 - h + 1 - 2 * j)
                    ok[i] |= 1 << j;
            if (ok[i] & 2)
                good.push_back(i);
        }
        id.assign(M, -1);
        for (unsigned i = 0; i < good.size(); i++)
            id[good[i]] = i;
        cache.assign(good.size() * good.size(), -1);
        single = good.size();
        for (int a : good)
            for (int b : good)
                if (a < b && b < (a ^ b) && (ok[a ^ b] & 2))
                    L.push_back({a, b, a ^ b});
        cout << h << " " << good.size() << " " << L.size() << flush;
        aut();
        cout << " reps " << reps.size() << endl;
    }
    bool compat(int a, int b, int k = 2) {
        if (!(ok[a ^ b] & (1 << k)))
            return false;
        for (int x : G)
            for (int y : G)
                if (!((a ^ x) & (b ^ y)))
                    return false;
        return true;
    }
    int single;
    bool pairOK(const Line &A, const Line &B) {
        for (int a : A)
            for (int b : B) {
                int8_t &hit = cache[single * id[a] + id[b]];
                if (hit < 0)
                    hit = compat(a, b);
                if (!hit)
                    return false;
            }
        return true;
    }
    void search() {
        long long count = 0, pairs = 0;
        for (unsigned i = 0; i < reps.size(); i++) {
            auto A = L[reps[i]];
            vector<Line> bs;
            for (auto &B : L)
                if (pairOK(A, B))
                    bs.push_back(B);
            count += bs.size();

            // One first line per orbit. Both remaining lines must be pairwise
            // compatible. The final tests include all three 1 versus 2 splits.
            for (unsigned j = 0; j < bs.size(); j++)
                for (unsigned k = j + 1; k < bs.size(); k++) {
                    auto &B = bs[j], &C = bs[k];
                    bool good = 1;
                    if (!pairOK(B, C))
                        continue;
                    pairs++;
                    for (int a : A)
                        for (int b : B)
                            for (int c : C)
                                if (good && (!compat(a, b ^ c, 3) || !compat(b, a ^ c, 3) ||
                                             !compat(c, a ^ b, 3)))
                                    good = 0;
                    assert(!good);
                }
        }
        cout << "total pairs " << count << " cliques " << pairs << " no triples" << endl;
    }
};
int main() {
    two_triples();
    groups(3, 3);
    for (int width : {1, 3, 5})
        groups(2, width);
    vector<Vec> nine = {{1, 1, 1, 2, 3}, {1, 1, 2, 4, 6}};
    vector<Vec> ten = {{1, 1, 1, 1, 1, 1, 2, 2, 3, 3},
                       {1, 1, 1, 1, 2, 2, 4, 4, 6, 6},
                       {1, 1, 2, 2, 4, 4, 8, 8, 15, 15}};
    cover(9, nine);
    cover(10, ten);
    for (auto &seed : nine)
        Case(9, seed).search();
    for (auto &seed : ten)
        Case(10, seed).search();
    cout << "All three-line exclusions passed\n";
}
