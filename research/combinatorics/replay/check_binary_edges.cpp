// Second residuals for m(11,2). See BINARY_EDGES.md for the scope of
// each exhaustive test. Run with --list to write class representatives.
// Systematic parity checks [I_h | P] for binary codes containing ones.
// Each P[i] is the check portion of the ith systematic generator row.
#ifdef NDEBUG
#error Enable assertions
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <unordered_map>
#include <vector>
using namespace std;
using P = array<unsigned char, 10>;
using U = uint64_t;
int wt(int x) { return __builtin_popcount(x); }
int low(unsigned x) {
    assert(x);
    return __builtin_ctz(x);
}
// Score only changes traversal. b records the whole change of basis.
using Table = array<int, 512>;
Table order(const Table &score, int q) {
    Table b{};
    for (int h = 1; h < q; h *= 2) {
        bool seen[512]{};
        for (int i = 0; i < h; ++i)
            seen[b[i]] = true;
        int best = -1, p = 0;
        for (int j = 1; j < q; ++j)
            if (!seen[j]) {
                int s = 0;
                for (int i = 0; i < h; ++i) {
                    seen[b[i] ^ j] = true;
                    s += score[b[i] ^ j];
                }
                if (s > best)
                    best = s, p = j;
            }
        assert(p);
        for (int i = 0; i < h; ++i)
            b[i + h] = b[i] ^ p;
    }
    return b;
}

using Color = uint32_t;
struct Config {
    int col[18], cnt[256]{};
    Color color[256];
    U hash = 0;
    int n, h;
    Config(int n, int h, const P &p) : n(n), h(h) {
        assert(h >= 0 && h <= 8 && n <= 18);
        int q = 1 << h;
        for (int i = 0; i < n; ++i)
            ++cnt[col[i] = i < h ? 1 << i : p[i - h]];
        // On the check space use the transform of a function of the
        // dual weights to refine multiplicities. Only equality is used.
        for (int i = 0; i < q; ++i)
            color[i] = cnt[i];
        auto transform = [&]() {
            for (int j = 1; j < q; j *= 2)
                for (int a = 0; a < q; a += 2 * j)
                    for (int b = a; b < a + j; ++b) {
                        Color x = color[b], y = color[b + j];
                        color[b] = x + y;
                        color[b + j] = x - y;
                    }
        };
        transform();
        for (int i = 0; i < q; ++i) {
            Color x = (color[i] + 37) * 0x9e3779b9u;
            color[i] = x ^ (x >> 13);
        }
        transform();
        for (int i = 0; i < n; ++i) {
            U a = U(color[col[i]]) * 0x9e3779b97f4a7c15ULL;
            a ^= a >> 31;
            hash += a * a * a;
        }
    }
    // Send an ordered basis chosen among the columns of this
    // configuration to columns of b. Check *all* newly determined
    // points at every step. Counting is used only for simple sets.
    long match(const Config &b, bool stop) const {
        int basis[256]{}, image[256]{};
        bool used[256]{true};
        unsigned options[8]{};
        for (int k = 0; k < h; ++k) {
            int f = 1 << k, best = 100, v = -1;
            for (int i = 0; i < n; ++i)
                if (!used[col[i]]) {
                    int x = col[i];
                    unsigned mask = 0;
                    for (int j = 0; j < n; ++j)
                        if (color[x] == b.color[b.col[j]] && cnt[x] == b.cnt[b.col[j]])
                            mask |= 1u << j;
                    if (!mask)
                        return 0;
                    if (wt(mask) < best)
                        best = wt(mask), options[k] = mask, v = x;
                }
            assert(v >= 0);
            for (int j = 0; j < f; ++j)
                used[basis[f + j] = basis[j] ^ v] = true;
        }
        auto extend = [&](auto &fn, int k) -> long {
            if (k == h)
                return 1;
            assert(k < 8);
            long total = 0;
            int f = 1 << k;
            for (unsigned m = options[k]; m; m &= m - 1) {
                int v = b.col[low(m)];
                bool ok = true;
                for (int j = 0; j < f; ++j) {
                    int y = image[f + j] = image[j] ^ v, x = basis[f + j];
                    if (!y || cnt[x] != b.cnt[y] || color[x] != b.color[y]) {
                        ok = false;
                        break;
                    }
                }
                if (ok)
                    total += fn(fn, k + 1);
                if (stop && total)
                    return total;
            }
            return total;
        };
        return extend(extend, 0);
    }
};
struct Catalog {
    unordered_multimap<U, int> seen;
    vector<P> list;
    void insert(int n, int h, const P &p) {
        Config a(n, h, p);
        auto [i, end] = seen.equal_range(a.hash);
        for (; i != end; ++i)
            if (a.match(Config(n, h, list[i->second]), true)) {
                // Keep the result independent of parallel scheduling.
                auto &r = list[i->second];
                r = min(r, p);
                return;
            }
        seen.emplace(a.hash, list.size());
        list.push_back(p);
    }
};
// The new t-bit block has last bit zero on lifts of the parent
// generators. Its other t-1 bits are free except that their sum over
// the parent basis must be zero. Thus assign them on the first k-2
// generators, using an arbitrary basis order on this quotient.
struct Lift {
    int n, k, t, h, d, q;
    Catalog cat;
    unsigned allowed[10][256]{}, sorted[256]{};
    Table b{}, val{};
    struct Test {
        int index, w;
    };
    vector<Test> tests[9];
    int row[10]{};
    Lift(int n, int k, int t) : n(n), k(k), t(t), h(n - k), d(h + 1 - t), q(1 << (k - 2)) {
        assert(t <= 6 && d >= 0 && k >= 2 && k <= 10);
        int size = 1 << (t - 1);
        for (int i = 0; i < size; ++i)
            for (int j = 0; j < size; ++j) {
                if (!((i >> 1) & ~i & j))
                    sorted[j] |= 1u << i;
                int u = wt(i ^ j);
                for (int w = 1; w < t; ++w)
                    if (w + min(u, t - u) >= t)
                        allowed[w][j] |= 1u << i;
            }
    }
    void extend(const P &p, int a, int ties) {
        int f = 1 << a;
        if (f == q) {
            P r{};
            int last = 0;
            for (int i = 0; i < k - 2; ++i) {
                int v = val[row[i]];
                r[i] = p[i] | (v << d);
                last ^= v;
            }
            r[k - 2] = p[k - 2] | (last << d);
            r[k - 1] = ((1 << (t - 1)) - 1) << d;
            cat.insert(n, h, r);
            return;
        }
        unsigned ok = sorted[ties];
        for (auto [j, w] : tests[a]) {
            ok &= allowed[w][val[j]];
            if (!ok)
                return;
        }
        for (; ok; ok &= ok - 1) {
            int v = low(ok);
            for (int j = 0; j < f; ++j)
                val[f + j] = val[j] ^ v;
            extend(p, a + 1, ties & ~(v ^ (v >> 1)));
        }
    }
    void run(const P &p) {
        Table z{}, weight{}, score{};
        for (int i = 1; i < q; ++i) {
            z[i] = z[i & (i - 1)] ^ p[low(i)];
            int w = wt(i) + wt(z[i]);
            weight[i] = min(w, n - t - w);
            assert(weight[i] >= (t + 1) / 2);
            if (weight[i] < t)
                score[i] = 1 << ((t - weight[i]) * 3);
        }
        b = order(score, q);
        for (int a = 0, f = 1; f < q; ++a, f *= 2) {
            tests[a].clear();
            for (int i = 0; i < f; ++i) {
                int u = b[i + f], w = weight[u];
                if (wt(u) == 1)
                    row[low(u)] = i + f;
                if (w < t)
                    tests[a].push_back({i, w});
            }
            sort(tests[a].begin(), tests[a].end(), [](Test x, Test y) { return x.w < y.w; });
        }
        extend(p, 0, t >= 2 ? (1 << (t - 2)) - 1 : 0);
    }
};

map<array<int, 3>, vector<P>> data_sets;
const vector<P> &generate(int n, int k, int t) {
    auto [it, fresh] = data_sets.try_emplace(array<int, 3>{n, k, t});
    auto &list = it->second;
    if (!fresh)
        return list;
    if (k == 1) {
        if (t == n)
            list.push_back(P{(unsigned char)((1 << (n - 1)) - 1)});
        return list;
    }
    if (t > n / 2 || t > n - k + 1)
        return list;
    int g = 0;
    for (int i = 0; i < k; i++)
        g += (t + (1 << i) - 1) >> i;
    if (g > n)
        return list;
    Lift lift(n, k, t);
    for (int i = (t + 1) / 2; i <= n - t; ++i) {
        const auto &parents = generate(n - t, k - 1, i);
        if (k < 10) {
            for (const auto &p : parents)
                lift.run(p);
        } else {
// Different threads deduplicate independently. Merge by the
// very same equivalence test after the parallel loop.
#pragma omp parallel
            {
                Lift local(n, k, t);
#pragma omp for schedule(dynamic, 8) nowait
                for (size_t j = 0; j < parents.size(); ++j)
                    local.run(parents[j]);
#pragma omp critical
                for (auto &p : local.cat.list)
                    lift.cat.insert(n, n - k, p);
            }
        }
    }
    swap(list, lift.cat.list);
    sort(list.begin(), list.end());
    return list;
}
using Labels = array<int, 6>;
Labels normal(Labels a) {
    Labels best = a;
    sort(best.begin(), best.end());
    for (int u : a) {
        Labels r = a;
        for (int &x : r)
            x ^= u;
        sort(r.begin(), r.end());
        best = min(best, r);
    }
    return best;
}
// Six coordinates modulo constants. The final coordinate is zero.
// With quick=true, try to find two onto maps with disjoint nonzero
// kernels. Otherwise enumerate all first maps up to permutation.
struct Blocks {
    unsigned allowed[6][32]{}, sorted[16]{};
    Table val{}, b{}, w{}, z{};
    vector<pair<int, int>> tests[9];
    vector<Labels> list;
    int n;
    bool quick = false, found = false, has_single = false;
    int cap;
    // When the maximum clique count is 0 or 1 at N=34, keep all
    // determined weight-six words, starting with the difference block.
    static constexpr int block = 63 << 17;
    int six[1024];
    int degree[10][1024];
    bool add_sixes(int k, int &num) {
        int *c = degree[k + 1];
        copy(degree[k], degree[k] + num, c);
        auto add = [&](int y) {
            c[num] = 0;
            for (int i = 0; i < num; ++i)
                if (wt(y ^ six[i]) == 6) {
                    if (++c[i] > 2 * cap || ++c[num] > 2 * cap)
                        return false;
                }
            six[num++] = y;
            return true;
        };
        for (int i = 1 << k; i < (2 << k); ++i) {
            int x = z[b[i]];
            if (wt(x) > 8)
                x ^= (1 << 17) - 1;
            int y = val[i];
            if (wt(y) > 3)
                y ^= 63;
            if (wt(x) + wt(y) != 6)
                continue;
            int word = x | (y << 17);
            if (!add(word))
                return false;
            if (wt(y) == 3 && !add(word ^ block))
                return false;
        }
        return true;
    }
    // Break ties among edges attaining the maximum by an invariant
    // of their second residual. A hash collision only retains a tie.
    bool least(int num) const {
        int word[2048];
        for (int i = 0; i < 512; ++i) {
            word[4 * i] = z[b[i]] | (val[i] << 17);
            word[4 * i + 1] = word[4 * i] ^ block;
            word[4 * i + 2] = word[4 * i] ^ ((1 << 23) - 1);
            word[4 * i + 3] = word[4 * i + 1] ^ ((1 << 23) - 1);
        }
        auto score = [&](int mask) {
            unsigned counts[23]{};
            for (int x : word) {
                unsigned t = x & ~mask;
                if (wt(t) != 4)
                    continue;
                for (; t; t &= t - 1)
                    ++counts[low(t)];
            }
            U h = 0;
            for (U x : counts) {
                U a = x * 0x9e3779b97f4a7c15ULL;
                a ^= a >> 31;
                h += a * a * a;
            }
            return h;
        };
        assert(degree[9][0] == 2 * cap);
        U key = score(block);
        for (int i = 1; i < num; ++i)
            if (degree[9][i] == 2 * cap && score(six[i]) < key)
                return false;
        return true;
    }
    vector<pair<int, int>> extra[9];
    explicit Blocks(int n, const P &p, bool quick_mode = false, int limit = -1)
        : n(n), quick(quick_mode), cap(limit) {
        six[0] = block;
        degree[0][0] = 0;
        assert(cap < 0 || (n == 17 && cap <= 1 && !quick));
        for (int i = 0; i < 32; ++i)
            for (int j = 0; j < 32; ++j) {
                if (j < 16 && !((i >> 1) & ~i & j))
                    sorted[j] |= 1u << i;
                int a = wt(i ^ j);
                for (int t = 3; t <= 5; ++t)
                    if (t + min(a, 6 - a) >= 6)
                        allowed[t][j] |= 1u << i;
            }
        Table score{};
        for (int i = 1; i < 512; ++i) {
            z[i] = z[i & (i - 1)] ^ p[low(i)] ^ (1 << (n - 10 + low(i)));
            w[i] = wt(z[i]);
            int t = min(w[i], n - w[i]);
            score[i] = t == 3 ? 256 : t == 4 ? 38 : t == 5 ? 8 : 0;
        }
        b = order(score, 512);
        for (int k = 0; k < 9; ++k) {
            int h = 1 << k;
            for (int j = 0; j < h; ++j) {
                int y = w[b[j + h]], t = min(y, n - y);
                if (t <= 5)
                    tests[k].push_back({t, j});
            }
            sort(tests[k].begin(), tests[k].end());
        }
        extend(0, 15, val, false);
        sort(list.begin(), list.end());
        assert(adjacent_find(list.begin(), list.end()) == list.end());
    }
    bool extend(int k, int tied, Table &v1, bool second, int count6 = 1) {
        int h = 1 << k;
        unsigned choices = sorted[tied];
        for (auto [t, j] : tests[k]) {
            choices &= allowed[t][v1[j]];
            if (!choices)
                return false;
        }
        // The extra weight-five test is precisely nonvanishing.
        if (second)
            for (auto [t, j] : extra[k]) {
                choices &= allowed[t][v1[j]];
                if (!choices)
                    return false;
            }
        for (; choices; choices &= choices - 1) {
            int v = low(choices);
            for (int j = 0; j < h; ++j)
                v1[h + j] = v1[j] ^ v;
            int num = count6;
            if (cap >= 0 && !add_sixes(k, num))
                continue;
            if (k < 8) {
                if (extend(k + 1, tied & ~(v ^ (v >> 1)), v1, second, num))
                    return true;
                continue;
            }
            if (count(v1.begin(), v1.end(), 0) != 16)
                continue;
            if (second)
                return true;
            if (quick) {
                has_single = true;
                for (int l = 0; l < 9; ++l) {
                    extra[l].clear();
                    for (int i = 0; i < (1 << l); ++i)
                        if (!v1[i + (1 << l)])
                            extra[l].push_back({5, i});
                }
                Table v2{};
                if (extend(0, 15, v2, true)) {
                    found = true;
                    return true;
                }
                continue;
            }
            Labels f{};
            for (int i = 1; i < 512; ++i)
                if (wt(b[i]) == 1)
                    for (int j = 0; j < 5; ++j)
                        if ((v1[i] >> j) & 1)
                            f[j] |= b[i];
            Labels s = f;
            sort(s.begin(), s.end());
            if (s == normal(f) && (cap < 0 || least(num)))
                list.push_back(s);
        }
        return false;
    }
};
// Linear actions on the systematic quotient coordinates, derived from
// all permutations of the parity-check set under linear bijections.
using Action = array<int, 512>;
vector<Action> actions(int n, const P &p) {
    int d = n - 10;
    Config a(n, d, p);
    int index[256], image[256]{};
    fill(index, index + 256, -1);
    for (int i = 0; i < n; ++i)
        index[a.col[i]] = i;
    vector<Action> all;
    auto search = [&](auto &fn, int k) -> void {
        if (k == d) {
            Action u{};
            for (int i = 0; i < n; ++i) {
                int dest = index[image[a.col[i]]] - d;
                if (dest < 0)
                    continue;
                int form = 0;
                if (i < d) {
                    for (int j = 0; j < 9; ++j)
                        if ((p[j] >> i) & 1)
                            form |= 1 << j;
                } else if (i < d + 9)
                    form = 1 << (i - d);
                if (dest == 9)
                    for (int j = 0; j < 9; ++j)
                        u[1 << j] ^= form;
                else
                    u[1 << dest] ^= form;
            }
            for (int i = 1; i < 512; ++i)
                u[i] = u[i & (i - 1)] ^ u[i & -i];
            all.push_back(u);
            return;
        }
        assert(k < 8);
        int h = 1 << k;
        for (int i = 0; i < n; ++i) {
            bool ok = true;
            for (int j = 0; j < h; ++j) {
                int x = image[h + j] = image[j] ^ a.col[i];
                if (!x || a.color[h + j] != a.color[x] || a.cnt[h + j] != a.cnt[x]) {
                    ok = false;
                    break;
                }
            }
            if (ok)
                fn(fn, k + 1);
        }
    };
    search(search, 0);
    assert(long(all.size()) == a.match(a, false));
    return all;
}
vector<int> representatives(int n, const P &p, const vector<Labels> &list) {
    vector<int> reps;
    vector<bool> seen(list.size());
    if (list.empty())
        return reps;
    auto all = actions(n, p);
    for (size_t i = 0; i < list.size(); ++i)
        if (!seen[i]) {
            reps.push_back(i);
            for (const auto &u : all) {
                Labels g = list[i];
                for (int &x : g)
                    x = u[x];
                auto key = normal(g);
                auto it = lower_bound(list.begin(), list.end(), key);
                assert(it != list.end() && *it == key);
                seen[it - list.begin()] = true;
            }
        }
    return reps;
}
using Bytes = array<unsigned char, 512>;
struct Map {
    Bytes value;
    Labels forms;
    int kernel[15];
    Map(const Labels &f, const Blocks &g) : forms(f) {
        int z = 0;
        for (int i = 0; i < 512; ++i) {
            int w = 0;
            for (int j : f)
                w += __builtin_parity(g.b[i] & j);
            value[i] = w;
            if (i) {
                int t = g.w[g.b[i]];
                assert(min(t, g.n - t) + min(w, 6 - w) >= 6);
                if (!w) {
                    assert(z < 15);
                    kernel[z++] = i;
                }
            }
        }
        assert(z == 15);
    }
};
// All eight translates, with nonzero intersections against the
// three fixed supports. Return a mask indexed by the common weight.
int valid(int n, int w, int j, int k) {
    int mask = 0;
    for (int t = 0; t <= 5; ++t) {
        bool ok = true;
        for (int a : {0, 1})
            for (int b : {0, 1})
                for (int c : {0, 1}) {
                    int i = (a ^ b ^ c) ? 5 - t : t;
                    int r = (a ^ c) ? 6 - j : j, s = (b ^ c) ? 6 - k : k;
                    if (i + r + s + (c ? n - w : w) < 11 || i + r == 0 || i + s == 0 || r + s == 0)
                        ok = false;
                }
        if (ok)
            mask |= 1 << t;
    }
    return mask;
}
struct Join {
    const Blocks &g;
    unsigned rows[64][32]{}, sorted[16]{};
    unsigned char ok[19][6][6]{};
    Bytes value{}, rule{};
    long pairs = 0, live = 0, leaves = 0;
    explicit Join(const Blocks &g) : g(g) {
        for (int i = 0; i < 512; ++i)
            perm[i] = i;
        for (int x = 0; x < 32; ++x)
            for (int i = 0; i < 32; ++i) {
                if (i < 16 && !((x >> 1) & ~x & i))
                    sorted[i] |= 1u << x;
                for (int m = 0; m < 64; ++m)
                    if ((m >> wt(i ^ x)) & 1)
                        rows[m][i] |= 1u << x;
            }
        for (int w = 0; w <= g.n; ++w)
            for (int j = 0; j < 6; ++j)
                for (int k = 0; k < 6; ++k)
                    ok[w][j][k] = valid(g.n, w, j, k);
    }
    const Map *left, *right;
    int best = INT32_MAX;
    Table perm{};
    // Build the actual marked code and count forbidden partitions.
    void finish(int t) {
        U x = 31 + (63 << 5), y = 31 + (63 << 11), all = (U(1) << (17 + g.n)) - 1;
        U basis[12]{x, y, all};
        auto bits = [](int u, const Labels &f) {
            int a = 0;
            for (int i = 0; i < 6; ++i)
                a |= __builtin_parity(u & f[i]) << i;
            return a;
        };
        for (int i = 0; i < 9; ++i) {
            int a = 1 << i, u = g.b[perm[a]];
            basis[i + 3] = (U(g.z[u]) << 17) | (bits(u, right->forms) << 11) |
                           (bits(u, left->forms) << 5) | (i == 8 ? t : value[a]);
        }
        U word[4096]{}, s[4096], r[4096];
        int p = 0, q = 0;
        for (int i = 1; i < 4096; ++i) {
            U v = word[i] = word[i & (i - 1)] ^ basis[low(i)];
            int w = __builtin_popcountll(v);
            assert(w >= 11);
            if (w == 11)
                s[p++] = v;
            if (w == 12)
                r[q++] = v;
        }
        int fail = 0;
        for (int i = 0; i < p; ++i)
            for (int j = 0; j < i; ++j)
                fail += !(s[i] & s[j]);
        if (g.n == 18)
            for (int i = 0; i < q; ++i)
                for (int j = 0; j < i; ++j)
                    fail += !(r[i] & r[j]);
        best = min(best, fail);
        assert(fail);
    }
    // Linear map to the five common positions. Impose sorted column
    // prefixes and test every sum as soon as its value is fixed.
    void extend(int h, int ties) {
        assert(h <= 256);
        unsigned choices = sorted[ties];
        for (int j = 0; j < h; ++j) {
            choices &= rows[rule[perm[h + j]]][value[j]];
            if (!choices)
                return;
        }
        if (h == 256) {
            leaves += wt(choices);
            for (; choices; choices &= choices - 1)
                finish(low(choices));
            return;
        }
        for (; choices; choices &= choices - 1) {
            int v = low(choices);
            for (int j = 0; j < h; ++j)
                value[h + j] = value[j] ^ v;
            extend(2 * h, ties & ~(v ^ (v >> 1)));
        }
    }
    void test(const Map &f, const Map &h) {
        ++pairs;
        for (int u : f.kernel)
            if (!h.value[u])
                return;
        ++live;
        left = &f;
        right = &h;
        for (int i = 1; i < 512; ++i)
            rule[i] = ok[g.w[g.b[i]]][f.value[i]][h.value[i]];
        if (g.cap >= 0) {
            Table score{};
            for (int i = 1; i < 512; ++i)
                score[i] = 32 - wt(rows[rule[i]][0]);
            perm = order(score, 512);
        }
        extend(1, 15);
    }
};

using Wide = unsigned __int128;
string decimal(Wide x) {
    return x >= 10 ? decimal(x / 10) + char('0' + x % 10) : string(1, '0' + x);
}
struct Summary {
    int triples = 0;
    bool parity = true, projective = true;
    long aut;
    Summary(int n, const P &p, int t) {
        int d = n - 10;
        int word[1024]{}, v[10]{};
        int distance = n;
        for (int i = 1; i < 1024; ++i) {
            word[i] = word[i & (i - 1)] ^ p[low(i)];
            int w = wt(i) + wt(word[i]);
            distance = min(distance, w);
            if (w == 3) {
                ++triples;
                int a = i;
                while (a && v[low(a)])
                    a ^= v[low(a)];
                if (a)
                    v[low(a)] = a;
            }
        }
        assert(word[1023] == (1 << d) - 1 && distance == t);
        int a = 1023;
        while (a && v[low(a)])
            a ^= v[low(a)];
        if (n == 17 && !a)
            parity = false;
        for (int i = 1; i < (1 << d); ++i) {
            int w = wt(i);
            for (int j : p)
                w += __builtin_parity(i & j);
            if (w == 2)
                projective = false;
        }
        Config c(n, d, p);
        aut = c.match(c, false);
        assert(aut > 0);
    }
};
void run(int n, bool save) {
    long fac = 1;
    for (int i = 1; i <= n; ++i)
        fac *= i;
    Wide total = 0;
    int histogram[64]{};
    vector<P> batches[3];
    ofstream catalogue;
    if (save)
        catalogue.open("residuals" + to_string(n) + ".txt");
    for (int t = 3; t <= n / 2; ++t) {
        auto &list = generate(n, 10, t);
        if (list.empty())
            continue;
        struct Record {
            long mass;
            int a;
            bool parity, projective, single, joint;
        };
        vector<Record> records(list.size());
#pragma omp parallel for schedule(dynamic, 64)
        for (size_t i = 0; i < list.size(); ++i) {
            const auto &p = list[i];
            Summary r(n, p, t);
            assert(fac % r.aut == 0);
            auto &u = records[i];
            u = {fac / r.aut, r.triples, r.parity, r.projective, false, false};
            if (u.parity && u.projective) {
                Blocks g(n, p, true);
                u.single = g.has_single;
                u.joint = g.found;
            }
        }
        Wide mass = 0;
        long parity = 0, distinct = 0, both = 0, single = 0, joint = 0;
        for (size_t i = 0; i < list.size(); ++i) {
            auto u = records[i];
            mass += u.mass;
            parity += u.parity;
            distinct += u.projective;
            both += u.parity && u.projective;
            single += u.single;
            joint += u.joint;
            if (u.joint) {
                assert(u.a < 64);
                ++histogram[u.a];
                if (u.a >= 11)
                    batches[2].push_back(list[i]);
                if (n == 17 && u.a <= 1)
                    batches[u.a].push_back(list[i]);
            }
            if (save) {
                for (int x : list[i])
                    catalogue << x << ' ';
                catalogue << fac / u.mass << ' ' << u.a << ' ' << u.parity << ' ' << u.projective
                          << ' ' << u.single << ' ' << u.joint << '\n';
            }
        }
        total += mass;
        cout << n << ' ' << t << ' ' << list.size() << ' ' << decimal(mass) << ' ' << parity << ' '
             << distinct << ' ' << both << ' ' << single << ' ' << joint << endl;
    }
    if (save) {
        catalogue.close();
        assert(catalogue);
    }
    assert(decimal(total) == (n == 17 ? "9039959878495946400" : "8205873566155849584000"));
    cout << "Joint by triples";
    for (int i = 0; i < 64; ++i)
        if (histogram[i])
            cout << " " << i << "=" << histogram[i];
    cout << endl;
    for (int batch = (n == 17 ? 0 : 2); batch <= 2; ++batch) {
        int cap = batch == 2 ? -1 : batch;
        long maps = 0, orbits = 0, pairs = 0, live = 0, leaves = 0;
        int best = INT32_MAX;
        for (const P &p : batches[batch]) {
            Blocks g(n, p, false, cap);
            auto reps = representatives(n, p, g.list);
            vector<Map> v;
            for (auto &f : g.list)
                v.emplace_back(f, g);
            maps += v.size();
            orbits += reps.size();
// Representatives are orbit minima. Swap blocks first if
// necessary so the smaller orbit minimum is on the left.
#pragma omp parallel
            {
                Join search(g);
#pragma omp for schedule(dynamic, 1)
                for (size_t a = 0; a < reps.size(); ++a) {
                    int i = reps[a];
                    for (size_t j = i; j < v.size(); ++j)
                        search.test(v[i], v[j]);
                }
#pragma omp critical
                {
                    pairs += search.pairs;
                    live += search.live;
                    leaves += search.leaves;
                    best = min(best, search.best);
                }
            }
        }
        if (cap < 0)
            cout << "At least eleven triples ";
        else
            cout << "Maximum " << cap << " ";
        cout << batches[batch].size() << ' ' << maps << ' ' << orbits << ' ' << pairs << ' ' << live
             << ' ' << leaves;
        if (leaves)
            cout << " minimum partitions " << best;
        cout << endl;
    }
}
int main(int argc, char **argv) {
    assert(argc == 1 || (argc == 2 && string(argv[1]) == "--list"));
    auto &small = generate(8, 4, 4);
    assert(small.size() == 1);
    Config a(8, 4, small[0]);
    assert(a.match(a, false) == 1344);
    assert(generate(6, 3, 3).empty());
    assert(valid(17, 3, 3, 3) == 12 && !valid(18, 3, 2, 3));
    cout << "n d classes mass parity distinct both single joint" << endl;
    run(17, argc == 2);
    run(18, argc == 2);
}
