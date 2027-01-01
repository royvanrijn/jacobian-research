// Two isolated weight-11 words in a marked length-35 code.
// See BINARY_RESIDUALS.md for the reduction.  GCC 13, C++17.
#ifdef NDEBUG
#error Enable assertions
#endif
#include <algorithm>
#include <array>
#include <bitset>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <set>
#include <unordered_map>
#include <vector>

using namespace std;
int wt(int x) { return __builtin_popcount(x); }
int fold(int w, int n) { return min(w, n - w); }
int first(int x) { assert(x); return __builtin_ctz(x); }

// Same exact color matching as in check_binary_involutions.cpp.
// Hashes only group candidates for an exact isomorphism test.
// Match the color on every nonzero vector under a linear bijection.
using Key = std::array<int, 128>;
template <int dim> struct Catalogue {
    static constexpr int Q = 1 << dim;
    struct Item {
        Key color{};
    };
    unordered_map<uint64_t, vector<Item>> store;
    long total = 0;
    bool exists(const Key &colors) {
        uint64_t hash = 0;
        for (int i = 1; i < Q; i++) {
            uint64_t a = (uint64_t)colors[i] * 1234567891234567891ul;
            hash += a * a * a;
        }
        auto &list = store[hash];
        for (const auto &item : list) {
            int images[128] = {};
            auto dfs = [&](auto &fn, int m) -> bool {
                if (m == dim)
                    return true;
                int H = 1 << m;
                for (int j = 1; j < Q; j++) {
                    if (colors[j] != item.color[H])
                        continue;
                    bool ok = true;
                    for (int k = 0; k < H; k++) {
                        int x = j ^ images[k];
                        if (!x || colors[x] != item.color[H + k]) {
                            ok = false;
                            break;
                        }
                        images[H + k] = x;
                    }
                    if (ok && fn(fn, m + 1))
                        return true;
                }
                return false;
            };
            if (dfs(dfs, 0))
                return true;
        }
        // Reorder the basis, taking rare colors first.
        list.emplace_back();
        auto &item = list.back();
        bool part[128] = {true};
        int basis[128] = {};
        for (int h = 1; h < Q; h *= 2) {
            int b = 0, r = 10000;
            for (int j = 1; j < Q; j++)
                if (!part[j]) {
                    int c = 0;
                    for (int i = 1; i < Q; i++)
                        c += colors[i] == colors[j];
                    if (c < r)
                        b = j, r = c;
                }
            for (int j = 0; j < h; j++) {
                int x = basis[j + h] = basis[j] ^ b;
                part[x] = true;
                item.color[j + h] = colors[x];
            }
        }
        total++;
        return false;
    }
};

using Bits = unsigned __int128;
Bits bit(int i) { return Bits(1) << i; }
int low(Bits x) {
    assert(x);
    return uint64_t(x) ? __builtin_ctzll(x) : 64 + __builtin_ctzll(x >> 64);
}
bool ordered(int x, int tied) { return !((x >> 1) & ~x & tied); }
int ties(int x, int tied) { return tied & ~(x ^ (x >> 1)); }

// Intersection size r, difference size m, remaining length n.
// The remaining code has checks [I_d | P].  Store its ten extra columns.
using Base = array<int, 10>;
template<int r> struct Bases {
    static constexpr int d = r + 3, n = d + 10, Q = 1 << d;
    Catalogue<d> seen;
    vector<Base> list;
    int col[n]{};
    Bits far[Q]{};

    void save() {
        Key colors{};
        if (r == 1) {
            for (int i : col) ++colors[i];
        } else {
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < i; ++j) ++colors[col[i] ^ col[j]];
            // Each pair sum occurs at most floor(n/2) times.
            for (int i : col) colors[i] = 10;
        }
        if (seen.exists(colors)) return;
        Base p;
        copy(col + d, col + n, p.begin());
        list.push_back(p);
    }

    // Only r=1 can have repeated check columns. Multiplicity at most two.
    void multisets(int k, int start, int sum, Key &counts) {
        if (k == n) {
            if (!sum) save();
            return;
        }
        for (int i = start; i < Q; ++i) if (counts[i] < 2) {
            col[k] = i;
            ++counts[i];
            multisets(k + 1, i, sum ^ i, counts);
            --counts[i];
        }
    }

    void sets(int k, Bits choices, int sum, int tied) {
        if (k == n - 1) choices &= bit(sum);
        while (choices) {
            int i = low(choices);
            choices ^= bit(i);
            if (k > d && wt(i) < wt(col[d])) continue;
            if (!ordered(i, tied)) continue;
            col[k] = i;
            if (k == n - 1) {
                save();
                continue;
            }
            Bits next = choices;
            if (r == 4) {
                next &= far[i];
                for (int j = d; j < k; ++j) next &= ~bit(i ^ col[j]);
            }
            sets(k + 1, next, sum ^ i, ties(i, tied));
        }
    }

    void run() {
        Key counts{};
        for (int i = 0; i < d; ++i) counts[col[i] = 1 << i] = 1;
        if (r == 1) {
            multisets(d, 1, Q - 1, counts);
            return;
        }
        Bits start = 0;
        for (int i = 1; i < Q; ++i) {
            if (wt(i) >= (r == 4 ? 3 : 2)) start |= bit(i);
            for (int j = 1; j < Q; ++j)
                if (wt(i ^ j) >= 2) far[i] |= bit(j);
        }
        sets(d, start, Q - 1, Q / 2 - 1);
    }
};

// Reorder the 511 messages by extending a basis one vector at a time.
// The scores affect traversal only. At each step choose a coset of the
// current span maximizing total score.
using Table = array<int, 512>;
Table basis_order(const Table &score) {
    Table b{};
    for (int h = 1; h < 512; h *= 2) {
        bool seen[512]{};
        for (int i = 0; i < h; ++i) seen[b[i]] = true;
        int best = -1, p = 0;
        for (int j = 1; j < 512; ++j) if (!seen[j]) {
            int s = 0;
            for (int i = 0; i < h; ++i) {
                seen[b[i] ^ j] = true;
                s += score[b[i] ^ j];
            }
            if (s > best) best = s, p = j;
        }
        assert(p);
        for (int i = 0; i < h; ++i) b[i + h] = b[i] ^ p;
    }
    return b;
}

template<int m> using Columns = array<int, m>;

// Sort the m columns after translating each possible column to zero.
template<int m> Columns<m> normalize(Columns<m> f) {
    Columns<m> best = f;
    sort(best.begin(), best.end());
    for (int i : f) {
        Columns<m> u = f;
        for (int &x : u) x ^= i;
        sort(u.begin(), u.end());
        best = min(best, u);
    }
    return best;
}

// Enumerate maps to the m-bit quotient for one difference block.
// Row choices are indexed by their low m-1 bits.
template<int m> struct Extensions {
    static constexpr int size = 1 << (m - 1);
    using Mask = bitset<size>;
    Mask allowed[7][size], sorted[size];
    Table value{}, b{};
    struct Test { int j, w; };
    vector<Test> tests[9];
    set<Columns<m>> maps;

    static int rep(int x) { return m % 2 ? x | ((wt(x) % 2) * size) : x; }

    Extensions() {
        for (int i = 0; i < size; ++i)
            for (int j = 0; j < size; ++j) {
                for (int w = 2; w <= 6; ++w)
                    if (w + fold(wt(rep(i ^ j)), m) >= 7) allowed[w][j].set(i);
                if (ordered(rep(i), j)) sorted[j].set(i);
            }
    }

    void extend(int k, int tied) {
        int h = 1 << k;
        Mask ok = sorted[tied];
        for (auto [j, w] : tests[k]) {
            ok &= allowed[w][value[j]];
            if (ok.none()) return;
        }
        for (int i = ok._Find_first(); i < size; i = ok._Find_next(i)) {
            for (int j = 0; j < h; ++j) value[j + h] = value[j] ^ i;
            if (k < 8) {
                extend(k + 1, ties(rep(i), tied));
                continue;
            }
            if (count(value.begin(), value.end(), 0) != 512 / size) continue;
            Columns<m> columns{};
            for (int j = 1; j < 512; ++j) if (wt(b[j]) == 1)
                for (int a = 0; a < m; ++a)
                    if ((rep(value[j]) >> a) & 1) columns[a] |= b[j];
            maps.insert(normalize<m>(columns));
        }
    }

    void run(const Table &weight, int n) {
        maps.clear();
        Table score{};
        for (int i = 1; i < 512; ++i) {
            int w = fold(weight[i], n);
            assert(w >= 7 - m / 2);
            score[i] = w == 2 ? 1000 : w == 3 ? 256 : w == 4 ? 38 : w == 5 ? 8 : w == 6;
        }
        b = basis_order(score);
        for (int k = 0; k < 9; ++k) {
            tests[k].clear();
            int h = 1 << k;
            for (int j = 0; j < h; ++j) {
                int w = fold(weight[b[j + h]], n);
                if (w <= 6) tests[k].push_back({j, w});
            }
            sort(tests[k].begin(), tests[k].end(), [](Test a, Test b) { return a.w < b.w; });
        }
        // Sort all m bits for odd m, the free m-1 bits for even m.
        extend(0, (1 << (m - 2 + m % 2)) - 1);
    }
};

// Only needed for r=3. Enumerate permutations of the 16 distinct
// check columns induced by invertible linear maps in six dimensions.
struct BasePermutations {
    int col[16], index[64], image[64]{};
    using Action = array<int, 9>;
    vector<Action> actions;
    explicit BasePermutations(const Base &p) {
        fill(index, index + 64, -1);
        for (int i = 0; i < 16; ++i) {
            col[i] = i < 6 ? 1 << i : p[i - 6];
            index[col[i]] = i;
        }
        extend(0);
        assert(!actions.empty());
    }
    void extend(int k) {
        if (k == 6) {
            // The input word has last systematic bit zero. Permute it,
            // then add ones if necessary to restore this convention.
            Action a{};
            for (int i = 0; i < 16; ++i) {
                int dest = index[image[col[i]]] - 6;
                if (dest < 0) continue;
                int form = 0;
                if (i < 6) {
                    for (int j = 0; j < 9; ++j)
                        if ((col[6 + j] >> i) & 1) form |= 1 << j;
                } else if (i < 15) form = 1 << (i - 6);
                if (dest == 9) for (int &x : a) x ^= form;
                else a[dest] ^= form;
            }
            actions.push_back(a);
            return;
        }
        int h = 1 << k;
        for (int i : col) {
            bool ok = true;
            for (int j = 0; j < h; ++j) {
                int x = image[h + j] = image[j] ^ i;
                if (!x || ((index[h + j] < 0) != (index[x] < 0))) {
                    ok = false;
                    break;
                }
            }
            if (ok) extend(k + 1);
        }
    }
    vector<int> representatives(const vector<Columns<8>> &maps) const {
        set<Columns<8>> seen;
        vector<int> chosen;
        for (int i = 0; i < int(maps.size()); ++i) {
            if (seen.count(maps[i])) continue;
            chosen.push_back(i);
            for (const auto &a : actions) {
                Columns<8> f{};
                for (int j = 0; j < 8; ++j)
                    for (int l = 0; l < 9; ++l)
                        if ((maps[i][j] >> l) & 1) f[j] ^= a[l];
                auto key = normalize<8>(f);
                assert(binary_search(maps.begin(), maps.end(), key));
                seen.insert(key);
            }
        }
        return chosen;
    }
};

// For a nonconstant message, test all eight translates by x,y,ones.
template<int r> int compatible(int w, int j, int k) {
    constexpr int m = 11 - r, n = 13 + r;
    int mask = 0;
    for (int t = 0; t <= r; ++t) {
        bool ok = true;
        for (int a : {0, 1}) for (int b : {0, 1}) for (int c : {0, 1}) {
            int common = (a ^ b ^ c) ? r - t : t;
            int left = (a ^ c) ? m - j : j;
            int right = (b ^ c) ? m - k : k;
            int total = common + left + right + (c ? n - w : w);
            if (total < 11) ok = false;
            if (total == 11) {
                int u = common + left, v = common + right;
                if (!u || u > 4 || !v || v > 4) ok = false;
            }
        }
        if (ok) mask |= 1 << t;
    }
    return mask;
}

// Fill the r common bits by another linear map. No coordinate
// permutations are needed here. Each mask is indexed by a weight.
template<int r> struct Join {
    static constexpr int m = 11 - r, n = 13 + r;
    static constexpr int all = (1 << (r + 1)) - 1;
    int ok[n + 1][m + 1][m + 1]{};
    int rows[all + 1][1 << r]{};
    Table allowed{}, value{}, b{};
    long pairs = 0, feasible = 0, complete = 0;

    Join() {
        for (int w = 0; w <= n; ++w)
            for (int j = 0; j <= m; ++j)
                for (int k = 0; k <= m; ++k) ok[w][j][k] = compatible<r>(w, j, k);
        for (int a = 0; a <= all; ++a)
            for (int i = 0; i < (1 << r); ++i)
                for (int j = 0; j < (1 << r); ++j)
                    if ((a >> wt(i ^ j)) & 1) rows[a][i] |= 1 << j;
    }
    bool extend(int h) {
        if (h == 512) return true;
        int choices = rows[all][0];
        for (int j = 0; j < h && choices; ++j)
            choices &= rows[allowed[b[h + j]]][value[j]];
        while (choices) {
            int i = first(choices);
            choices &= choices - 1;
            for (int j = 0; j < h; ++j) value[h + j] = value[j] ^ i;
            if (extend(2 * h)) return true;
        }
        return false;
    }
    void test(const Table &w, const Table &left, const Table &right) {
        ++pairs;
        for (int i = 1; i < 512; ++i) {
            if (!left[i] && !right[i]) return;
            allowed[i] = ok[w[i]][left[i]][right[i]];
            if (!allowed[i]) return;
        }
        ++feasible;
        Table score{};
        for (int i = 1; i < 512; ++i) score[i] = (1 << r) - wt(rows[allowed[i]][0]);
        b = basis_order(score);
        if (extend(1)) ++complete;
    }
};

template<int r> void run() {
    constexpr int m = 11 - r, n = 13 + r;
    Bases<r> bases;
    bases.run();
    Extensions<m> lifts;
    Join<r> join;
    long total = 0;
    for (const Base &p : bases.list) {
        Table w{}, check{};
        int sum = (1 << (n - 10)) - 1;
        for (int x : p) sum ^= x;
        assert(sum == 0);
        for (int i = 1; i < 512; ++i) {
            check[i] = check[i & (i - 1)] ^ p[first(i)];
            w[i] = wt(check[i]) + wt(i);
        }
        lifts.run(w, n);
        if (lifts.maps.empty()) continue;
        vector<Columns<m>> maps(lifts.maps.begin(), lifts.maps.end());
        total += maps.size();
        vector<Table> weights(maps.size());
        for (int j = 0; j < int(maps.size()); ++j) {
            int zeros = 1;
            assert(maps[j][0] == 0);
            for (int i = 1; i < 512; ++i) {
                int u = 0;
                for (int x : maps[j]) u += __builtin_parity(i & x);
                assert(fold(w[i], n) + fold(u, m) >= 7);
                zeros += u == 0;
                weights[j][i] = u;
            }
            assert(zeros == (1 << (10 - m)));
        }
        if constexpr (r == 3) {
            // Reduce the first map only. Keep the second unrestricted.
            for (int i : BasePermutations(p).representatives(maps))
                for (const auto &h : weights) join.test(w, weights[i], h);
        } else {
            for (int i = 0; i < int(maps.size()); ++i)
                for (int j = 0; j <= i; ++j) join.test(w, weights[i], weights[j]);
        }
    }
    cout << r << ' ' << bases.list.size() << ' ' << total << ' ' << join.pairs
         << ' ' << join.feasible << ' ' << join.complete << endl;
    assert(join.feasible > 0 && !join.complete);
}

int main() {
    // At overlap three, (w,j,k)=(6,1,1) forces three common ones,
    // giving weight 11 meeting both words in four positions.
    assert(compatible<3>(6, 1, 1) == 8);
    assert(!compatible<3>(6, 0, 1));
    // Check the final search on a prescribed linear map, then force
    // equal images of two nonzero messages and a nonzero image of their sum.
    Join<3> small;
    for (int i = 1; i < 512; ++i) {
        small.b[i] = i;
        small.allowed[i] = 1 << wt(i & 7);
    }
    assert(small.extend(1));
    small.allowed[1] = small.allowed[2] = 1;
    assert(!small.extend(1));

    cout << "overlap bases maps pairs feasible complete" << endl;
    run<1>();
    run<2>();
    run<3>();
    run<4>();
}
