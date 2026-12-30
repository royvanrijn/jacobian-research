// Nonidentity involutory actions on minimal binary [34,11] codes.
// Compile with C++17 and BMI2. Assertions must be enabled.
#ifdef NDEBUG
#error Enable assertions
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <immintrin.h>
#include <iostream>
#include <unordered_map>
#include <vector>

using namespace std;
using ul = uint64_t;
int wt(int x) { return __builtin_popcount(x); }
int lb(int x) {
    assert(x);
    return __builtin_ctz(x);
}
int par(int x) { return __builtin_parity(x); }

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

namespace lifts {
struct Task {
    int rank, pairs;
    Key fixed{};
};
vector<Task> tasks;
void queueCase(int rank, int pairs, const int *words) {
    Task task{rank, pairs};
    copy_n(words, 1 << (11 - rank), task.fixed.begin());
    tasks.push_back(task);
}
thread_local long long last;
thread_local bool singles;

thread_local int t, f, r, d, B, Q, M, mask, mk;
thread_local int F[128], A[32], z[32], ranker[32], countc[64];
thread_local int lift[16384], co[20];
thread_local int bad[1 << 20];
thread_local bool good[32][16384];

// Reduce the two lift labels modulo simultaneous swaps. Mark all
// disjoint presentations on this projective line, in the three
// possible orientations. The cache belongs to one fixed code.

// Direct control on sample labels, independent of the swap quotient.
thread_local int controls[2];
bool disjoint(int a, int b, int x, int y) {
    auto word = [](int v, int u) { return ul(v) | (ul((v ^ u) & mask) << (t + f)); };
    for (int i = 0; i < Q; ++i)
        for (int j = 0; j < Q; ++j) {
            ul X = word(lift[x] ^ F[i], a), Y = word(lift[y] ^ F[j], b);
            if (!(X & Y) || !(X & (X ^ Y)) || !(Y & (X ^ Y)))
                return true;
        }
    return false;
}

struct Line {
    int num = 0, v[30], keep;
    vector<int> xmap, ymap;
    vector<char> reject;
    int reduce(int x) {
        while (x & ~keep)
            x ^= v[lb(x & ~keep)];
        return _pext_u32(x, keep);
    }
    void init(int id, int a, int b) {
        num = id;
        xmap.assign(M, 0);
        ymap.assign(M, 0);
        fill_n(v, 30, 0);
        int u = a | b, sh = t + f - d;
        keep = (1 << (2 * sh)) - 1;
        for (int j = u; j; j &= j - 1) {
            int y = lb(j);
            int x = ((a >> y & 1) ? co[y] : 0) ^ ((b >> y & 1) ? co[y] << sh : 0);
            while (x && v[lb(x)])
                x ^= v[lb(x)];
            if (x)
                v[lb(x)] = x, keep ^= x & -x;
        }
        assert(wt(keep) < 28);
        reject.assign(1 << wt(keep), 0);
        for (int i = 1; i < M; i *= 2)
            xmap[i] = reduce(i), ymap[i] = reduce(i << sh);
        for (int i = 1; i < M; i++)
            xmap[i] = xmap[i & -i] ^ xmap[i & (i - 1)],
            ymap[i] = ymap[i & -i] ^ ymap[i & (i - 1)];
        int rem = ((1 << (t + f)) - 1) ^ u;
        for (int j = 0; j < 3; j++) {
            // Mode 0 tests the pair x,y. Modes 1 and 2 test x,x+y
            // and x+y,y respectively, in the original x,y coordinates.
            int offset = 0;
            for (int q = a & b; q; q &= q - 1)
                offset ^= xmap[co[lb(q)]];
            if (j == 1)
                for (int q = a; q; q &= q - 1)
                    offset ^= ymap[co[lb(q)]];
            if (j == 2)
                for (int q = b; q; q &= q - 1)
                    offset ^= xmap[co[lb(q)]];
            auto rec = [&](auto &fn, int left, int val) -> void {
                if (!left) {
                    reject[val] = 1;
                    return;
                }
                int c = co[lb(left)], X = xmap[c], Y = ymap[c];
                int r = left & (left - 1);
                fn(fn, r, val);
                fn(fn, r, val ^ X ^ (j == 1 ? Y : 0));
                fn(fn, r, val ^ Y ^ (j == 2 ? X : 0));
            };
            rec(rec, rem, offset);
        }
        if (controls[0] + controls[1] < 16) {
            for (int i = 0; i < 16; i++) {
                int x = (137 * i) & (M - 1), y = (277 * i + 23) & (M - 1);
                bool hit = disjoint(a, b, x, y);
                assert(hit == bool(reject[xmap[x] ^ ymap[y]]));
                ++controls[hit];
            }
        }
    }
};
thread_local Line lines[32][32];
thread_local int num = 0;
bool checkpair(int a, int b) {
    auto &L = lines[a][b];
    if (L.num != num)
        L.init(num, A[a], A[b]);
    return !L.reject[L.xmap[z[a]] ^ L.ymap[z[b]]];
}

// shifted[i][s][j] has bit l equal to good[i][64*j+(s XOR l)].
// Each block checks the single-coset conditions for 64 labels at once.
thread_local ul shifted[32][64][256], options[5][256];
thread_local int descending[16384], unequal[16384];
void dfs(int m, int eq) {
    assert((r == 4 || r == 5) && m >= 0 && m <= r);
    if (m == r) {
        cerr << "Unexcluded assignment at rank " << r << ", t=" << t << "\n";
        exit(1);
    }
    assert(m < 5);
    int H = 1 << m;
    for (int j = 0; j < M / 64; j++) {
        ul block = options[m][j];
        for (int i = 1; i < H && block; i++)
            block &= shifted[ranker[H + i]][z[i] & 63][j ^ (z[i] >> 6)];
        for (; block; block &= block - 1) {
            int x = 64 * j + __builtin_ctzll(block);
            if (descending[x] & eq)
                continue;
            if (m + 1 == r)
                ++last;
            for (int i = 0; i < H; i++)
                z[H + i] = z[i] ^ x;
            bool ok = true;
            for (int i = H; i < 2 * H && ok; i++)
                for (int b = H; b < i; b++)
                    if (!checkpair(i, b)) {
                        ok = false;
                        break;
                    }
            if (ok)
                dfs(m + 1, eq & ~unequal[x]);
        }
    }
}
void solve(int rank, int pairs, const int *fixedWords) {
    last = 0;
    singles = false;
    controls[0] = controls[1] = 0;
    t = pairs;
    f = 34 - 2 * t;
    r = rank;
    d = 11 - r;
    copy_n(fixedWords, 1 << d, F);
    assert(t >= 14 && t + f <= 20 && t + f - d <= 14);
    ++num;
    B = 1 << r;
    Q = 1 << d;
    M = 1 << (t + f - d);
    mask = (1 << t) - 1;
    int vs[32] = {};
    mk = 0;
    int eq = (((1 << (t + f)) - 1) ^ (mask)) >> 1 & ~mask;
    for (int i = 1; i < Q; i <<= 1) {
        int x = F[i];
        eq &= ~(x ^ (x >> 1));
        while (x && vs[lb(x)])
            x ^= vs[lb(x)];
        assert(x);
        vs[lb(x)] = x;
        mk |= x & -x;
    }
    assert(!(mk >> t));
    for (int j = 0; j < t + f; j++) {
        int x = 1 << j;
        while (x & mk)
            x ^= vs[lb(x & mk)];
        co[j] = _pext_u32(x, ~mk);
    }
    int full = (1 << (t + f)) - 1;
    for (int i = 1; i < Q; i++) {
        // A nonfixed word cannot be contained in, or miss, this fixed word.
        for (int a : {0, full}) {
            int T = F[i] ^ a;
            for (int j = T; j; j = (j - 1) & T)
                bad[j] = num;
        }
    }
    for (int j = 0; j < M; j++)
        lift[j] = _pdep_u32(j, ~mk);
    for (int i = 1; i < B; i++) {
        countc[i] = 0;
        for (int x = 0; x < M; x++) {
            bool ok = true;
            for (int j = 0; j < Q; j++) {
                int y = lift[x] ^ F[j], tot = wt(y) + wt((y ^ F[i]) & mask);
                if (tot < 11 || tot > 24 || bad[y | F[i]] == num) {
                    ok = false;
                    break;
                }
            }
            countc[i] += good[i][x] = ok;
        }
        if (!countc[i])
            return;
    }

    singles = true;
    for (int x = 0; x < M; x++) {
        int y = lift[x];
        descending[x] = y & ~(y >> 1);
        unequal[x] = y ^ (y >> 1);
    }
    for (int i = 1; i < B; ++i)
        for (int j = 0; j < M / 64; ++j) {
            ul s = 0;
            for (int l = 0; l < 64; l++)
                s |= ul(good[i][64 * j + l]) << l;
            shifted[i][0][j] = s;
            for (int b = 1; b < 64; b *= 2) {
                ul low = ~ul(0) / ((ul(1) << b) + 1);
                for (int l = 0; l < b; l++) {
                    s = shifted[i][l][j];
                    shifted[i][l + b][j] = ((s & low) << b) | ((s >> b) & low);
                }
            }
        }
    // The floating-point score only determines the order of the basis.
    // All exclusions use exact binary tests.
    int old = 0;
    for (int m = 0; m < r; m++) {
        int H = 1 << m, best = 0;
        double val = 1e90;
        for (int i = 1; i < B; i++) {
            double v = 1;
            for (int a = 0; a < H; a++) {
                if (i == ranker[a]) {
                    v = 1e99;
                    break;
                }
                v *= countc[i ^ ranker[a]] * 1. / M;
            }
            v *= pow(2., -wt(F[i] & ~old));
            if (v < val)
                best = i, val = v;
        }
        assert(best);
        for (int a = 0; a < H; a++) {
            A[a + H] = A[a] ^ F[best];
            ranker[a + H] = ranker[a] ^ best;
            assert(ranker[a + H]);
        }
        // Swaps at unused positions leave all earlier lifts unchanged.

        int b[20] = {}, mask = 0;
        for (int q = F[best] & ~old; q; q &= q - 1) {
            int x = co[lb(q)];
            while (x && b[lb(x)])
                x ^= b[lb(x)];
            if (x)
                b[lb(x)] = x, mask |= x & -x;
        }

        fill_n(options[m], M / 64, ul(0));
        for (int x = 0; x < M; x++)
            if (!(x & mask) && good[best][x])
                options[m][x / 64] |= ul(1) << (x % 64);
        old |= F[best];
    }
    dfs(0, eq);
}
} // namespace lifts
namespace four {
Catalogue<7> cd;
int A[16], x[8], y[8], good[16384], lo[16384], hi[16384], W[128];
long c[5];
// Enumerate six fixed columns, zero and repetitions allowed.
void marks(int m, int a) {
    if (m == 6) {
        for (int i = 1; i < 8; i++) {
            int v = wt(y[i]);
            if (v < lo[x[i]] || v > hi[x[i]])
                return;
        }
        for (int i = 0; i < 128; i++)
            W[i] = A[i % 16] ^ x[i / 16] ^ (y[i / 16] << 14);
        for (int i = 1; i < 128; i++)
            for (int j = 1; j < i; j++)
                if (!(W[i] & W[j]))
                    return;
        c[4]++;
        Key C = {};
        for (int i = 0; i < 128; i++)
            C[i] = wt(W[i] & 16383) + 16 * wt(W[i] >> 14) + 128 * (i >= 16);
        if (cd.exists(C))
            return;
        lifts::queueCase(4, 14, W);
        return;
    }
    for (int j = a; j < 8; j++) {
        for (int i = 1; i < 8; i++)
            y[i] |= par(i & j) << m;
        marks(m + 1, j);
        for (int i = 1; i < 8; i++)
            y[i] &= ~(1 << m);
    }
}
// Increasing coset labels in the three-dimensional extension.
void gen(int h) {
    c[h]++;
    if (h == 3) {
        marks(0, 0);
        return;
    }
    int H = 1 << h;
    for (int a = x[H - 1] + 16; a < 16384; a += 16) {
        bool ok = true;
        for (int i = 0; i < H; i++)
            if (!good[x[i + H] = a ^ x[i]] || x[i + H] < a) {
                ok = false;
                break;
            }
        if (ok)
            gen(h + 1);
    }
}
void run() {
    int cols[14] = {1, 2, 4, 8, 3, 5, 6, 7, 9, 10, 11, 12, 13, 14};
    for (int i = 1; i < 16; i++)
        for (int j = 0; j < 14; j++)
            A[i] |= par(i & cols[j]) << j;
    for (int a = 16; a < 16384; a += 16) {
        good[a] = 1;
        lo[a] = 0;
        hi[a] = 6;
        for (int v : A) {
            int w = wt(v ^ a);
            lo[a] = max(lo[a], 11 - 2 * w);
            hi[a] = min(hi[a], 24 - 2 * w);
            for (int i = 1; i < 16; i++)
                if (!((v ^ a) & A[i]))
                    good[a] = 0;
        }
    }
    gen(0);

    cout << "Rank 4 projection counts";
    for (long x : c)
        cout << " " << x;
    cout << endl;
    assert(c[1] == 224 && c[2] == 1792 && c[3] == 448 && c[4] == 3136);
}
} // namespace four
namespace five {
Catalogue<5> ca[18];
Catalogue<6> cd[18];
int p[120][32], col[17], A[32];

// Keep a least sorted prefix under permutations of the identity rows.
bool canonical(int m) {
    if (m == 5 || m > 10)
        return true;
    for (int k = 1; k < 120; k++) {
        int u[12];
        for (int i = 5; i < m; i++)
            u[i - 5] = p[k][col[i]];
        sort(u, u + m - 5);
        if (lexicographical_compare(u, u + m - 5, col + 5, col + m))
            return false;
    }
    return true;
}
void dfs(int m, int a) {
    if (!canonical(m))
        return;
    for (int i = 1; i < 32; i++)
        if (wt(A[i]) + 17 - m < 6)
            return;
    if (m >= 13) {

        bool ok = true;
        for (int i = 1; i < 32; i++) {
            if (wt(A[i]) < 6 || wt(A[i]) > 12) {
                ok = false;
                break;
            }
            // A weight-12 word meets every support of size at least six.
            if (wt(A[i]) == 12)
                continue;
            for (int j = 1; j < i; j++)
                if (!(A[i] & A[j])) {
                    ok = false;
                    break;
                }
            if (!ok)
                break;
        }
        if (ok) {
            Key c = {};
            for (int i = 0; i < 32; i++)
                c[i] = wt(A[i]);
            if (!ca[m].exists(c)) {
                // Clear the five pivot bits in the extra projected row.
                for (int x = 32; x < (1 << m); x += 32) {
                    bool good = true;
                    for (int i = 6; i < m; i++)
                        if (col[i] == col[i - 1] && ((x >> (i - 1)) & 3) == 1) {
                            good = false;
                            break;
                        }
                    if (!good)
                        continue;
                    int mi = 17, ma = 0;
                    for (int i = 0; i < 32; i++) {
                        int y = x ^ A[i], w = wt(y);
                        mi = min(mi, w);
                        ma = max(ma, w);
                        if (2 * (ma - mi) > 13 || ma > 12 || mi < 5) {
                            good = false;
                            break;
                        }
                        for (int j = 1; j < 32; j++)
                            if (!(y & A[j])) {
                                good = false;
                                break;
                            }
                        if (!good)
                            break;
                    }
                    if (!good)
                        continue;
                    for (int f = max(0, 11 - 2 * mi); f <= min(24 - 2 * ma, 34 - 2 * m);
                         f++) {
                        if (!f) {
                            bool meets = true;
                            for (int i = 0; i < 32; i++)
                                for (int j = 0; j < i; j++)
                                    if (!((x ^ A[i]) & (x ^ A[j])))
                                        meets = false;
                            if (!meets)
                                continue;
                        }
                        for (int i = 0; i < 32; i++)
                            c[i + 32] = 64 + wt(x ^ A[i]) + 16 * f;
                        if (cd[m].exists(c))
                            continue;
                        int words[64] = {};
                        for (int i = 0; i < 32; i++) {
                            words[i] = A[i];
                            words[32 + i] = (A[i] ^ x) | (((1 << f) - 1) << m);
                        }
                        lifts::queueCase(5, m, words);
                    }
                }
            }
        }
    }
    if (m == 17)
        return;
    for (int j = a; j <= 31; j++) {
        col[m] = j;
        for (int i = 1; i < 32; i++)
            A[i] |= par(i & j) << m;
        dfs(m + 1, j);
        for (int i = 1; i < 32; i++)
            A[i] &= ~(1 << m);
    }
}
void run() {
    int x[5] = {1, 2, 4, 8, 16}, k = 0;
    do {
        for (int i = 1; i < 32; i++)
            p[k][i] = p[k][i & (i - 1)] ^ x[lb(i)];
        k++;
    } while (next_permutation(x, x + 5));
    for (int i = 0; i < 5; i++)
        col[i] = 1 << i;
    for (int i = 1; i < 32; i++)
        A[i] = i;
    dfs(5, 1);

    cout << "Rank 5 difference-code counts";
    for (int t = 13; t <= 17; t++)
        cout << " " << ca[t].total;
    cout << endl;
    assert(!ca[13].total);
}
} // namespace five
int main() {
    four::run();
    five::run();
    long long tested[2][18]{}, singles[2][18]{}, last[2][18]{};
    int controls[2][2]{};
    cout << "Lift cases " << lifts::tasks.size() << endl;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
    for (int j = 0; j < int(lifts::tasks.size()); j++) {
        auto &task = lifts::tasks[j];
        lifts::solve(task.rank, task.pairs, task.fixed.data());
#ifdef _OPENMP
#pragma omp critical
#endif
        {
            int i = task.rank - 4, t = task.pairs;
            tested[i][t]++;
            singles[i][t] += lifts::singles;
            last[i][t] += lifts::last;
            for (int z = 0; z < 2; z++)
                controls[i][z] += lifts::controls[z];
        }
    }
    cout << "r t fixed singles final" << endl;
    for (int i = 0; i < 2; i++) {
        for (int t = 14; t <= 17; t++)
            if (tested[i][t])
                cout << i + 4 << " " << t << " " << tested[i][t] << " " << singles[i][t]
                     << " " << last[i][t] << endl;
        assert(controls[i][0] && controls[i][1]);
        cout << "Direct line checks " << controls[i][0] << " compatible, " << controls[i][1]
             << " incompatible" << endl;
    }
    cout << "No surviving assignment." << endl;
}
