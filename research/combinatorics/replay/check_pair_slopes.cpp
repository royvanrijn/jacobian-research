// Exact simultaneous affine search for the five repeated planes of search_seven.cpp.
// Permit arbitrary slopes on the ten products and replacement of up to four of the
// thirteen purely linear columns. Every constant is immaterial by translation.
#ifdef NDEBUG
#error Run with assertions enabled.
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <vector>
using namespace std;
using L = __uint128_t;
int bit(int x) { return __builtin_parity(x); }
const int A[13] = {123, 20, 7, 90, 87, 3, 2, 54, 68, 50, 11, 32, 96};
const int PR[5][2] = {{121, 53}, {4, 20}, {54, 2}, {10, 98}, {93, 76}};
// Low pivot elimination on 70 slope bits with the right side at bit zero.
struct System {
    L p[71] = {};
    bool add(L v) {
        while (v > 1) {
            uint64_t low = uint64_t(v) & ~1ull;
            int i = low ? __builtin_ctzll(low) : 64 + __builtin_ctzll(uint64_t(v >> 64));
            if (!p[i]) {
                p[i] = v;
                return true;
            }
            v ^= p[i];
        }
        return !v;
    }
};
vector<L> eq[128];
struct Rule {
    int u, need;
};
vector<Rule> needs;
int m[128], base[128];
vector<int> B;
long long early = 0, late = 0, seen = 0;
int ops[4], X;
using Set = uint32_t;
// options[u][w][delta] gives all 5-bit first-slope values for direction u,
// affine weight w and the five pairwise slope differences delta.
Set options[128][14][32];
Set allowed[128][14] = {};
void init(int target) {
    for (auto &row : allowed)
        fill(begin(row), end(row), 0u);
    for (auto &plane : options)
        for (auto &row : plane)
            fill(begin(row), end(row), 0u);
    for (int u = 1; u < 128; u++) {
        vector<int> image{0};
        for (int h = 1; h < 128; h *= 2) {
            int v = 0;
            for (int i = 0; i < 5; i++) {
                auto [a, b] = PR[i];
                v |= bit(h & ((a * bit(b & u)) ^ (b * bit(a & u)))) << i;
            }
            if (find(image.begin(), image.end(), v) == image.end()) {
                int n = image.size();
                for (int j = 0; j < n; j++)
                    image.push_back(v ^ image[j]);
            }
        }
        int q = 0;
        for (int i = 0; i < 5; i++) {
            auto [a, b] = PR[i];
            q |= (bit(a & u) & bit(b & u)) << i;
        }
        for (int delta = 0; delta < 32; delta++) {
            int mx = 0;
            for (int offset = 0; offset < 32; offset++) {
                int mn = 10;
                for (int row : image)
                    mn = min(mn, __builtin_popcount(delta) +
                                     2 * __builtin_popcount((offset ^ row) & ~delta));

                for (int w = 0; w <= 13; w++)
                    if (w + mn >= target && (w + mn) % 2 == 0)
                        options[u][w][delta] |= 1u << (offset ^ q);
                mx = max(mx, mn);
            }
            for (int w = 0; w <= 13; w++)
                if (w + mx >= target && (w + mx) % 2 == 0)
                    allowed[u][w] |= 1u << delta;
        }
    }
}
Set xors(Set a, Set b) {
    Set z = 0;
    for (; a; a &= a - 1)
        for (Set t = b; t; t &= t - 1)
            z |= 1u << (__builtin_ctz(a) ^ __builtin_ctz(t));
    return z;
}
int wts[128];
long long ss, exact;
int demands[128];
// Propagate linearity on all triples and branch on a smallest unresolved domain.
// size 16 solves for pair differences (parity fixed), size 32 for first slopes.
bool check(array<Set, 128> M, int rec = 0, int size = 16) {
    int best = 0;
    bool changed = true;
    while (changed) {
        changed = false;
        for (int u = 1; u < 128; u++) {
            int a = __builtin_popcount(M[u]);
            if (a == size)
                continue;
            if (a == 0)
                return false;
            for (int v = 1; v < u; v++) {
                int b = __builtin_popcount(M[v]);
                if (a + b > size)
                    continue;
                int y = u ^ v;
                Set old = M[y];
                M[y] &= xors(M[u], M[v]);
                if (!M[y])
                    return false;
                changed |= old != M[y];
            }
        }
    }
    if (!rec)
        ++ss;
    for (int u = 1; u < 128; u++)
        if (__builtin_popcount(M[u]) > 1 &&
            (!best || __builtin_popcount(M[u]) < __builtin_popcount(M[best])))
            best = u;
    if (!best) {
        if (size == 32)
            return true;
        array<Set, 128> fixed = {};
        for (int u = 1; u < 128; u++)
            fixed[u] = options[u][demands[u]][__builtin_ctz(M[u])];
        return check(fixed, 1, 32);
    }
    for (Set a = M[best]; a; a &= a - 1) {
        M[best] = a & -a;
        if (check(M, 1, size))
            return true;
    }
    return false;
}

// Only directions with nonnegative remaining demand can fail or be tight.
void test(int k) {
    ++seen;
    int sat[127], n = 0;
    for (auto [u, need] : needs) {
        int w = 0;
        for (int j = 0; j < k; j++)
            w += bit(ops[j] & u);
        if (w < need)
            return;
        if (w == need)
            sat[n++] = u;
    }
    ++early;
    System sys;
    for (int j = 0; j < n; j++)
        for (auto row : eq[sat[j]])
            if (!sys.add(row))
                return;
    int v = X;
    for (int j = 0; j < k; j++)
        v ^= ops[j];
    for (int j = 0; j < 7; j++) {
        L r = (v >> j) & 1;
        for (int t = 0; t < 10; t++)
            r |= L(1) << (1 + 7 * t + j);
        if (!sys.add(r))
            return;
    }

    ++late;
    array<Set, 128> M = {};
    for (int u = 1; u < 128; u++) {
        int w = wts[u];
        for (int j = 0; j < k; j++)
            w += bit(ops[j] & u);
        demands[u] = w;
        M[u] = allowed[u][w];
    }
    if (check(M))
        ++exact;
}
// Enumerate all remaining subsets, stopping if no suffix of length k-i
// can meet the most demanding direction.
void rec(int i, int p, int k) {
    assert(i >= 0 && i <= k && k <= 4);
    if (i == k) {
        test(k);
        return;
    }
    for (auto [u, need] : needs) {
        if (need <= k - i)
            break;
        int w = 0;
        for (int j = 0; j < i; j++)
            w += bit(ops[j] & u);
        if (w + k - i < need) {
            long long n = 1;
            for (int a = 0; a < k - i; a++)
                n = n * (int(B.size()) - p - a) / (a + 1);
            seen += n;
            return;
        }
    }
    for (int j = p; j <= int(B.size()) - k + i; j++) {
        ops[i] = B[j];
        rec(i + 1, j + 1, k);
    }
}
void controls() {
    init(8);
    // The ten slopes in the original example give a valid distance-eight map.
    const int Ls[10] = {66, 14, 125, 109, 30, 42, 46, 65, 6, 110};
    array<Set, 128> M = {};
    int minimum = 23;
    for (int u = 1; u < 128; u++) {
        int first = 0, delta = 0;
        for (int i = 0; i < 5; i++) {
            first |= bit(Ls[2 * i] & u) << i;
            delta |= bit((Ls[2 * i] ^ Ls[2 * i + 1]) & u) << i;
        }
        int w = 0;
        for (int a : A)
            w += bit(a & u);
        demands[u] = w;
        assert((options[u][w][delta] >> first) & 1);
        M[u] = 1u << delta;
        for (int x = 0; x < 128; x++) {
            int distance = w;
            for (int i = 0; i < 10; i++) {
                auto [a, b] = PR[i / 2];
                distance += (bit(a & x) & bit(b & x)) ^
                            (bit(a & (x ^ u)) & bit(b & (x ^ u))) ^ bit(Ls[i] & u);
            }
            assert(!(distance % 2));
            minimum = min(minimum, distance);
        }
    }
    assert(minimum == 8 && check(M, 1));
    M[3] = M[3] == 1 ? 2 : 1;
    assert(!check(M, 1));
}
int main() {
    controls();
    init(10);
    for (int i = 1; i < 128; i++)
        if (find(begin(A), end(A), i) == end(A))
            B.push_back(i);
    for (int u = 1; u < 128; u++) {
        // At equality each active group must disagree on exactly half of its bits.
        map<int, L> M;
        int z = 0;
        for (int j = 0; j < 10; j++) {
            auto [a, b] = PR[j / 2];
            int t = (a * bit(b & u)) ^ (b * bit(a & u));
            L x = L(u) << (1 + 7 * j);
            if (t)
                M[t] ^= x;
            else {
                eq[u].push_back(x | 1);
                z++;
            }
        }
        for (auto [t, r] : M)
            eq[u].push_back(r | ((__builtin_popcountll(r) + __builtin_popcountll(r >> 64)) /
                                     __builtin_popcount(u) / 2 &
                                 1));
        m[u] = 5 - z / 2;
        for (int w = 0; w <= 13; w++)
            assert(bool(allowed[u][w]) == (w >= m[u]));
        for (int a : A)
            base[u] += bit(a & u);
    }
    const long long expected[5][4] = {{1, 1, 0, 0},
                                      {1482, 65, 0, 0},
                                      {502398, 5539, 25, 2},
                                      {68772704, 339163, 3870, 78},
                                      {4771106340LL, 13584406, 197562, 5366}};
    for (int k = 0; k <= 4; k++) {
        seen = early = late = ss = exact = 0;
        for (int mask = 0; mask < 8192; mask++)
            if (__builtin_popcount(mask) == k) {
                needs.clear();
                X = 0;
                for (int j = 0; j < 13; j++)
                    if (!(mask >> j & 1))
                        X ^= A[j];
                for (int u = 1; u < 128; u++) {
                    int need = m[u] - base[u];
                    for (int j = 0; j < 13; j++)
                        if (mask >> j & 1)
                            need += bit(A[j] & u);
                    wts[u] = m[u] - need;
                    if (need >= 0)
                        needs.push_back({u, need});
                }
                sort(needs.begin(), needs.end(),
                     [](auto a, auto b) { return a.need > b.need; });
                rec(0, 0, k);
            }
        assert(seen == expected[k][0] && early == expected[k][1] && late == expected[k][2] &&
               ss == expected[k][3] && !exact);
        cout << k << " " << seen << " " << early << " " << late << " " << ss << " " << exact
             << endl;
    }
}
