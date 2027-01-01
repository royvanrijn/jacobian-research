// Binary length 23, size 128, distance ten and five repeated product pairs.
// Compile with g++ -O3 -march=native -std=c++17 -Wall -Wextra.
#ifdef NDEBUG
#error Enable assertions.
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <climits>
#include <cstdint>
#include <iostream>
#include <set>
#include <vector>
using namespace std;
using B = __uint128_t;
int wt(B v) { return __builtin_popcountll(v) + __builtin_popcountll(v >> 64); }
int low(B v) {
    assert(v);
    return uint64_t(v) ? __builtin_ctzll(v) : 64 + __builtin_ctzll(v >> 64);
}
B bit(int i) { return B(1) << i; }
int p(int x) { return __builtin_parity(x); }
using Plane = array<int, 2>;
using Family = array<Plane, 5>;

// Binary elimination. Reserve bit zero for a right hand side in consistency tests.
struct Basis {
    uint64_t rows[64] = {};
    int rank = 0;
    uint64_t reduce(uint64_t x) const {
        for (int j = 63; j >= 0; j--)
            if (x >> j & 1)
                x ^= rows[j];
        return x;
    }
    bool add(uint64_t x) {
        while (x) {
            int j = 63 - __builtin_clzll(x);
            if (rows[j])
                x ^= rows[j];
            else {
                rows[j] = x;
                rank++;
                return true;
            }
        }
        return false;
    }
};
int slope(const Plane &f, int u) {
    auto [a, b] = f;
    return (p(a & u) * b) ^ (p(b & u) * a);
}
// Replace the products on a subset of the five pairs by linear forms.
bool remove(const Family &P) {
    for (int drop = 1; drop < 32; drop++) {
        Basis left;
        for (int i = 0; i < 5; i++)
            if (!(drop >> i & 1))
                for (int a : P[i])
                    left.add(a);
        if (left.rank > 5)
            continue;
        Basis eq;
        for (int u = 1; u < 128 && !eq.rows[0]; u++) {
            int q = 0, Y[32] = {};
            for (int i = 0; i < 5; i++) {
                auto [a, b] = P[i];
                q |= (p(a & u) & p(b & u)) << i;
                int v = slope(P[i], u);
                for (int t = 0; t < (1 << i); t++)
                    Y[t + (1 << i)] = Y[t] ^ v;
            }
            for (int t = 1; t < 32; t++)
                if (!Y[t]) {
                    if (Y[drop & t]) {
                        eq.add(1);
                        break;
                    }
                    uint64_t row = p(q & drop & t);
                    for (int i = 0; i < 5; i++)
                        if (t >> i & 1)
                            row |= uint64_t(u) << (1 + 7 * i);
                    eq.add(row);
                }
        }
        if (!eq.rows[0])
            return true;
    }
    return false;
}
// For an annihilated list of 2 or 3 affine columns, bound each
// repeated pair's possible affine sum via the averaged greedy bound.
using Options = array<B, 5>;
struct Rule {
    Options opts{};
    bool apply(Options &A) const {
        for (int i = 0; i < 5; i++)
            if (!(A[i] &= opts[i]))
                return false;
        return true;
    }
};
int W[5][128];
Rule bounds(const vector<int> &U, int half) {
    int slack = half * 120 * 2 * int(U.size()), cost[5][128] = {};
    for (int i = 0; i < 5; i++) {
        int m = INT_MAX;
        for (int l = 1; l < 128; l++) {
            for (int z : U)
                cost[i][l] += W[i][z] + W[i][l ^ z];
            m = min(m, cost[i][l]);
        }
        slack -= m;
        for (int l = 1; l < 128; l++)
            cost[i][l] -= m;
    }
    Rule T;
    for (int i = 0; i < 5; i++)
        for (int l = 1; l < 128; l++)
            if (cost[i][l] <= slack)
                T.opts[i] |= bit(l);
    return T;
}
Rule pairs2[128][128], triples[14479];
int index3[128][128][128];
vector<vector<int>> spaces;
B edges[128];
// Distinct triples may span only a two-space. The triple bound is
// independent of this distinction after dividing the sign budget by two.
void init() {
    for (int u = 1; u < 128; u++)
        for (int v = u + 1; v < 128; v++)
            for (int w = v + 1; w < 128; w++) {
                if (index3[u][v][w])
                    continue;
                vector<int> L = {0, u, v, u ^ v};
                if ((u ^ v) != w)
                    L.insert(L.end(), {w, u ^ w, v ^ w, u ^ v ^ w});
                spaces.push_back(L);
                for (int a : L)
                    for (int b : L)
                        for (int c : L)
                            if (a && a < b && b < c && ((a ^ b) != c) == (L.size() == 8))
                                index3[a][b][c] = spaces.size();
            }
    assert(spaces.size() == 11811 + 2667);
}
uint64_t nodes;
bool visit(B set, B sel, Options H) {
    nodes++;
    if (wt(sel) == 13)
        return true;
    while (wt(set) + wt(sel) >= 13) {
        int i = low(set);
        set ^= bit(i);
        B tail = set & edges[i];
        if (wt(tail) + wt(sel) + 1 < 13)
            continue;
        Options T = H;
        bool good = true;
        for (B z = sel; z && good; z &= z - 1) {
            int j = low(z);
            good = pairs2[j][i].apply(T);
            for (B t = z & (z - 1); t && good; t &= t - 1) {
                int k = low(t);
                good = triples[index3[j][k][i]].apply(T);
            }
        }
        if (good && visit(tail, sel | bit(i), T))
            return true;
    }
    return false;
}
void build_rules(const Family &P) {
    int acc[5][128] = {};
    for (int x = 0; x < 128; x++) {
        array<int, 5> perm = {0, 1, 2, 3, 4};
        do {
            Basis basis;
            for (int i : perm) {
                int v = slope(P[i], x);
                if (v)
                    acc[i][x] += basis.add(v) ? 1 : -1;
            }
        } while (next_permutation(perm.begin(), perm.end()));
    }
    for (int i = 0; i < 5; i++)
        for (int l = 0; l < 128; l++) {
            W[i][l] = 0;
            for (int x = 0; x < 128; x++)
                W[i][l] += acc[i][x] * (1 - 2 * p(x & l));
        }
    for (int u = 1; u < 128; u++) {
        edges[u] = 0;
        for (int v = u + 1; v < 128; v++) {
            auto &t = pairs2[u][v];
            t = bounds({0, u, v, u ^ v}, 26);
            if (t.opts[0])
                edges[u] |= bit(v);
        }
    }
    for (unsigned i = 0; i < spaces.size(); i++)
        triples[i + 1] = bounds(spaces[i], 10);
}
bool screen(const Family &P) {
    build_rules(P);
    Options opt;
    opt.fill(~B(1));
    return !visit(~B(1), 0, opt);
}
// Five pairs of forms define ten generators modulo three relations.
// Up to changes of basis in a pair, two columns of the relation
// matrix can be specified by their span in the three-space.
using Tuple = array<int, 5>;
Plane canon(int a, int b) {
    if (!a || !b || a == b)
        return {a | b, 0};
    return {min({a, b, a ^ b}), (a + b + (a ^ b)) - min({a, b, a ^ b}) - max({a, b, a ^ b})};
}
vector<Plane> planes;
vector<array<int, 15>> action;
set<Tuple> orbit;
int valid, removed, screened;
void list_planes() {
    for (int a = 0; a < 8; a++)
        for (int b = 0; b < 8; b++)
            if (canon(a, b) == Plane{a, b})
                planes.push_back({a, b});
    assert(planes.size() == 15);
    for (int a = 1; a < 8; a++)
        for (int b = 1; b < 8; b++)
            for (int c = 1; c < 8; c++) {
                int L[8] = {0, a, b, a ^ b, c, c ^ a, c ^ b, a ^ b ^ c};
                if (set<int>(L, L + 8).size() != 8)
                    continue;
                array<int, 15> g;
                for (int j = 0; j < 15; j++) {
                    auto [u, v] = planes[j];
                    g[j] = find(planes.begin(), planes.end(), canon(L[u], L[v])) -
                           planes.begin();
                    assert(g[j] < 15);
                }
                action.push_back(g);
            }
    assert(action.size() == 168);
}
void generate(Tuple t, int i = 0) {
    if (i < 5) {
        for (int j = i ? t[i - 1] : 0; j < 15; j++) {
            t[i] = j;
            generate(t, i + 1);
        }
        return;
    }
    if (orbit.count(t))
        return;
    for (auto &g : action) {
        Tuple u = t;
        for (int &a : u)
            a = g[a];
        sort(u.begin(), u.end());
        orbit.insert(u);
    }
    Basis rel;
    for (int k = 0; k < 3; k++) {
        int row = 0;
        for (int j = 0; j < 10; j++)
            row |= ((planes[t[j / 2]][j % 2] >> k) & 1) << j;
        rel.add(row);
    }
    if (rel.rank != 3)
        return;
    Family P;
    for (int j = 0; j < 10; j++) {
        int u = rel.reduce(1 << j), label = 0, k = 0;
        for (int h = 0; h < 10; h++)
            if (!rel.rows[h])
                label |= ((u >> h) & 1) << (k++);
        P[j / 2][j % 2] = label;
    }
    for (auto [a, b] : P)
        if (!a || !b || a == b)
            return;
    ++valid;
    if (remove(P)) {
        ++removed;
        return;
    }
    assert(screen(P));
    ++screened;
}
// Six-dimensional control. These affine slopes pass the list tests.
// The five surviving values need not satisfy all constraints jointly.
void rank_six_control() {
    Family P = {{{1, 2}, {4, 8}, {16, 32}, {16, 37}, {32, 37}}};
    assert(!remove(P));
    build_rules(P);
    const int slopes[] = {2, 3, 8, 12, 16, 48, 50, 53, 56, 64, 74, 119, 125};
    const int witness[] = {1, 4, 32, 37, 21};
    Options H;
    for (int i = 0; i < 5; i++)
        H[i] = bit(witness[i]);
    for (int a : slopes)
        for (int b : slopes)
            if (a < b) {
                assert(pairs2[a][b].apply(H));
                for (int c : slopes)
                    if (b < c)
                        assert(triples[index3[a][b][c]].apply(H));
            }
}
int main() {
    init();
    list_planes();
    rank_six_control();
    // With no active derivatives the sign test alone must admit 13 slopes.
    assert(!screen(Family{}));
    nodes = 0;
    generate({});
    cout << valid << " relation types, " << removed << " linear replacements, " << screened
         << " excluded by sign bounds, " << nodes << " tree nodes" << endl;
    assert(valid == 109 && removed == 83 && screened == 26 && nodes == 5591398);
    Family seed = {{{121, 53}, {4, 20}, {54, 2}, {10, 98}, {93, 76}}};
    assert(!remove(seed) && screen(seed));
    cout << "The ten-product search example fails the affine screen for every choice of "
            "linear parts."
         << endl;
}
