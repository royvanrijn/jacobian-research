// Exact two-basis trifference search. See PROJECTIVE_TRIFFERENT.md.
#include <algorithm>
#include <bit>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <set>
#include <vector>
#ifdef NDEBUG
#error Enable assertions
#endif
using namespace std;

// One bit plane for each nonzero coefficient.
using W = uint32_t;
using Points = vector<W>;
W neg(W x) {
    return rotl(x, 16);
}
W add(W x, W y) {
    return (x & ~(y | neg(y))) | (y & ~(x | neg(x))) | neg(x & y);
}
W norm(W x) {
    return min(x, neg(x));
}
int rank_of(const Points &a) {
    W piv[16]{};
    int r = 0;
    for (W x : a)
        while (x) {
            int i = countr_zero(x | neg(x));
            if (!(x & (1u << i)))
                x = neg(x);
            if (!piv[i]) {
                piv[i] = x;
                ++r;
                break;
            }
            x = add(x, neg(piv[i]));
        }
    return r;
}
int power[11]{1};
int dot(W x, W y) {
    return (popcount(x & y) - popcount(x & neg(y))) % 3;
}
Points pg, heavy, units;
int k;
long long matrices, extensions;
int best, extended;
Points winner, extra;

// Failure count by ranks. A second count for the minima uses pairs directly.
int score(const Points &cols) {
    Points z;
    int total = 1;
    for (W s : pg) {
        z.clear();
        for (W v : cols)
            if (!dot(s, v))
                z.push_back(v);
        total += 2 * power[k - rank_of(z)];
    }
    return total;
}
int direct(const Points &cols) {
    int total = 0;
    Points all{0};
    for (W s : pg) {
        all.push_back(s);
        all.push_back(neg(s));
    }
    for (W s : all)
        for (W x : all) {
            bool ok = true;
            for (W v : cols)
                if (!dot(s, v) && dot(x, v)) {
                    ok = false;
                    break;
                }
            total += ok;
        }
    return total;
}
void report(const Points &cols, int n) {
    if (cols.empty())
        return;
    assert(direct(cols) == n);
    cout << "  length " << cols.size() << " min " << n << " after I:";
    for (int j = k; j < int(cols.size()); ++j) {
        cout << ' ';
        for (int i = 0; i < k; ++i)
            cout << (((cols[j] >> i) & 1) + 2 * ((cols[j] >> (16 + i)) & 1));
    }
    cout << '\n';
}

// A strict increase in either orientation upon exchanging two basis
// elements rules out a global maximum of p on this configuration.
bool improves(const Points &a, int p, int q) {
    W triangles[20];
    int t = 0;
    for (int i = 0; i < k; ++i) {
        if (popcount(a[i]) == 2)
            triangles[t++] = (1u << (k + i)) | ((a[i] | neg(a[i])) & 65535u);
        for (int j = 0; j < i; ++j)
            for (W v : {add(a[i], a[j]), add(a[i], neg(a[j]))})
                if (popcount(v) == 1)
                    triangles[t++] = (1u << (k + i)) | (1u << (k + j)) | ((v | neg(v)) & 65535u);
    }
    assert(t == p + q);
    for (int i = 0; i < k; ++i)
        for (int j = 0; j < k; ++j) {
            if (!((a[i] | neg(a[i])) & (1u << j)))
                continue;
            W first = ((1u << k) - 1) ^ (1u << j) ^ (1u << (k + i));
            int count = 0;
            for (int h = 0; h < t; ++h)
                count += popcount(first & triangles[h]) == 2;
            if (max(count, t - count) <= p)
                continue;
            Points second = a;
            second[i] = units[j];
            if (rank_of(second) == k)
                return true;
        }
    return false;
}

// Two independent columns span a unit vector exactly when one of
// their signed sums has weight 1. This counts weight-2 inverse columns.
void visit(Points &a, int p, int threshold) {
    int q = 0;
    for (int i = 0; i < k; ++i)
        for (int j = 0; j < i; ++j) {
            q += popcount(add(a[i], a[j])) == 1;
            q += popcount(add(a[i], neg(a[j]))) == 1;
        }
    if (p + q < threshold || q > p || rank_of(a) != k || improves(a, p, q))
        return;
    ++matrices;
    Points c = units;
    for (W v : a)
        c.push_back(norm(v));
    int n = score(c);
    if (n < best) {
        best = n;
        winner = c;
    }
    if (k != 7)
        return;
    Points sums;
    for (int i = 0; i < 14; ++i)
        for (int j = 0; j < i; ++j) {
            sums.push_back(norm(add(c[i], c[j])));
            sums.push_back(norm(add(c[i], neg(c[j]))));
        }
    sort(sums.begin(), sums.end());
    for (W v : pg) {
        if (p + q < 13 && int(upper_bound(sums.begin(), sums.end(), v) -
                              lower_bound(sums.begin(), sums.end(), v)) < 13 - p - q)
            continue;
        if (find(c.begin(), c.end(), v) != c.end())
            continue;
        ++extensions;
        c.push_back(v);
        int val = score(c);
        if (val < extended) {
            extended = val;
            extra = c;
        }
        c.pop_back();
    }
}

using Graph = vector<pair<int, int>>;
// Canonical support multigraph under vertex permutations, including isolates.
Graph label(const Graph &g) {
    vector<int> deg(k), perm(k);
    for (auto [i, j] : g) {
        ++deg[i];
        ++deg[j];
    }
    iota(perm.begin(), perm.end(), 0);
    sort(perm.begin(), perm.end(), [&](int i, int j) { return pair(deg[i], i) < pair(deg[j], j); });
    Graph best;
    auto rec = [&](auto &self, int h) -> void {
        if (h == k) {
            int rev[10];
            for (int i = 0; i < k; ++i)
                rev[perm[i]] = i;
            Graph r;
            for (auto [i, j] : g)
                r.push_back(minmax(rev[i], rev[j]));
            sort(r.begin(), r.end());
            if (best.empty() || r < best)
                best = r;
            return;
        }
        for (int j = h; j < k && deg[perm[h]] == deg[perm[j]]; ++j) {
            swap(perm[j], perm[h]);
            self(self, h + 1);
            swap(perm[j], perm[h]);
            if (!deg[perm[h]])
                break;
        }
    };
    rec(rec, 0);
    return best;
}
// Tree edges are differences; an edge closing a cycle has to be a sum.
Points realize(const Graph &g) {
    int comp[10];
    iota(comp, comp + k, 0);
    Points a;
    for (auto [i, j] : g) {
        int u = comp[i], v = comp[j];
        a.push_back(add(units[i], u == v ? units[j] : neg(units[j])));
        for (int h = 0; h < k; ++h)
            if (comp[h] == v)
                comp[h] = u;
    }
    return a;
}
void search(int d, int threshold) {
    k = d;
    pg.clear();
    heavy.clear();
    units.clear();
    for (int i = 0; i < k; ++i)
        units.push_back(1u << i);
    for (int i = 1; i < power[k]; ++i) {
        W x = 0;
        for (int j = 0; j < k; ++j)
            if (int b = i / power[j] % 3)
                x |= 1u << (j + 16 * (b - 1));
        if (x == norm(x)) {
            pg.push_back(x);
            if (popcount(x) >= 3)
                heavy.push_back(x);
        }
    }
    best = extended = power[k] * power[k];
    winner.clear();
    extra.clear();
    set<Graph> level{Graph{}};
    for (int p = 1; p <= k; ++p) {
        set<Graph> next;
        for (Graph g : level)
            for (int i = 0; i < k; ++i)
                for (int j = 0; j < i; ++j) {
                    g.emplace_back(j, i);
                    if (rank_of(realize(g)) == p)
                        next.insert(label(g));
                    g.pop_back();
                }
        level.swap(next);
        if (2 * p < threshold)
            continue;
        matrices = extensions = 0;
        for (const auto &g : level) {
            Points a = realize(g);
            auto fill = [&](auto &self, int start) -> void {
                if (int(a.size()) == k) {
                    visit(a, p, threshold);
                    return;
                }
                for (int j = start; j < int(heavy.size()); ++j) {
                    a.push_back(heavy[j]);
                    self(self, j + 1);
                    a.pop_back();
                }
            };
            fill(fill, 0);
        }
        cout << k << ' ' << p << " graphs " << level.size() << " matrices " << matrices
             << " extensions " << extensions << endl;
    }
    report(winner, best);
    report(extra, extended);
}
int main() {
    for (int i = 1; i <= 10; ++i)
        power[i] = 3 * power[i - 1];
    search(2, 4);
    assert(best == 25);
    assert(rank_of({1, 2, add(1, 2)}) == 2);
    search(7, 9);
    assert(best == 85291 && extended == 64375);
    search(8, 13);
    assert(best == 390625);
}
