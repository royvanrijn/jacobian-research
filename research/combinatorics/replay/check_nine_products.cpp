// Exact exclusion of nine nonlinear outputs for the even length-23 problem.
// g++ -O3 -march=native -std=c++17 -fopenmp check_nine_products.cpp -o check9
// See the accompanying note for the graph reduction and the affine-column test.
#ifdef NDEBUG
#error Run with assertions enabled.
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <numeric>
#include <omp.h>
#include <unordered_set>
#include <utility>
#include <vector>
using namespace std;
using P = pair<int, int>;
int par(int x) { return __builtin_parity(x); }
int wt(int x) { return __builtin_popcount(x); }
using U = uint64_t;
struct Lin {
    U piv[64] = {};
    bool add(U x) {
        while (x > 1) {
            auto &p = piv[63 - __builtin_clzll(x)];
            if (!p) {
                p = x;
                return true;
            }
            x ^= p;
        }
        return !x;
    }
};
using V = __uint128_t;
// Search for 14 affine columns passing the hyperplane and pair budgets.
struct Test {
    V edges[128] = {};
    bool visit(V set, int need) {
        if (need <= 1)
            return set != 0;
        while (__builtin_popcountll(set) + __builtin_popcountll(set >> 64) >= need) {
            int v = uint64_t(set) ? __builtin_ctzll(set) : 64 + __builtin_ctzll(set >> 64);
            set &= set - 1;
            if (visit(set & edges[v], need - 1))
                return true;
        }
        return false;
    }
    bool possible(const int *costs) {
        // Unnormalised Walsh transform of the directional costs.
        int w[128];
        copy(costs, costs + 128, w);
        for (int s = 1; s < 128; s *= 2)
            for (int i = 0; i < 128; i++)
                if (!(i & s)) {
                    int a = w[i], b = w[i + s];
                    w[i] = a + b;
                    w[i + s] = a - b;
                }
        if (w[0] > 404)
            return false;
        int L[128] = {}, n = 0;
        for (int i = 1; i < 128; i++)
            if (w[0] + w[i] <= 296)
                L[n++] = i;
        if (n < 14)
            return false;
        V set = 0;
        int m = 0;
        for (int i = 0; i < n; i++) {
            int a = L[i];
            V nb = 0;
            for (int j = i + 1; j < n; j++) {
                int b = L[j];
                if (w[0] + w[a] + w[b] + w[a ^ b] <= 208)
                    nb |= V(1) << b;
            }
            if (nb) {
                set |= nb | (V(1) << a);
                m++;
            }
            edges[a] = nb;
        }
        return m >= 13 && visit(set, 14);
    }
};

// A direct component with as many variables as positions can be made linear.
int rankp(const vector<P> &p, int m) {
    Lin L;
    int n = 0;
    for (int i = 0; i < 9; i++)
        if (m >> i & 1) {
            L.add(2 * p[i].first);
            L.add(2 * p[i].second);
        }
    for (auto j : L.piv)
        n += !!j;
    return n;
}
bool split(const vector<P> &p) {
    for (int m = 1; m < 511; m++)
        if (wt(m) <= 5 && wt(m) >= 2 && rankp(p, m) == wt(m) &&
            rankp(p, 511 ^ m) == 7 - wt(m))
            return true;
    return false;
}
int test(const vector<P> &ps, int *out = nullptr) {
    constexpr int dim = 7, m = 9;
    int loss = 0, rc = 0;
    int costs[128] = {};
    Lin L;
    bool ok = true;
    for (int u = 1; u < (1 << dim); u++) {
        int act = 0, prod = 0, sp[7] = {}, ra = 0;
        for (int j = 0; j < m; j++) {
            auto [a, b] = ps[j];
            int x = par(a & u), y = par(b & u);
            prod |= (x & y) << j;
            int t = (x * b) ^ (y * a);
            if (t)
                act |= 1 << j;
            for (int i = 0; i < dim; i++)
                sp[i] |= ((t >> i) & 1) << j;
        }
        int sig[9] = {};
        for (int i = 0; i < dim; i++) {
            int x = sp[i];
            while (x) {
                int k = __builtin_ctz(x);
                if (sig[k])
                    x ^= sig[k];
                else {
                    sig[k] = x;
                    ra++;
                    break;
                }
            }
        }
        loss += wt(act) - 2 * (wt(act) - ra);
        // Each h is an orthogonality check for the derivative image.
        // The linear system asks for a linear word in each difference coset.
        int syndrome[9] = {}, count = 0;
        for (int j = 0; j < m; j++)
            if (!sig[j]) {
                int h = 1 << j;
                for (int k = j - 1; k >= 0; k--)
                    if (par(h & sig[k]))
                        h |= 1 << k;
                if (act >> j & 1) {
                    for (int k = 0; k < 9; k++)
                        if (h >> k & 1)
                            syndrome[k] |= 1 << count;
                    count++;
                }
                if (!ok)
                    continue;
                U eq = par(prod & h);
                for (int i = 0; i < m; i++)
                    if (h >> i & 1)
                        eq |= U(u) << (1 + i * dim);
                if (!L.add(eq))
                    ok = false;
            }
        // Least number of active coordinate flips to reach each syndrome.
        // Breadth-first distances give the exact covering radius.
        assert(count == wt(act) - ra);
        int dist[512], todo[512];
        fill_n(dist, 1 << count, -1);
        dist[0] = 0;
        todo[0] = 0;
        int tail = 1, mx = 0;
        for (int i = 0; i < tail && tail < (1 << count); i++) {
            int u0 = todo[i];
            for (int a = act; a; a &= a - 1) {
                int v = u0 ^ syndrome[__builtin_ctz(a)];
                if (dist[v] < 0) {
                    todo[tail++] = v;
                    mx = dist[v] = dist[u0] + 1;
                }
            }
        }
        assert(tail == (1 << count));
        rc += (costs[u] = wt(act) - 2 * mx);
    }
    if (ok)
        return 0;
    if (loss > 404)
        return 1;
    if (rc > 404)
        return 2;
    if (!Test().possible(costs))
        return 3;
    if (split(ps))
        return 4;
    if (out)
        copy(costs, costs + 128, out);
    return 5;
}
// Enumerate graph presentations of the maximal isotropic extensions.
using Graph = array<int, 9>;

// Relabel the vertices by degree, then neighbourhood colours.
// The 36-bit edge string identifies the labelled representative exactly.
struct Label {
    int n;
    Graph g, order;
    U best = ~U(0);
    void permutations(const Graph &colors, int j) {
        while (j < n) {
            int k = j + 1;
            while (k < n && colors[order[k]] == colors[order[j]])
                k++;
            bool twins = true;
            for (int i = j + 1; i < k; i++) {
                int a = order[j], b = order[i];
                if ((g[a] ^ g[b]) & ~((1 << a) | (1 << b)))
                    twins = false;
            }
            if (!twins) {
                sort(order.begin() + j, order.begin() + k);
                do {
                    permutations(colors, k);
                } while (next_permutation(order.begin() + j, order.begin() + k));
                return;
            }
            j = k;
        }
        U z = 0;
        for (int i = 1; i < n; i++)
            for (int k = 0; k < i; k++)
                z = 2 * z + ((g[order[i]] >> order[k]) & 1);
        best = min(best, z);
    }
    U get() {
        Graph colors{};
        for (int i = 0; i < n; i++) {
            order[i] = i;
            colors[i] = wt(g[i]);
        }
        for (int t = 0; t < 3; t++) {
            array<uint64_t, 9> labels{};
            for (int i = 0; i < n; i++) {
                labels[i] = uint64_t(colors[i]) << 40;
                for (int b = g[i]; b; b &= b - 1)
                    labels[i] += U(1) << (4 * colors[__builtin_ctz(b)]);
            }
            for (int j = 1; j < n; j++) {
                int k = j;
                while (k && labels[order[k - 1]] > labels[order[k]]) {
                    swap(order[k], order[k - 1]);
                    --k;
                }
            }
            int c = 0;
            for (int i = 0; i < n; i++) {
                if (i && labels[order[i - 1]] != labels[order[i]])
                    ++c;
                colors[order[i]] = c;
            }
            if (c == n - 1)
                break;
        }
        permutations(colors, 0);
        return best;
    }
};
vector<Graph> graphs() {
    vector<Graph> reps = {Graph{}};
    for (int n = 2; n <= 9; n++) {
        vector<Graph> next, stack;
        unordered_set<U> seen;
        auto add = [&](Graph g) {
            if (!seen.insert(Label{n, g, {}}.get()).second)
                return false;
            stack.push_back(g);
            return true;
        };
        for (auto h : reps)
            for (int b = 0; b < (1 << (n - 1)); b++) {
                Graph g = h;
                g[n - 1] = b;
                for (int i = 0; i < n - 1; i++)
                    if (b >> i & 1)
                        g[i] |= 1 << (n - 1);
                if (!add(g))
                    continue;
                next.push_back(g);
                while (!stack.empty()) {
                    auto a = stack.back();
                    stack.pop_back();
                    for (int i = 0; i < n; i++)
                        if (wt(a[i]) >= 2) {
                            auto u = a;
                            for (int s = u[i]; s; s &= s - 1) {
                                int j = __builtin_ctz(s);
                                u[j] ^= a[i] ^ (1 << j);
                            }
                            add(u);
                        }
                }
            }
        cerr << n << " classes " << next.size() << " graphs " << seen.size() << endl;
        reps = next;
    }
    return reps;
}
using Forms = array<int, 9>;
// One representative per pair of independent equations, using
// the two smallest nonzero masks in their span. Eliminate both pivots.
vector<Forms> maps() {
    vector<Forms> v;
    for (int f = 1; f < 512; f++)
        for (int g = f + 1; g < 512; g++) {
            if (g >= (f ^ g))
                continue;
            int p = __builtin_ctz(f);
            int b = g ^ ((g >> p & 1) * f);
            int q = __builtin_ctz(b);
            int a = f ^ ((f >> q & 1) * b);
            Forms t = {};
            int k = 0;
            for (int j = 0; j < 9; j++)
                if (j != p && j != q) {
                    int z = 1 << k++;
                    t[j] = z;
                    if (a >> j & 1)
                        t[p] |= z;
                    if (b >> j & 1)
                        t[q] |= z;
                }
            assert(k == 7);
            v.push_back(t);
        }
    return v;
}
using Pairs = vector<P>;
struct Config {
    array<array<int, 3>, 9> plane{};
    array<int, 128> degree{};
    array<int, 20> types{};
    Config(const Pairs &p) {
        for (int j = 0; j < 9; j++) {
            auto [a, b] = p[j];
            plane[j] = {a, b, a ^ b};
            for (int a : plane[j])
                degree[a]++;
        }
        for (int j = 1; j < 128; j++)
            types[degree[j]]++;
        for (int x = 1; x < 128; x++) {
            int a = 0;
            for (auto [b, c] : p)
                a += (par(x & b) | par(x & c));
            types[10 + a]++;
        }
    }
};
struct Iso {
    const Config &a, &b;
    int phi[128] = {}, span[128] = {}, inv[128] = {}, n = 1;
    bool add(int x, int y) {
        if (phi[x])
            return phi[x] == y;
        if (inv[y])
            return false;
        for (int i = 0; i < n; i++)
            if (a.degree[x ^ span[i]] != b.degree[y ^ phi[span[i]]])
                return false;
        for (int i = 0; i < n; i++) {
            int t = x ^ span[i];
            span[n + i] = t;
            phi[t] = y ^ phi[span[i]];
            inv[phi[t]] = t;
        }
        n *= 2;
        return true;
    }
    bool solve(int A = 511, int B = 511) {
        if (!A) {
            assert(n == 128);
            return true;
        }
        int k = -1, score = -1;
        for (int t = A; t; t &= t - 1) {
            int i = __builtin_ctz(t), s = 0;
            for (int x : a.plane[i])
                s += 64 * !!phi[x] + a.degree[x];
            if (s > score)
                score = s, k = i;
        }
        for (int t = B; t; t &= t - 1) {
            int j = __builtin_ctz(t);
            for (int y : b.plane[j])
                for (int z : b.plane[j])
                    if (y != z) {
                        int n0 = n;
                        if (add(a.plane[k][0], y) && add(a.plane[k][1], z) &&
                            solve(A ^ (1 << k), B ^ (1 << j)))
                            return true;
                        while (n > n0) {
                            int x = span[--n];
                            inv[phi[x]] = 0;
                            phi[x] = 0;
                        }
                    }
        }
        return false;
    }
};
// The hash only selects possible matches. Each hit requires an explicit isomorphism.
bool insertConfig(const Pairs &p) {
    static map<array<int, 20>, vector<Config>> catalog;
    Config a(p);
    auto &group = catalog[a.types];
    for (auto &b : group)
        if (Iso{a, b}.solve())
            return false;
    group.push_back(a);
    return true;
}

// Triple budgets. Each edge must be supported by all later slopes in a clique.
static int pop(V s) { return wt(s) + wt(s >> 32) + wt(s >> 64) + wt(s >> 96); }
static int low(V s) {
    return uint64_t(s) ? __builtin_ctzll(s) : 64 + __builtin_ctzll(s >> 64);
}
static V triples[128][128];
struct Filter {
    int w[128];
    V edges[128] = {};

    bool visit(V set, V sel, int need) {
        if (need <= 1)
            return set != 0;

        while (pop(set) >= need) {
            int a = low(set);
            set &= set - 1;
            V tail = set & edges[a];
            for (V s = sel; s && pop(tail) >= need - 1; s &= s - 1)
                tail &= triples[low(s)][a];
            if (pop(tail) >= need - 1 && visit(tail, sel | (V(1) << a), need - 1))
                return true;
        }
        return false;
    }
    bool possible(const int *costs) {
        copy(costs, costs + 128, w);
        for (int s = 1; s < 128; s *= 2)
            for (int i = 0; i < 128; i++)
                if (!(i & s)) {
                    int a = w[i], b = w[i + s];
                    w[i] = a + b;
                    w[i + s] = a - b;
                }
        if (w[0] > 404)
            return false;
        V set = 0;
        for (int a = 1; a < 128; a++)
            if (w[0] + w[a] <= 296)
                set |= V(1) << a;
        if (pop(set) < 14)
            return false;
        for (V s = set; s; s &= s - 1) {
            int a = low(s);
            for (V t = (s & (s - 1)); t; t &= t - 1) {
                int b = low(t);
                if (w[0] + w[a] + w[b] + w[a ^ b] <= 208)
                    edges[a] |= V(1) << b;
            }
        }
        for (V s = set; s; s &= s - 1) {
            int a = low(s);
            for (V t = edges[a]; t; t &= t - 1) {
                int b = low(t);
                V nb = 0;
                int left = 160 - w[0] - w[a] - w[b] - w[a ^ b];
                for (V h = t & edges[b]; h; h &= h - 1) {
                    int c = low(h);
                    if (w[c] + w[c ^ a] + w[c ^ b] + w[c ^ a ^ b] <= left)
                        nb |= V(1) << c;
                }
                triples[a][b] = nb;
            }
        }
        return visit(set, 0, 14);
    }
};

// More general direct summands where a linear replacement works.
bool reduceComponent(const vector<P> &p, int m) {
    Lin L;
    for (int u = 1; u < 128; u++) {
        int vals[512] = {}, q = 0;
        for (int j = 0; j < 9; j++)
            if (m >> j & 1) {
                auto [a, b] = p[j];
                int x = par(a & u), y = par(b & u);
                q |= (x & y) << j;
                vals[1 << j] = x * b ^ y * a;
            }
        for (int h = 1; h <= m; h++)
            if (!(h & ~m)) {
                if (h & (h - 1))
                    vals[h] = vals[h & (h - 1)] ^ vals[h & -h];
                if (!vals[h]) {
                    U eq = par(q & h);
                    for (int s = h; s; s &= s - 1)
                        eq |= U(u) << (1 + 7 * __builtin_ctz(s));
                    if (!L.add(eq))
                        return false;
                }
            }
    }
    return true;
}
bool trydrop(const vector<P> &p) {
    for (int s = 1; s < 511; s++)
        if (rankp(p, s) + rankp(p, 511 ^ s) == 7 && reduceComponent(p, s))
            return true;
    return false;
}

// Refine each covering radius by the differences on repeated planes.
struct Refine {
    int e[128][8] = {};
    vector<int> pairs;
    int active[128] = {};
    using Costs = array<int, 128>;

    bool visit(int h, Costs label) {
        int k = pairs.size();
        Costs c{};
        for (int u = 1; u < 128; u++) {
            int b = 1000;
            for (int t = label[u]; t < (1 << k); t += 1 << h)
                b = min(b, e[u][t]);
            c[u] = b;
        }

        if (!Test().possible(c.data()) || !Filter().possible(c.data()))
            return false;

        if (h == k)
            return true;
        for (int a = 1; a < 128; a++) {
            Costs next = label;
            for (int u = 1; u < 128; u++)
                if (active[u] & pairs[h])
                    next[u] |= par(a & u) << h;
            if (visit(h + 1, next))
                return true;
        }
        return false;
    }
    bool possible(const vector<P> &ps) {
        for (int i = 0; i < 9; i++)
            for (int j = 0; j < i; j++) {
                auto [a, b] = ps[i];
                auto [c, d] = ps[j];
                if ((a == c || a == d || a == (c ^ d)) && (b == c || b == d || b == (c ^ d)))
                    pairs.push_back((1 << i) | (1 << j));
            }
        assert(!pairs.empty() && pairs.size() <= 3);
        for (unsigned i = 0; i < pairs.size(); i++)
            for (unsigned j = 0; j < i; j++)
                assert(!(pairs[i] & pairs[j]));
        for (int u = 1; u < 128; u++) {
            int sp[128] = {};
            for (int h = 0; h < 9; h++) {
                auto [a, b] = ps[h];
                int t = (par(a & u) * b) ^ (par(b & u) * a);
                if (t)
                    active[u] |= 1 << h;
                for (int x = 0; x < 128; x++)
                    sp[x] |= par(t & x) << h;
            }
            fill(e[u], e[u] + 8, 11);
            for (int z = active[u];; z = (z - 1) & active[u]) {
                int value = 10;
                for (int x : sp)
                    value = min(value, wt(z ^ x));
                int label = 0;
                for (int j = 0; j < (int)pairs.size(); j++)
                    label |= par(z & pairs[j]) << j;
                e[u][label] = min(e[u][label], wt(active[u]) - 2 * value);
                if (!z)
                    break;
            }
        }
        return visit(0, {});
    }
};
int main() {
    int dummy[128] = {};
    assert(Test().possible(dummy) && Filter().possible(dummy));
    fill(dummy + 1, dummy + 128, 4);
    assert(!Test().possible(dummy) && !Filter().possible(dummy));
    auto gs = graphs();
    auto vv = maps();
    assert(gs.size() == 675 && vv.size() == 43435);
    array<unsigned long long, 6> count = {};
    vector<vector<Pairs>> pending(gs.size());
#pragma omp parallel for schedule(dynamic)
    for (int r = 0; r < int(gs.size()); r++) {
        auto g = gs[r];
        array<unsigned long long, 6> C = {};
        for (auto &t : vv) {
            Pairs ps;
            ps.reserve(9);
            for (int i = 0; i < 9; i++) {
                int a = t[i], b = 0;
                for (int s = g[i]; s; s &= s - 1)
                    b ^= t[__builtin_ctz(s)];
                if (!a || !b || a == b)
                    break;
                ps.emplace_back(a, b);
            }
            if (ps.size() != 9)
                continue;
            int q = test(ps);
            C[q]++;
            if (q == 5)
                pending[r].push_back(ps);
        }
#pragma omp critical
        {
            for (int j = 0; j < 6; j++)
                count[j] += C[j];
        }
    }
    for (int j = 0; j < 6; j++)
        cout << "First filter " << j << " count " << count[j] << endl;
    const decltype(count) expected = {983085, 3327799, 6006411, 7936241, 30488, 204320};
    assert(count == expected);
    int reps = 0, trip = 0, component = 0, last = 0;
    for (const auto &part : pending)
        for (const auto &ps : part)
            if (insertConfig(ps)) {
                reps++;
                int b[128] = {};
                assert(test(ps, b) == 5);
                if (!Filter().possible(b)) {
                    trip++;
                    continue;
                }
                if (trydrop(ps)) {
                    component++;
                    continue;
                }
                assert(!Refine().possible(ps));
                last++;
            }
    cout << reps << " types, " << trip << " triple filters, " << component
         << " direct components, " << last << " repeated-plane tests" << endl;
    assert(reps == 366 && trip == 342 && component == 3 && last == 21);
}
