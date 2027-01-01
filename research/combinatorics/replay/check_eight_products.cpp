// Exact exclusion of eight nonlinear outputs for the even length-23 problem.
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
// Search for 15 affine columns passing the hyperplane and pair budgets.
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
        if (n < 15)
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
        return m >= 14 && visit(set, 15);
    }
};

// A direct component with as many variables as positions can be made linear.
int rankp(const vector<P> &p, int m) {
    Lin L;
    int n = 0;
    for (int i = 0; i < 8; i++)
        if (m >> i & 1) {
            L.add(2 * p[i].first);
            L.add(2 * p[i].second);
        }
    for (auto j : L.piv)
        n += !!j;
    return n;
}
bool split(const vector<P> &p) {
    for (int m = 1; m < 255; m++)
        if (wt(m) <= 6 && wt(m) >= 2 && rankp(p, m) == wt(m) &&
            rankp(p, 255 ^ m) == 7 - wt(m))
            return true;
    return false;
}
struct Cost {
    int active;
    // tag the cosets by parity on either of two disjoint equal-plane pairs
    int b[4];
};
using Input = array<Cost, 128>;

void fillCost(const vector<P> &ps, int u, Cost &C, int i, int j) {
    int active = 0, sp[128] = {};
    for (int h = 0; h < 8; h++) {
        auto [a, b] = ps[h];
        int t = (par(a & u) * b) ^ (par(b & u) * a);
        if (t)
            active |= 1 << h;
        for (int x = 0; x < 128; x++)
            sp[x] |= par(t & x) << h;
    }
    C.active = active;
    fill(C.b, C.b + 4, 10);
    for (int z = active;; z = (z - 1) & active) {
        int value = 9;
        for (int x : sp)
            value = min(value, wt(z ^ x));
        int label = par(z & i) + 2 * par(z & j);
        C.b[label] = min(C.b[label], wt(active) - 2 * value);
        if (!z)
            break;
    }
}
bool refined(const vector<P> &ps) {
    vector<int> pairs;
    for (int i = 0; i < 8; i++)
        for (int j = 0; j < i; j++) {
            auto [a, b] = ps[i];
            auto [c, d] = ps[j];
            if ((a == c || a == d || a == (c ^ d)) && (b == c || b == d || b == (c ^ d)))
                pairs.push_back((1 << i) | (1 << j));
        }
    if (pairs.size() != 2 || (pairs[0] & pairs[1]))
        return false;
    int i = pairs[0], j = pairs[1];
    Input C = {};
    for (int u = 1; u < 128; u++)
        fillCost(ps, u, C[u], i, j);
    int cost[128] = {};
    for (int f = 1; f < 128; f++) {
        for (int u = 1; u < 128; u++) {
            int k = (C[u].active & i) ? par(u & f) : 0;
            cost[u] = min(C[u].b[k], C[u].b[k + 2]);
        }
        if (!Test().possible(cost))
            continue;
        for (int g = 1; g < 128; g++) {
            for (int u = 1; u < 128; u++) {
                int k = (C[u].active & i) ? par(u & f) : 0;
                if (C[u].active & j)
                    k += 2 * par(u & g);
                cost[u] = C[u].b[k];
            }
            if (Test().possible(cost))
                return false;
        }
    }
    return true;
}

int test(const vector<P> &ps) {
    constexpr int dim = 7, m = 8;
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
        int sig[8] = {};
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
        int syndrome[8] = {}, count = 0;
        for (int j = 0; j < m; j++)
            if (!sig[j]) {
                int h = 1 << j;
                for (int k = j - 1; k >= 0; k--)
                    if (par(h & sig[k]))
                        h |= 1 << k;
                if (act >> j & 1) {
                    for (int k = 0; k < 8; k++)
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
        int dist[256], todo[256];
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
    if (refined(ps))
        return 5;
    cerr << "Unexcluded case" << endl;
    abort();
}

// Exhaustive graph generation up to operations on the first seven vertices.
using G = array<int, 8>;
G flip(G g, int v) {
    for (int i = 0; i < 8; i++)
        if (g[v] >> i & 1)
            g[i] ^= g[v] ^ (1 << i);
    return g;
}
G swap2(G g, int a, int b) {
    swap(g[a], g[b]);
    for (int &x : g)
        if (((x >> a) ^ (x >> b)) & 1)
            x ^= (1 << a) | (1 << b);
    return g;
}
int label(G g, int n) {
    int z = 0;
    for (int i = 1; i < n; i++)
        z = (z << i) | (g[i] & ((1 << i) - 1));
    return z;
}
vector<G> graphs(int n) {
    vector<G> reps = {G{}};
    for (int s = 2; s <= n; s++) {
        vector<char> seen(s == 8 ? 0 : 1 << (s * (s - 1) / 2));
        vector<G> next;
        for (G h : reps)
            for (int mask = 0; mask < (1 << (s - 1)); mask++) {
                G g = h;
                g[s - 1] = mask;
                for (int i = 0; i < s - 1; i++)
                    if (mask >> i & 1)
                        g[i] |= 1 << (s - 1);
                if (s < 8 && seen[label(g, s)])
                    continue;
                next.push_back(g);
                if (s == 8)
                    continue;
                vector<G> stack;
                auto add = [&](G a) {
                    int r = label(a, s);
                    if (!seen[r]) {
                        seen[r] = 1;
                        stack.push_back(a);
                    }
                };
                add(g);
                while (!stack.empty()) {
                    G t = stack.back();
                    stack.pop_back();
                    for (int v = 0; v < s; v++) {
                        add(flip(t, v));
                        if (v)
                            add(swap2(t, v - 1, v));
                    }
                }
            }
        cerr << "n=" << s << " " << next.size() << " reps" << endl;
        reps = next;
    }
    return reps;
}
int main() {
    // Positive and negative controls for the affine-column test.
    int dummy[128] = {};
    assert(Test().possible(dummy));
    fill(dummy + 1, dummy + 128, 4);
    assert(!Test().possible(dummy));
    array<int, 6> C = {};
    auto gx = graphs(8);
    assert(gx.size() == 7552);
    for (auto G : gx)
        for (int f = 1; f < 256; f++) {
            // Eliminate one input coordinate using the hyperplane equation.
            int p = __builtin_ctz(f);
            auto map = [&](int a) {
                if (a >> p & 1)
                    a ^= f;
                return (a & ((1 << p) - 1)) | ((a >> (p + 1)) << p);
            };
            vector<P> ps;
            for (int i = 0; i < 8; i++) {
                int a = map(1 << i), b = map(G[i]);
                if (!a || !b || a == b)
                    break;
                ps.emplace_back(a, b);
            }
            if (ps.size() == 8) {
                ++C[test(ps)];
            }
        }
    for (int k = 0; k < 6; k++)
        cout << "Exclusion " << k << " count " << C[k] << endl;
}
