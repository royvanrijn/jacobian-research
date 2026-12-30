// Read the ASCII output of plantri 5.8 -c5a, orders 12 through 24.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>
using namespace std;
using Mask = uint32_t;
Mask bit(int i) { return Mask(1) << i; }
Mask above(int i) { return ~(bit(i + 1) - 1); }

struct Graph {
    int n, order[24];
    Mask all, adj[24] = {}, colour[4] = {};
    vector<int> ring[24];
    vector<Mask> good;
    vector<array<Mask, 3>> triples;

    explicit Graph(const string& line) {
        istringstream in(line);
        in >> n;
        const auto separator = in.get();
        assert(12 <= n && n <= 24 && separator == ' ');
        all = bit(n) - 1;
        string row;
        for (int i = 0; i < n; ++i) {
            getline(in, row, ',');
            for (char c : row) {
                int j = c - 'a';
                assert(0 <= j && j < n && i != j && !(adj[i] & bit(j)));
                adj[i] |= bit(j);
                ring[i].push_back(j);
            }
            assert(ring[i].size() >= 5);
        }
        for (int i = 0; i < n; ++i) {
            int prev = ring[i].back();
            for (int j : ring[i]) {
                assert((adj[j] & bit(i)) && (adj[j] & bit(prev)));
                prev = j;
            }
        }
    }

    // An induced pentagon is determined by its least vertex i, its
    // neighbours j<k there and the intervening edge between B and C.
    bool internal() const {
        int stars = 0;
        for (int i = 0; i < n; ++i) stars += popcount(adj[i]) == 5;
        for (int i = 0; i < n; ++i) {
            Mask a = adj[i] & above(i);
            for (Mask p = a; p; p &= p - 1) {
                int j = countr_zero(p);
                for (Mask q = a & above(j) & ~adj[j]; q; q &= q - 1) {
                    int k = countr_zero(q);
                    Mask b = above(i) & ~adj[i] & adj[j] & ~adj[k];
                    Mask c = above(i) & ~adj[i] & adj[k] & ~adj[j];
                    for (; b; b &= b - 1) stars -= popcount(adj[countr_zero(b)] & c);
                }
            }
        }
        return stars == 0;
    }

    void schedule(Mask fixed) {
        Mask todo = all ^ fixed;
        int pos = popcount(fixed);
        while (todo) {
            int v = -1, best = -1;
            for (Mask p = todo; p; p &= p - 1) {
                int i = countr_zero(p);
                int score = 32 * popcount(adj[i] & ~todo) + popcount(adj[i] & todo);
                if (score > best) { best = score; v = i; }
            }
            todo ^= bit(v);
            order[pos++] = v;
        }
    }

    template<class F> void extend(int pos, const F& visit) {
        if (pos == n) { visit(); return; }
        int v = order[pos];
        for (Mask& part : colour) {
            if (part & adj[v]) continue;
            part |= bit(v);
            extend(pos + 1, visit);
            part ^= bit(v);
        }
    }

    void targets() {
        // Fix a facial triangle, identify complementary cuts at vertex 0.
        colour[0] = 1;
        colour[1] = bit(ring[0][0]);
        colour[2] = bit(ring[0][1]);
        schedule(colour[0] | colour[1] | colour[2]);
        extend(3, [&]() {
            array<Mask, 3> cuts;
            for (int i = 1; i < 4; ++i) cuts[i-1] = colour[0] | colour[i];
            triples.push_back(cuts);
            good.insert(good.end(), cuts.begin(), cuts.end());
        });
        sort(good.begin(), good.end());
        good.erase(unique(good.begin(), good.end()), good.end());
    }

    Mask reach(Mask seen, Mask allowed) const {
        for (Mask layer = seen; layer; ) {
            Mask next = 0;
            for (; layer; layer &= layer - 1) next |= adj[countr_zero(layer)];
            layer = next & allowed & ~seen;
            seen |= layer;
        }
        return seen;
    }

    bool connected(Mask w) const { return w && reach(w & -w, w) == w; }

    bool repairs(Mask x, Mask z, int v) const {
        Mask d = x ^ z;
        if (d & bit(v)) d ^= all;
        return !(x & adj[v] & ~d) && connected(d) && connected(all ^ d);
    }

    bool common_target(Mask x, Mask y, int v) const {
        for (const auto& t : triples) {
            auto works = [&](Mask a) {
                for (Mask z : t) if (repairs(a, z, v)) return true;
                return false;
            };
            // Both starts may use the same member of this triple.
            if (works(x) && works(y)) return true;
        }
        return false;
    }

    // KEMPE_COMPATIBILITY.md. On the specified exterior, both x and z
    // must admit one common second bit. Test the union of equal-bit edges.
    bool shared(Mask domain, Mask x, Mask z) const {
        Mask side[2] = {}, todo = domain;
        while (todo) {
            Mask layer = todo & -todo;
            int b = 0;
            while (layer) {
                side[b] |= layer;
                todo &= ~layer;
                Mask next = 0;
                for (Mask p = layer; p; p &= p - 1) {
                    int i = countr_zero(p);
                    Mask equal_x = bit(i) & x ? x : ~x;
                    Mask equal_z = bit(i) & z ? z : ~z;
                    next |= adj[i] & (equal_x | equal_z);
                }
                if (next & side[b]) return false;
                b ^= 1;
                layer = next & todo;
            }
        }
        return true;
    }

    bool needs_repair(Mask x, int v) const {
        Mask spokes = adj[v] & x;
        assert(popcount(spokes) == 2);
        // Opposite second bits on the two neighbours. They obstruct
        // extension precisely when joined inside x away from v.
        if ((reach(spokes & -spokes, x ^ bit(v)) & spokes) != spokes) return false;
        int found = 0;
        bool exterior = false;
        for (Mask z : good) {
            Mask d = x ^ z;
            if (d & bit(v)) d ^= all;
            if (!(d & spokes) || !connected(d) || !connected(all ^ d)) continue;
            if ((d & spokes) == spokes) ++found;
            exterior = exterior || shared(all & ~(adj[v] | bit(v)), x, z);
            if (found >= 3 && exterior) return true;
        }
        cerr << "Missing repair at vertex " << v << " on input bit " << x << endl;
        exit(1);
    }
};

int main() {
    ios::sync_with_stdio(false);
    long long graphs = 0, internal = 0, cases = 0, both = 0, bits = 0, failed = 0;
    string line;
    while (getline(cin, line)) {
        Graph g(line);
        ++graphs;
        if (!g.internal()) continue;
        ++internal;
        g.targets();
        for (int v = 0; v < g.n; ++v) {
            if (g.ring[v].size() != 5) continue;
            g.schedule(g.adj[v] | bit(v));  // leave v uncoloured
            unordered_map<Mask, bool> checked;
            auto test = [&](Mask x) {
                auto [it, fresh] = checked.emplace(x, false);
                if (fresh) {
                    ++bits;
                    it->second = g.needs_repair(x, v);
                    failed += it->second;
                }
                return it->second;
            };
            for (int i = 0; i < 5; ++i) {
                auto rim = [&](int a) { return bit(g.ring[v][(i + a) % 5]); };
                g.colour[0] = rim(0) | rim(2);
                g.colour[1] = rim(1);
                g.colour[2] = rim(3);
                g.colour[3] = rim(4);
                g.extend(6, [&]() {
                    ++cases;
                    Mask b = bit(v) | g.colour[1];
                    Mask x = b | g.colour[2], y = b | g.colour[3];
                    bool first = test(x), second = test(y);
                    if (first && second) {
                        ++both;
                        if (!g.common_target(x, y, v)) {
                            cerr << "No common target on " << line << " at " << v << endl;
                            exit(1);
                        }
                    }
                });
            }
        }
    }
    cout << graphs << ' ' << internal << ' ' << cases << ' ' << both
         << ' ' << bits << ' ' << failed << endl;
}
