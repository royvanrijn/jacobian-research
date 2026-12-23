// The two Petersen counterexamples of order 52. See HECKE_PETERSEN_52.md.
// g++ -O3 -std=c++20 check_petersen_52.cpp -o /tmp/p52 && /tmp/p52
// With --all check the six redundant switch patterns as well.
#ifdef NDEBUG
#error "Run with assertions enabled"
#endif
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <set>
#include <string_view>
#include <vector>

using namespace std;
using Bits = uint64_t;
constexpr int order = 52;
constexpr int budget = (order - 36) / 2;

int size_of(Bits x) { return popcount(x); }
Bits bit(int v) { return Bits(1) << v; }
Bits low(Bits x) { return x & -x; }
int first(Bits x) { return countr_zero(x); }

using Graph = array<Bits, order>;

Graph make_graph(int mask) {
    Graph adj{};
    auto add = [&](int i, int j) {
        assert(i != j && !(adj[i] & bit(j)));
        adj[i] |= bit(j);
        adj[j] |= bit(i);
    };
    for (int i = 0; i < 3; ++i) {
        int x = 17*i, y = 17*((i+1) % 3);
        // Petersen with vertices 0,1 removed and the rest shifted by -2.
        for (int z : {x, x+8}) {
            auto edge = [&](int a, int b) {
                if (min(a,b) >= 2) add(z+a-2, z+b-2);
            };
            for (int k = 0; k < 5; ++k) {
                edge(k, (k+1)%5);
                edge(k, k+5);
                edge(k+5, (k+2)%5 + 5);
            }
        }
        add(x+4, x+10);
        add(x+3, x+16);
        add(x+16, x+8);
        add(x+16, 51);
        bool crossed = mask & bit(i);
        add(x, y+(crossed ? 12 : 2));
        add(x+11, y+(crossed ? 2 : 12));
    }
    for (Bits a : adj) assert(size_of(a) == 3);
    // Connectivity after deletion of each edge.
    for (int u = 0; u < order; ++u) {
        for (Bits e = adj[u]; e; e -= low(e)) {
            Bits seen = bit(u), next = seen;
            while (next) {
                int v = first(next);
                next -= low(next);
                Bits more = adj[v] & ~seen;
                if (v == u) more &= ~low(e);
                seen |= more;
                next |= more;
            }
            assert(size_of(seen) == order);
        }
    }
    return adj;
}

struct Part {
    Bits fibre, neighbours; // neighbours inside the region outside this fibre
    int degree;              // required number of other neighbouring fibres
};

struct Search {
    Graph adj;
    array<int, budget+1> regions{}, partitions{};
    set<vector<Bits>> survivors;
    Bits region;
    int d;
    vector<Part> candidates[order], chosen;

    // Vertices not covered by a given label need a matching in the fibre.
    bool no_isolates(Bits rest) const {
        for (Bits u = rest; u; u -= low(u))
            if (!(adj[first(u)] & rest)) return false;
        return true;
    }

    bool possible() const {
        for (Part p : chosen) {
            Bits f = p.fibre;
            for (Bits u = f; u; u -= low(u))
                if ((adj[first(u)] & ~region) && !no_isolates(f ^ low(u)))
                    return false;
            for (Part q : chosen) {
                if (!(p.neighbours & q.fibre)) continue;
                Bits rest = 0;
                for (Bits u = f; u; u -= low(u))
                    if (!(adj[first(u)] & q.fibre)) rest |= low(u);
                if (!no_isolates(rest)) return false;
            }
        }
        return true;
    }

    void partition(Bits left) {
        int want = d - int(chosen.size());
        if (!left) {
            if (want != 0) return;
            ++partitions[d];
            if (possible()) {
                vector<Bits> blocks;
                for (Part p : chosen) blocks.push_back(p.fibre);
                sort(blocks.begin(), blocks.end());
                assert(survivors.insert(blocks).second);
            }
            return;
        }
        if (want <= 0 || size_of(left) < 3*want) return;
        // An unordered partition has one part through this pivot.
        int i = first(left);
        for (Bits v = left; v; v -= low(v))
            if (candidates[first(v)].size() < candidates[i].size()) i = first(v);

        for (Part p : candidates[i]) {
            if (p.fibre & ~left) continue;
            bool ok = true;
            for (Part q : chosen) {
                int edges = size_of(p.neighbours & q.fibre);
                if (edges > 0 && edges % 2 == 0) ok = false;
            }
            if (!ok) continue;
            chosen.push_back(p);
            Bits rem = left ^ p.fibre;
            for (Part q : chosen) {
                int known = 0;
                for (Part t : chosen) known += bool(q.neighbours & t.fibre);
                int free = size_of(rem & q.neighbours);
                if (known + (free > 0) > q.degree ||
                    known + min(want-1, free) < q.degree) {
                    ok = false;
                    break;
                }
            }
            if (ok) partition(rem);
            chosen.pop_back();
        }
    }

    // Do not assume a fibre connected. Subtract each exit exactly once.
    void subsets(Bits f, Bits rest, int cap, int deg) {
        if (deg < (d > 1)) return;
        int m = size_of(f);
        if (m >= 3 && m%2 && deg < d) {
            Bits near = 0;
            bool ok = true;
            for (Bits u = f; u; u -= low(u)) {
                Bits extra = adj[first(u)] & ~f;
                if (near & extra) { ok = false; break; }
                near |= extra;
            }
            near &= region;
            if (ok && deg <= size_of(near) && size_of(near) <= deg*m)
                for (Bits u = f; u; u -= low(u))
                    candidates[first(u)].push_back({f, near, deg});
        }
        if (m == cap) return;
        while (rest) {
            Bits v = low(rest);
            rest -= v;
            subsets(f | v, rest, cap, deg - size_of(adj[first(v)] & ~region));
        }
    }

    // Frontier expansion in the graph, fixing the least vertex of the set.
    // The full cut can shrink. Only its permanently excluded part is monotone.
    void grow(Bits inside, Bits outside, Bits choices, int cut, int forced) {
        int n = size_of(inside);
        if (forced > budget+2) return;
        if (cut >= 1 && cut <= n/3+2) {
            assert((n-cut)%2 == 0);
            for (d = max(cut-2, n-2*budget); d <= n/3; d += 2) {
                if (d < 1) continue;
                region = inside;
                ++regions[d];
                for (Bits v = inside; v; v -= low(v)) candidates[first(v)].clear();
                subsets(0, inside, n-3*(d-1), 3);
                partition(inside);
            }
        }
        if (n == 3*budget) return;
        while (choices) {
            Bits u = low(choices);
            choices -= u;
            Bits a = adj[first(u)];
            int k = size_of(a & inside);
            grow(inside | u, outside, choices | (a & ~(inside | outside)),
                 cut+3-2*k, forced+size_of(a & outside));
            outside |= u;
            forced += k;
            if (forced > budget+2) return;
        }
    }

    void check(int mask) {
        adj = make_graph(mask);
        for (int j = 0; j < order; ++j) {
            Bits u = bit(j);
            grow(u, u-1, adj[j] & ~(u-1), 3, size_of(adj[j] & (u-1)));
        }
        constexpr int counts[2][budget+1] = {
            {0, 0, 6, 27, 48, 291, 930, 3136, 7586},
            {0, 0, 6, 27, 48, 279, 744, 2298, 5712}
        };
        constexpr int before[budget+1] = {0, 0, 24, 36, 144, 0, 0, 0, 0};
        cout << "switch mask " << mask << ", d / regions / partitions\n";
        for (int i = 1; i <= budget; ++i) {
            cout << i << " " << regions[i] << " " << partitions[i] << "\n";
            assert(regions[i] == counts[popcount(unsigned(mask)) % 2][i]);
            assert(partitions[i] == before[i]);
        }
        set<vector<Bits>> expected;
        for (int x : {0, 17, 34}) {
            Bits a = 7, b = bit(11) | bit(12) | bit(14);
            Bits c = (bit(17)-1) ^ a ^ b;
            expected.insert({a << x, b << x, c << x});
        }
        assert(survivors == expected);
        cout << "Only the three stated partitions remain for the pentagon argument.\n";
    }
};

int main(int argc, char **argv) {
    assert(argc == 1 || (argc == 2 && string_view(argv[1]) == "--all"));
    for (int mask = 0; mask < (argc == 1 ? 2 : 8); ++mask)
        Search{}.check(mask);
}
