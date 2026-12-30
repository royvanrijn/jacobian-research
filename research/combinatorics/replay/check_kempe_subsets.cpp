// All-subset interval closure on facial walks of length at most 19.
// g++ -std=c++20 -O3 -march=native -fopenmp check_kempe_subsets.cpp
// Standard input contains generated test disks. Keep assertions enabled.
#ifdef NDEBUG
#error Run with assertions enabled
#endif
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>
#include <utility>
#include <vector>
using namespace std;

using Mask = uint64_t;
int low(Mask x) { assert(x); return countr_zero(x); }
int weight(Mask x) { return popcount(x); }
Mask bit(int i) { return uint64_t(1) << i; }

struct Disk {
    int id = 0, n = 0, r = 0, recorded = 0;
    Mask adj[36]{};

    void edge(int i, int j) {
        assert(0 <= i && i < n && 0 <= j && j < n && i != j);
        assert(!(adj[i] & bit(j)));
        adj[i] |= bit(j);
        adj[j] |= bit(i);
    }

    bool read() {
        string data;
        if (!(cin >> id >> n >> r >> recorded >> data)) return false;
        assert(5 <= r && r <= 19 && r < n && n <= 36);
        for (int i = 0; i < r; ++i) edge(i, (i+1)%r);
        assert(data.size() == 2u*(3*n-3-2*r));
        auto digit = [](char c) {
            assert(('0' <= c && c <= '9') || ('A' <= c && c <= 'Z'));
            return c <= '9' ? c-'0' : c-'A'+10;
        };
        for (size_t i = 0; i < data.size(); i += 2) {
            int u = digit(data[i]), v = digit(data[i+1]);
            assert(u < v && v >= r);
            edge(u,v);
        }
        return true;
    }
};

// For a nonempty first-cut transition set of size 2m, y at its
// transitions means the edge differences of the second bit. Off the
// transitions the differences must be 1. Normalize the last to 0 on
// the transitions, then parity fixes the penultimate.

using Word = uint64_t;
struct Table {
    // Preorder tree of the noncrossing matchings. A node either records
    // a completed matching (flip = -1), or introduces a pair generator.
    // jump is the index after that generator's entire subtree.
    struct Node { int jump, flip; };
    int size;
    vector<Node> nodes;

    explicit Table(int m): size(1 << (2*m-2)) {
        vector<int> path;
        int leaves = 0;
        auto build = [&](auto self, int available) -> void {
            if (!available) {
                ++leaves;
                nodes.push_back({0, -1});
                return;
            }
            int first = available & -available;
            for (int rest = available ^ first; rest; rest &= rest-1) {
                int last = rest & -rest, interval = last-first;
                if (weight(available & interval)%2 == 0) continue;
                bool ok = true;
                for (int pair : path) if (weight(pair & interval) == 1) ok = false;
                if (!ok) continue;
                int i = int(nodes.size()), pair = first | last;
                // The pair meeting the last transition is redundant.
                // Flipping every pair at once is a palette permutation.
                int flip = (last == 1 << (2*m-1)) ? 0 : (pair & (size-1));
                nodes.push_back({0, flip});
                path.push_back(pair);
                self(self, available ^ pair);
                path.pop_back();
                nodes[i].jump = int(nodes.size());
            }
        };
        build(build, (1 << (2*m))-1);
        static constexpr int catalan[] = {1,1,2,5,14,42,132,429,1430,4862};
        assert(leaves == catalan[m]);
    }
};

struct Ring {
    int r, total = 0;
    Mask full;
    vector<int> ternary, number, ids;
    vector<Table> tables;
    struct Group { int first, index; };
    vector<Group> groups;

    // Nonzero edge differences come in three types, permuted freely.
    // Label the last type 0, and the last of the other two types 1.
    int key(Mask a, Mask b) const {
        Mask u = full ^ a, v = full ^ b, w = full ^ (a ^ b);
        assert((a | b) == full);
        if (u > w) swap(u,w);
        if (v > w) swap(v,w);
        if (u > v) swap(u,v);
        return 2*ternary[u] + ternary[v];
    }

    explicit Ring(int length): r(length), full(bit(r)-1), ternary(bit(r)) {
        for (Mask a = 1; a <= full; ++a) ternary[a] = (a & 1) + 3*ternary[a >> 1];
        number.assign(2*ternary[bit(r-2)], -1);
        for (int m = 1; 2*m <= r; ++m) {
            tables.emplace_back(m);
            const Table& t = tables.back();
            for (Mask a = 1; a <= full; ++a) if (weight(a) == 2*m) {
                groups.push_back({int(ids.size()), m-1});
                int at[18], k = 0;
                for (Mask s = a; s; s &= s-1) at[k++] = low(s);
                for (int i = 0; i < t.size; ++i) {
                    Mask b = full ^ a;
                    for (Mask s = i; s; s &= s-1) b |= bit(at[low(s)]);
                    if ((weight(i) ^ r) & 1) b |= bit(at[2*m-2]);
                    int code = key(a,b);
                    assert(code < int(number.size()));
                    if (number[code] == -1) number[code] = total++;
                    ids.push_back(number[code]);
                }
            }
        }
        int p = 1;
        for (int i = 0; i < r; ++i) p *= 3;
        assert(total == (r%2 ? (p-3)/24 : (p+15)/24));
        assert(int(ids.size()) == 3*total - (r%2 ? 0 : 2));
    }

    int trace(Mask x, Mask y) const {
        auto delta = [&](Mask z) {
            z &= full;
            return (z ^ (z >> 1) ^ ((z & 1) << (r-1)));
        };
        int id = number[key(delta(x),delta(y))];
        assert(id >= 0);
        return id;
    }
};

// Enumerate pairs of bits on the completion, modulo permutation of
// the four pairs. Introduce a new pair only in order of first use.
struct Fill {
    const Disk& disk;
    const Ring& ring;
    int order[36]{}, filled = 0;
    bool first_only = false;
    vector<uint8_t>& live;
    Fill(const Disk& d, const Ring& t, vector<uint8_t>& level):
        disk(d), ring(t), live(level) {
        Mask used = 0;
        for (int i = 0; i < d.n; ++i) {
            pair<int,int> best{-1,-1};
            for (int v = 0; v < d.n; ++v) if (!(used & bit(v))) {
                pair<int,int> score{weight(d.adj[v] & used), weight(d.adj[v])};
                if (score > best) { best = score; order[i] = v; }
            }
            used |= bit(order[i]);
        }
    }
    void visit(int i, int used, Mask a, Mask b, Mask c, Mask d) {
        if (first_only && filled) return;
        if (i == disk.n) {
            int p = ring.trace(b|d, c|d);
            if (live[p]) { live[p] = 0; ++filled; }
            return;
        }
        int v = order[i];
        Mask t = bit(v), e = disk.adj[v];
        if (!(a&e)) visit(i+1, max(used,1), a|t,b,c,d);
        if (used >= 1 && !(b&e)) visit(i+1, max(used,2), a,b|t,c,d);
        if (used >= 2 && !(c&e)) visit(i+1, max(used,3), a,b,c|t,d);
        if (used >= 3 && !(d&e)) visit(i+1, 4, a,b,c,d|t);
    }
};

// Bit j of the result equals bit (j XOR k) of the input. Each stage
// swaps the two halves in every block of the indicated power of two.
Word permute(Word w, int k) {
    if (k&1)  w = ((w&0x5555555555555555ULL)<<1)  | ((w>>1)&0x5555555555555555ULL);
    if (k&2)  w = ((w&0x3333333333333333ULL)<<2)  | ((w>>2)&0x3333333333333333ULL);
    if (k&4)  w = ((w&0x0f0f0f0f0f0f0f0fULL)<<4)  | ((w>>4)&0x0f0f0f0f0f0f0f0fULL);
    if (k&8)  w = ((w&0x00ff00ff00ff00ffULL)<<8)  | ((w>>8)&0x00ff00ff00ff00ffULL);
    if (k&16) w = ((w&0x0000ffff0000ffffULL)<<16) | ((w>>16)&0x0000ffff0000ffffULL);
    if (k&32) w = (w<<32) | (w>>32);
    return w;
}

struct Work {
    // A group has at most 2^16 assignments, hence at most 1024 words.
    // At depth h, cur[h] consists of assignments whose entire orbit
    // under the h generators on the current path is still live.
    alignas(64) Word cur[11][1024], need[1024];
    int n;

    bool search(const Table& t, int depth, int i, int end) {
        const Word* a = cur[depth];
        Word* b = cur[depth+1];
        while (i < end) {
            const auto& p = t.nodes[i++];
            if (p.flip < 0) {
                // Complete matching. These assignments have support.
                Word more = 0;
                for (int u = 0; u < n; ++u) {
                    need[u] &= ~a[u];
                    more |= need[u];
                }
                return !more;
            }
            int x = p.flip >> 6, y = p.flip & 63;
            Word any = 0;
            for (int u = 0; u < n; ++u) {
                b[u] = a[u] & permute(a[u ^ x], y);
                any |= need[u] & b[u];
            }
            // Later intersections can only shrink this set. Once all
            // states have support no other matching needs examination.
            if (any && search(t, depth+1, i, p.jump)) return true;
            i = p.jump;
        }
        return false;
    }

    int sweep(const Ring& ring, vector<uint8_t>& live) {
        int result = 0;
        for (const auto& g : ring.groups) {
            const auto& t = ring.tables[g.index];
            n = (t.size+63)/64;
            const int* ids = ring.ids.data()+g.first;
            fill_n(cur[0], n, 0);
            int active = 0;
            for (int j = 0; j < t.size; ++j) if (live[ids[j]]) {
                cur[0][j/64] |= Word(1) << (j%64);
                ++active;
            }
            if (!active || active == t.size) continue;
            copy_n(cur[0], n, need);
            if (search(t, 0, 0, int(t.nodes.size()))) continue;
            for (int j = 0; j < n; ++j) for (Word w = need[j]; w; w &= w-1) {
                auto& alive = live[ids[64*j+countr_zero(w)]];
                if (alive) {
                    alive = 0;
                    ++result;
                }
            }
        }
        return result;
    }
};

// The fourth input field gives the number of interior vertices whose
// incident edges should be tested, starting at d.r. A missing edge
// is returned as 1000000+64*(i-d.r)+j. Zero leaves this test off.
int obstruction(const Disk& d, const Ring& ring, const vector<uint8_t>& live, int left) {
    assert(0 <= d.recorded && d.recorded <= d.n-d.r);
    for (int i = d.r; i < d.r+d.recorded; ++i) {
        for (int j = 0; j < d.n; ++j) if (d.adj[i]&bit(j)) {
            Disk h = d;
            h.adj[i] ^= bit(j);
            h.adj[j] ^= bit(i);
            vector<uint8_t> copy = live;
            Fill test(h, ring, copy);
            test.first_only = true;
            test.visit(0,0,0,0,0,0);
            if (!test.filled) return 1000000+64*(i-d.r)+j;
        }
    }
    return -left;
}

struct Result { int initial, residual, code; };
Result solve(const Disk& d, const Ring& ring) {
    vector<uint8_t> live(ring.total, 1);
    Fill f(d, ring, live);
    f.visit(0,0,0,0,0,0);
    int left = ring.total-f.filled;
    const int initial = left;
    Work work{};
    for (int pass = 1; ; ++pass) {
        int killed = work.sweep(ring, live);
        left -= killed;
        assert(left >= 0);
        if (!left) return {initial, 0, pass};
        if (!killed) return {initial, left, obstruction(d, ring, live, left)};
    }
}

int main() {
    vector<Disk> disks;
    Disk d;
    while (d.read()) {
        disks.push_back(d);
        d = Disk{};
    }
    assert(cin.eof());
    for (int r = 5; r <= 19; ++r) {
        if (none_of(disks.begin(), disks.end(), [&](const Disk& a){return a.r == r;})) continue;
        Ring ring(r);
        #pragma omp parallel for schedule(dynamic)
        for (int j = 0; j < int(disks.size()); ++j) if (disks[j].r == r) {
            auto z = solve(disks[j], ring);
            #pragma omp critical
            cout << disks[j].id << ' ' << r << ' ' << z.initial << ' ' << z.residual << ' ' << z.code << endl;
        }
    }
}
