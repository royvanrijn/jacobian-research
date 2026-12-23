// Binary cut and noncrossing matching certificate on Steinberger's rings.
// g++ -std=c++20 -O3 -fopenmp check_kempe_rings.cpp -o check_kempe_rings
// Feed steinberger_rings.txt on stdin. No assertions may be disabled.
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

using Mask = unsigned;
int low(Mask x) { assert(x); return countr_zero(x); }
int weight(Mask x) { return popcount(x); }
Mask bit(int i) { return 1u << i; }

struct Disk {
    int id = 0, n = 0, r = 0, recorded = 0;
    Mask adj[30]{};

    void edge(int i, int j) {
        assert(0 <= i && i < n && 0 <= j && j < n && i != j);
        assert(!(adj[i] & bit(j)));
        adj[i] |= bit(j);
        adj[j] |= bit(i);
    }

    bool read() {
        string data;
        if (!(cin >> id >> n >> r >> recorded >> data)) return false;
        assert(6 <= r && r <= 16 && r < n && n <= 29);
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
struct Table {
    int m, size, width, count = 0;
    uint64_t near[128][2]{};
    vector<int> coset;          // absolute position within members for each state and matching
    vector<uint16_t> members;   // states of each class

    Table(int half, int budget): m(half), size(1 << (2*m-2)), width(1 << (m-1)) {
        for (int i = 0; i < width; ++i)
            for (int j = 0; j < width; ++j) {
                int k = weight(i^j);
                if (min(k, m-k) <= budget) near[i][j/64] |= uint64_t(1) << (j%64);
            }
        vector<vector<Mask>> matchings;
        vector<Mask> pending;
        auto visit = [&](auto self, Mask available) -> void {
            if (!available) {
                matchings.push_back(pending);
                return;
            }
            Mask first = bit(low(available));
            for (Mask t = available ^ first; t; t &= t-1) {
                Mask last = bit(low(t)), interval = last-first;
                if (weight(available & interval)%2 == 1) {
                    bool ok = true;
                    for (Mask pair : pending)
                        if (weight(pair & interval) == 1) ok = false;
                    if (!ok) continue;
                    pending.push_back(first | last);
                    self(self, available ^ pending.back());
                    pending.pop_back();
                }
            }
        };
        visit(visit, bit(2*m)-1);
        static constexpr int catalan[] = {1,1,2,5,14,42,132,429,1430};
        count = int(matchings.size());
        assert(count == catalan[m]);
        coset.assign(size*count, -1);
        members.reserve(size*count);
        for (int p = 0; p < count; ++p) {
            // Omit the pair containing the last coordinate. Pair flips
            // on the other pairs generate the entire orbit modulo complement.
            vector<int> flips{0};
            for (Mask pair : matchings[p]) {
                if (pair & bit(2*m-1)) continue;
                int len = int(flips.size());
                for (int i = 0; i < len; ++i)
                    flips.push_back(flips[i] ^ int(pair & (size-1)));
            }
            assert(int(flips.size()) == width);
            for (int i = 0; i < size; ++i) if (coset[i*count+p] == -1) {
                for (int f : flips) {
                    int j = i ^ f;
                    assert(coset[j*count+p] == -1);
                    coset[j*count+p] = int(members.size());
                    members.push_back(j);
                }
            }
        }
        assert(int(members.size()) == size*count);
    }
};

struct Ring {
    int r, total = 0;
    Mask full;
    vector<int> ternary, number, ids;
    vector<Table> tables;
    struct Group { int first, base, index; };
    vector<Group> groups;
    int classes = 0; // 64-bit coverage words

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

    explicit Ring(int length, int budget = 2): r(length), full(bit(r)-1), ternary(bit(r)) {
        for (Mask a = 1; a <= full; ++a) ternary[a] = (a & 1) + 3*ternary[a >> 1];
        number.assign(2*ternary[bit(r-2)], -1);
        for (int m = 1; 2*m <= r; ++m) {
            tables.emplace_back(m, budget);
            const Table& t = tables.back();
            for (Mask a = 1; a <= full; ++a) if (weight(a) == 2*m) {
                groups.push_back({int(ids.size()), classes, m-1});
                classes += t.width*t.count*(t.width == 128 ? 2 : 1);
                int at[16], k = 0;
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
    int order[30]{}, filled = 0;
    vector<int>& depth;
    Fill(const Disk& d, const Ring& t, vector<int>& level):
        disk(d), ring(t), depth(level) {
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
        if (i == disk.n) {
            int p = ring.trace(b|d, c|d);
            if (depth[p] < 0) { depth[p] = 0; ++filled; }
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

// Each bit in hit records whether a state in a matching class can
// already reach a ranked state with the permitted number of pair flips.
// need counts matchings still uncovered for that state and first cut.
// Synchronous ranks use only states of exactly the previous round.
int solve(const Disk& d, const Ring& ring) {
    vector<int> depth(ring.total, -1);
    Fill f(d, ring, depth);
    f.visit(0,0,0,0,0,0);
    assert(f.filled == d.recorded);
    int left = ring.total - f.filled;
    vector<uint64_t> hit(ring.classes, 0);
    vector<uint16_t> need(ring.ids.size());
    for (auto g : ring.groups) {
        const auto& t = ring.tables[g.index];
        fill_n(need.data()+g.first, t.size, t.count);
    }
    int round = 0;
    while (left) {
        int initial = left;
        for (auto g : ring.groups) {
            const Table& t = ring.tables[g.index];
            const int* ids = ring.ids.data()+g.first;
            auto remaining = need.data()+g.first;
            auto marked = hit.data()+g.base;
            for (int i = 0; i < t.size; ++i) if (depth[ids[i]] == round) {
                const int* list = t.coset.data() + i*t.count;
                for (int p = 0; p < t.count; ++p) {
                    int base = list[p] & ~(t.width-1);
                    int pos = list[p] - base;
                    int chunks = t.width == 128 ? 2 : 1;
                    auto hitptr = marked + (base >> min(6, t.m-1));
                    for (int h = 0; h < chunks; ++h) {
                        auto add = t.near[pos][h] & ~hitptr[h];
                        hitptr[h] |= add;
                        while (add) {
                            int v = t.members[base+64*h+countr_zero(add)];
                            assert(remaining[v] > 0);
                            if (--remaining[v] == 0 && depth[ids[v]] < 0) {
                                depth[ids[v]] = round+1;
                                --left;
                            }
                            add &= add-1;
                        }
                    }
                }
            }
        }
        if (left == initial) {
            return -left;
        }
        ++round;
    }
    return round;
}

int main(int argc, char** argv) {
    vector<Disk> disks;
    Disk d;
    while (d.read()) { disks.push_back(d); d = Disk{}; }
    assert(cin.eof() && disks.size() == 2822);
    // Controls on the bare pentagon and the one-interval game.
    Disk wheel;
    wheel.n = 6; wheel.r = 5; wheel.recorded = 5;
    for (int i = 0; i < 5; ++i) {
        wheel.edge(i,(i+1)%5);
        wheel.edge(i,5);
    }
    assert(solve(wheel,Ring(5)) == -5);
    assert(disks[96].id == 97 && disks[96].r == 11);
    assert(solve(disks[96],Ring(11,1)) == -5640);
    cout << "Unranked states on pentagon 5, on disk 97 with one interval 5640" << endl;
    int first = argc > 1 ? stoi(argv[1]) : 6;
    int last = argc > 2 ? stoi(argv[2]) : 16;
    assert(6 <= first && first <= last && last <= 16);
    for (int r = first; r <= last; ++r) {
        Ring ring(r);
        vector<int> cases;
        for (int i = 0; i < int(disks.size()); ++i) {
            assert(disks[i].id == i+1);
            if (disks[i].r == r) cases.push_back(i);
        }
        vector<int> answer(cases.size());
        #pragma omp parallel for schedule(dynamic)
        for (int i = 0; i < int(cases.size()); ++i)
            answer[i] = solve(disks[cases[i]], ring);
        int h = *max_element(answer.begin(),answer.end());
        int first_id = disks[cases[find(answer.begin(),answer.end(),h)-answer.begin()]].id;
        assert(*min_element(answer.begin(),answer.end()) >= 0);
        cout << r << ' ' << cases.size() << ' ' << ring.total << ' ' << h << ' ' << first_id << endl;
    }
}
