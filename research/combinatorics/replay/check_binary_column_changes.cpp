// Exact column changes for the 34-coordinate matrix in BINARY_ELEVEN.md.
// Build with assertions enabled. OpenMP only partitions independent loops.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <initializer_list>
#include <iostream>
#include <unordered_map>
#include <vector>

#ifdef NDEBUG
#error Enable assertions for the column search
#endif

using namespace std;
using Word = uint64_t;
constexpr int K = 11, Q = 1 << K, N = 34;
constexpr Word rows[K] = {
    11481466881,13205473282,15475658756,620457992,10094145552,7998193696,
    6167142464,11339806848,8946940160,15297151488,14510117888
};
struct Pair { int u, v; };
using Groups = unordered_map<Word, vector<Pair>>;
Word word[Q];
bool old[Q];

Word bit(int j) { return Word(1) << j; }
int weight(Word x) { return __builtin_popcountll(x); }
int dot(int a, int b) { return __builtin_parity(a & b); }
bool hits(int g, Pair e) { return dot(e.u, g) & dot(e.v, g); }

Groups prepare() {
    for (int j = 0; j < N; ++j) {
        int g = 0;
        for (int i = 0; i < K; ++i) g |= ((rows[i] >> j) & 1) << i;
        assert(g && !old[g]);
        old[g] = true;
    }
    Groups groups;
    for (int u = 1; u < Q; ++u) {
        word[u] = word[u & (u - 1)] ^ rows[__builtin_ctz(u)];
        assert(11 <= weight(word[u]) && weight(word[u]) <= 24);
        for (int v = 1; v < u; ++v) {
            Word common = word[u] & word[v];
            if (weight(common) <= 3) groups[common].push_back({v, u});
        }
    }
    assert(groups.at(0).size() == 8);
    return groups;
}

// Direct verification on all pairs, without the intersection grouping.
void witness(Word deleted, initializer_list<int> added, int distance, int bad) {
    Word w[Q] = {};
    int d = 100, errors = 0;
    for (int u = 1; u < Q; ++u) {
        w[u] = word[u] & ~deleted;
        for (int g : added) {
            assert(g > 0 && g < Q && !old[g] && count(added.begin(), added.end(), g) == 1);
            w[u] = (w[u] << 1) | dot(g, u);
        }
        d = min(d, weight(w[u]));
        for (int v = 1; v < u; ++v) errors += !(w[u] & w[v]);
    }
    assert(d == distance && errors == bad);
}

vector<Pair> exposed(const Groups& groups, Word d) {
    vector<Pair> edges;
    for (Word s = d; ; s = (s - 1) & d) {
        auto it = groups.find(s);
        if (it != groups.end()) edges.insert(edges.end(), it->second.begin(), it->second.end());
        if (!s) return edges;
    }
}

// Add x.g = 1, putting the right hand side in bit zero.
bool insert_one(unsigned x, unsigned* basis) {
    x = 2*x + 1;
    while (x > 1) {
        unsigned& y = basis[31 - __builtin_clz(x)];
        if (!y) { y = x; return true; }
        x ^= y;
    }
    return x == 0;
}
bool consistent(int g, const vector<Pair>& edges) {
    unsigned basis[K+1] = {};
    for (Pair e : edges)
        if (!hits(g, e) && (!insert_one(e.u, basis) || !insert_one(e.v, basis)))
            return false;
    return true;
}
void two_columns(const Groups& groups) {
    assert(!consistent(0, groups.at(0)) && consistent(482, groups.at(0)));
    int systems = 0;
    for (int i = 0; i < N; ++i) for (int j = 0; j < i; ++j) {
        auto edges = exposed(groups, bit(i) | bit(j));
        for (int g = 0; g < Q; ++g) {
            assert(!consistent(g, edges));
            ++systems;
        }
    }
    assert(systems == 1148928);
    cout << "Inconsistent two-column systems " << systems << endl;
}

// Try to leave fewer than the stated minimum. At least one choice must
// cover its average share of the required pairs. Allow repeated choices.
struct Mask {
    Word a = 0, b = 0;
    int size() const { return weight(a) + weight(b); }
    Mask without(Mask h) const { return {a & ~h.a, b & ~h.b}; }
    void set(int i) { (i < 64 ? a : b) |= bit(i % 64); }
};
template<int left>
bool possible(Mask remain, const vector<Mask>& covers, int limit) {
    const int m = remain.size();
    for (Mask c : covers) {
        Mask next = remain.without(c);
        if constexpr (left == 1) {
            if (next.size() < limit) return true;
        } else if (left * (m - next.size()) > m - limit &&
                   possible<left-1>(next, covers, limit)) {
            return true;
        }
    }
    return false;
}
template<int t>
void minimum(const Groups& groups, int limit) {
    vector<Word> deletions;
    for (int i = 0; i < N; ++i) {
        if (t == 1) deletions.push_back(bit(i));
        for (int j = 0; j < i; ++j) {
            if (t == 2) deletions.push_back(bit(i) | bit(j));
            if (t == 3) for (int k = 0; k < j; ++k)
                deletions.push_back(bit(i) | bit(j) | bit(k));
        }
    }
    int lo = 1000, hi = 0;
    #pragma omp parallel for reduction(min:lo) reduction(max:hi) schedule(dynamic)
    for (size_t id = 0; id < deletions.size(); ++id) {
        auto edges = exposed(groups, deletions[id]);
        int m = int(edges.size());
        assert(m <= 128);
        lo = min(lo, m);
        hi = max(hi, m);
        Mask full;
        for (int j = 0; j < m; ++j) full.set(j);
        vector<Mask> covers;
        for (int g = 1; g < Q; ++g) if (!old[g]) {
            Mask c;
            for (int j = 0; j < m; ++j) if (hits(g, edges[j])) c.set(j);
            covers.push_back(c);
        }
        assert(!possible<t>(full, covers, limit));
    }
    cout << "Changed " << t << ", deletions " << deletions.size() << ", exposed "
         << lo << " to " << hi << ", minimum " << limit << endl;
}

// Bucket N is the original empty intersection. Buckets 0,...,33 are
// singleton intersections. A bit indicates one pair in that bucket.
struct alignas(64) Cover { uint32_t mask[N+1] = {}; };
Cover hit[Q], full;
using Histogram = array<Word, N+1>;
struct Counts {
    Histogram two{}, three{}, four{};
    Word triangles = 0, distance12 = 0;
};

void add_columns(const Groups& groups) {
    for (int j = 0; j <= N; ++j) {
        const auto& edges = groups.at(j == N ? 0 : bit(j));
        assert(edges.size() < 32);
        full.mask[j] = (1u << edges.size()) - 1;
        for (int g = 1; g < Q; ++g)
            for (Pair e : edges) hit[g].mask[j] = 2*hit[g].mask[j] + hits(g, e);
    }
    // Complete any partial cover of the eight original pairs.
    vector<int> last[256];
    for (int m = 0; m < 256; ++m)
        for (int g = 1; g < Q; ++g) if (!old[g] && (m | hit[g].mask[N]) == 255)
            last[m].push_back(g);
    assert(last[0].empty());
    vector<Counts> counts(Q);
    #pragma omp parallel for schedule(dynamic)
    for (int a = 1; a < Q; ++a) if (!old[a]) {
        auto& z = counts[a];
        for (int b = 1; b < a; ++b) if (!old[b]) {
            Cover ab;
            for (int j = 0; j <= N; ++j)
                ab.mask[j] = full.mask[j] & ~(hit[a].mask[j] | hit[b].mask[j]);
            if (!ab.mask[N]) {
                int n = count(ab.mask, ab.mask+N, 0u);
                ++z.two[n];
                assert(n == 0);
                int distance = 100;
                for (int u = 1; u < Q; ++u)
                    distance = min(distance, weight(word[u]) + dot(u, a) + dot(u, b));
                assert(distance == 11 || distance == 12);
                z.distance12 += distance == 12;
            }
            for (int c = 1; c < b; ++c) if (!old[c]) {
                Cover abc;
                for (int j = 0; j <= N; ++j)
                    abc.mask[j] = ab.mask[j] & ~hit[c].mask[j];
                if (!abc.mask[N]) {
                    int n = count(abc.mask, abc.mask+N, 0u);
                    ++z.three[n];
                    assert(n <= 2);
                    if (n == 2) {
                        Word s = 0;
                        for (int j = 0; j < N; ++j) if (!abc.mask[j]) s |= bit(j);
                        int missed = 0;
                        for (Pair e : groups.at(s))
                            missed += !(hits(a,e) || hits(b,e) || hits(c,e));
                        assert(missed >= 3);
                    }
                }
                for (int d : last[255 ^ abc.mask[N]]) {
                    if (d >= c) break;
                    int n = 0;
                    for (int j = 0; j < N; ++j) n += !(abc.mask[j] & ~hit[d].mask[j]);
                    ++z.four[n];
                    if (n < 3) continue;
                    Word pos[N];
                    int p = 0;
                    for (int j = 0; j < N; ++j)
                        if (!(abc.mask[j] & ~hit[d].mask[j])) pos[p++] = bit(j);
                    auto misses = [&](Word s) {
                        auto it = groups.find(s);
                        if (it == groups.end()) return 0;
                        int missed = 0;
                        for (Pair e : it->second)
                            missed += !(hits(a,e) || hits(b,e) || hits(c,e) || hits(d,e));
                        return missed;
                    };
                    for (int i = 0; i < p; ++i) for (int j = 0; j < i; ++j) {
                        if (misses(pos[i] | pos[j])) continue;
                        for (int k = 0; k < j; ++k) {
                            if (misses(pos[i] | pos[k]) || misses(pos[j] | pos[k])) continue;
                            ++z.triangles;
                            Word s = pos[i] | pos[j] | pos[k];
                            assert(s == (bit(4) | bit(13) | bit(25)));
                            assert(a == 1770 && b == 925 && c == 691 && d == 275);
                            assert(misses(s) == 2);
                        }
                    }
                }
            }
        }
    }
    Counts total;
    for (auto& z : counts) {
        total.distance12 += z.distance12;
        total.triangles += z.triangles;
        for (int i = 0; i <= N; ++i) {
            total.two[i] += z.two[i];
            total.three[i] += z.three[i];
            total.four[i] += z.four[i];
        }
    }
    assert(total.distance12 == 10 && total.triangles == 1);
    assert((total.two == Histogram{2712}));
    assert((total.three == Histogram{17312409,12210,14}));
    assert((total.four == Histogram{33329215229,593098341,7976198,101588,1441,12}));
    for (auto& hist : {total.two, total.three, total.four}) {
        for (Word x : hist) if (x) cout << x << " ";
        cout << endl;
    }
    cout << "Distance 12 " << total.distance12 << ", triangles " << total.triangles << endl;
}

int main() {
    const auto groups = prepare();
    two_columns(groups);
    witness(bit(25), {1045}, 10, 8);
    witness(bit(9) | bit(13), {506,546}, 10, 10);
    witness(bit(0) | bit(9) | bit(17), {536,1025,1664}, 10, 9);
    minimum<1>(groups, 8);
    minimum<2>(groups, 10);
    minimum<3>(groups, 9);
    witness(0, {482,780}, 12, 0);
    witness(bit(4) | bit(13) | bit(25), {275,691,925,1770}, 10, 2);
    witness(0, {9,66}, 11, 0);
    add_columns(groups);
}
