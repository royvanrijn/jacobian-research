// Odd prime symmetries of a binary minimal [n,11] code, n <= 34.
// See the accompanying argument for the reductions and completeness.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <set>
#include <vector>

using namespace std;
using Word = uint64_t;
int wt(Word x) { return __builtin_popcountll(x); }

namespace {
// p-cycle count b, dimension f of fixed code, t fixed coordinates
// after padding. The complementary code has Q binary words.
int p, b, f, t, Q;
Word moving[1024], repeated[2048];
int lower_mark[2048], upper_mark[2048];
bool allowed[2048];
vector<int> masks, representatives;
long long trials, constituents, projections;
int projected[32], mark[32];

// Are the two translated codes intersecting across the moving cycles?
// The masks themselves are nonzero. The tests for mask zero are separate.
int generation, cache[2048][2048];
bool intersects(int s, int u) {
    if (s > u) swap(s, u);
    int &entry = cache[s][u];
    if (abs(entry) != generation) {
        entry = -generation;
        for (int x = 0; x < Q; ++x) {
            Word a = moving[x] ^ repeated[s];
            for (int y = 0; y < Q; ++y)
                if (!(a & (moving[y] ^ repeated[u]))) return false;
        }
        entry = generation;
    }
    return entry > 0;
}

// Lift each fixed row by all t-bit masks, sorting fixed columns.
bool lift(int h) {
    if (h == f) return true;
    if (h >= 5) abort();
    const int H = 1 << h;
    int equal = (1 << (t-1)) - 1;
    for (int i = 1; i < H; i *= 2)
        equal &= ~(mark[i] ^ (mark[i] >> 1));
    for (int a = 0; a < (1 << t); ++a) {
        if (equal & a & ~(a >> 1)) continue;
        bool ok = true;
        for (int i = H; i < 2*H && ok; ++i) {
            mark[i] = mark[i-H] ^ a;
            int s = projected[i], k = wt(mark[i]);
            ok = lower_mark[s] <= k && k <= upper_mark[s];
            for (int j = 1; j <= i && ok; ++j)
                if (!(mark[i] & mark[j])) ok = intersects(s, projected[j]);
        }
        if (ok && lift(h+1)) return true;
    }
    return false;
}

void test_projection() {
    ++projections;
    if (lift(0)) {
        cerr << "Unexcluded extension at order " << p << " with " << b << " cycles\n";
        exit(1);
    }
}

// Greedily choose the least mask outside the span of earlier rows.
void extend(int h) {
    if (h == f) return test_projection();
    if (h >= 5) abort();
    int H = 1 << h;
    for (int a : masks) {
        if (a <= projected[H-1]) continue;
        bool ok = true;
        for (int i = 0; i < H; ++i) {
            int s = a ^ projected[i];
            if (s <= projected[H-1] || !allowed[s]) { ok = false; break; }
            projected[H+i] = s;
        }
        if (ok) extend(h+1);
    }
}

// In dimension five the projection enlarged by the all-ones vector
// is the binary cycle space of K5. Its 64 vectors in increasing order
// are linear in their six-bit indices (checked below).
vector<array<int,64>> cycles;
void prepare_cycles() {
    vector<int> K;
    for (int mask = 0; mask < 1024; ++mask) {
        int boundary = 0, e = 0;
        for (int i = 0; i < 5; ++i)
            for (int j = i+1; j < 5; ++j, ++e)
                if ((mask >> e) & 1) boundary ^= (1<<i) | (1<<j);
        if (!boundary) K.push_back(mask);
    }
    assert(K.size() == 64 && K[63] == 1023);
    for (int i = 0; i < 64; ++i)
        for (int j = 0; j < 64; ++j) assert((K[i] ^ K[j]) == K[i^j]);

    array<int,10> a{0,1,2,3,4,5,6,7,8,9};
    do {
        // Put edge 01 first, orient it using the next incident edge,
        // and order vertices 2,3,4 by their edge to vertex 0.
        if (a[0] || a[1] > min({a[4],a[5],a[6]}) ||
            a[1] > a[2] || a[2] > a[3]) continue;
        array<int,64> row{};
        for (int i = 0; i < 64; ++i)
            for (int j = 0; j < 10; ++j)
                if ((K[i] >> j) & 1) row[i] |= 1 << a[j];
        cycles.push_back(row);
    } while (next_permutation(a.begin(), a.end()));
    assert(cycles.size() == 30240);
}

void cycle_projections() {
    for (const auto &K : cycles) {
        bool ok = true;
        for (int i = 1; i < 32; ++i)
            if (!allowed[K[i]] && !allowed[K[i^63]]) { ok = false; break; }
        if (!ok) continue;
        // Sections of the quotient by K[63] are indexed by linear forms.
        for (int a = 0; a < 32; ++a) {
            ok = true;
            for (int i = 1; i < 32; ++i) {
                projected[i] = K[i] ^ ((wt(a&i) & 1) ? 1023 : 0);
                if (!allowed[projected[i]]) { ok = false; break; }
            }
            if (ok) test_projection();
        }
    }
}

void test_constituent() {
    if (p != 3) {
        for (int x = 1; x < Q; ++x)
            if (wt(moving[x]) < 11 || wt(moving[x]) > 24) return;
        for (int x = 1; x < Q; ++x)
            for (int y = 1; y < x; ++y)
                if (!(moving[x] & moving[y])) return;
    } // For triples the support bound 6 already implies intersection.
    ++constituents;
    ++generation;
    masks.clear();
    fill(allowed, allowed + (1<<b), false);
    for (int s = 1; s < (1<<b)-1; ++s) {
        if (p == 3 && min(wt(s), b-wt(s)) < (11-f)/2) continue;
        int lo = 0, hi = t;
        Word a = repeated[s];
        for (int x : representatives) {
            if (lo > hi) break;
            int w = wt(a ^ moving[x]);
            lo = max(lo, 11-w);
            hi = min(hi, 24-w);
        }
        if (lo > hi) continue;
        // Every nonzero moving word must meet every translate by s.
        bool ok = true;
        for (int x : representatives) {
            if (!x) continue;
            if (!ok) break;
            for (int y = 0; y < Q; ++y)
                if (!(moving[x] & (moving[y]^a))) { ok = false; break; }
        }
        if (ok) {
            masks.push_back(s);
            allowed[s] = true;
            lower_mark[s] = lo;
            upper_mark[s] = hi;
        }
    }
    if (int(masks.size()) < (1<<f)-1) return;
    if (f == 5) cycle_projections();
    else extend(0);
}

// A p-cycle's even words are identified with F_2[X]/Phi_p via
// multiplication by 1+X. Rotation is multiplication by X.
int product[1024][1024], q;
vector<int> reps;
void field() {
    q = 1 << (p-1);
    reps.clear();
    auto times_x = [](int v) { return ((v<<1) ^ ((v<<1) >= q ? 2*q-1 : 0)); };
    for (int i = 1; i < q; ++i) {
        for (int j = 1; j < q; ++j)
            product[i][j] = ((j & 1) ? i : 0) ^ times_x(product[i][j>>1]);
        int v = i, least = i;
        for (int j = 0; j < p; ++j) {
            v = times_x(v);
            least = min(least, v);
        }
        assert(v == i);
        if (i == least) reps.push_back(i);
    }
    assert(int(reps.size())*p == q-1);
}

// p = 5 or 11. In dimension two use columns (1,s), with -1 for (0,1).
int slope[6], factor[6];
void scales(int h) {
    if (h < b) {
        for (int v : reps) { factor[h] = v; scales(h+1); }
        return;
    }
    ++trials;
    for (int x = 0; x < Q; ++x) {
        Word a = 0;
        for (int j = 0; j < b; ++j) {
            int u = slope[j] < 0 ? x/q : (x%q) ^ product[slope[j]][x/q];
            int z = product[u][factor[j]];
            a |= Word(z ^ (z << 1)) << (j*p);
        }
        moving[x] = a;
    }
    test_constituent();
}

void long_cycles() {
    fill(slope, slope+6, 0);
    factor[0] = 1;
    if (p == 11) return scales(1);
    slope[1] = -1;
    slope[2] = 1;
    for (slope[3] = 2; slope[3] < 16; ++slope[3])
        for (slope[4] = slope[3]+1; slope[4] < 16; ++slope[4])
            for (slope[5] = slope[4]+1; slope[5] < 16; ++slope[5]) scales(1);
}

// p = 3. Pack symbols of F4 into two-bit digits, low digit first.
int r, m;
int digit(int v, int j) { return (v >> (2*j)) & 3; }
int support(int v) { return (v | (v>>1)) & 0x555555; }
int weight4(int v) { return wt(support(v)); }
int first(int mask) { assert(mask); return __builtin_ctz(mask)/2; }
int times_two[16384], rows[5], tail[1024];
vector<int> choices;

// Incidences of projective points with hyperplanes, for r <= 4.
uint8_t incidence[256][128], normalized[256][256];
set<Word> seen;
void prepare_projective() {
    int index = 0;
    for (int x = 1; x < Q; ++x) {
        if (digit(x, first(support(x))) != 1) continue;
        for (int v = 0; v < Q; ++v) {
            int dot = 0;
            for (int j = 0; j < r; ++j) dot ^= product[digit(x,j)][digit(v,j)];
            incidence[v][index] = !dot;
        }
        ++index;
    }
    for (int v = 0; v < Q; ++v) {
        fill(incidence[v]+index, incidence[v]+128, 0);
        for (int a = 0; a < Q; ++a) {
            int z = 0;
            for (int j = 0; j < r; ++j)
                z |= product[digit(v,j)][digit(a,j)] << (2*j);
            normalized[a][v] = min({z, times_two[z], z^times_two[z]});
        }
    }
}

// Choose each basis point with maximal incidence score outside the
// previous span. Equal keys below certify monomial equivalence.
bool new_matrix() {
    int col[11]{};
    for (int i = 0; i < r; ++i) col[i] = 1 << (2*i);
    for (int j = 0; j < m; ++j) {
        for (int i = 0; i < r; ++i) col[r+j] |= digit(rows[i],j) << (2*i);
        if (!col[r+j]) return false;
    }
    uint8_t count[128]{};
    for (int i = 0; i < b; ++i)
        for (int h = 0; h < 128; ++h) count[h] += incidence[col[i]][h];
    unsigned value[128], score[11]{};
    for (int h = 0; h < 128; ++h) value[h] = 1u << (5*count[h]);
    for (int i = 0; i < b; ++i) {
        for (int h = 0; h < 128; ++h) score[i] += value[h]*incidence[col[i]][h];
        if (0 < i && i < r && score[i] > score[i-1]) return false;
        int last = (31 - __builtin_clz(col[i])) / 2;
        if (score[i] > score[last]) return false;
    }
    Word least = ~Word(0);
    for (int a = 1; a < Q; a += 4) {
        if (weight4(a) != r) continue;
        array<int,7> entries{};
        for (int j = 0; j < m; ++j) entries[j] = normalized[a][col[r+j]];
        sort(entries.begin(), entries.end());
        Word key = 0;
        for (int c : entries) key = 256*key+c;
        least = min(least, key);
    }
    return seen.insert(least).second;
}

// Extend a systematic [I|A] one row at a time. Enumerate words with
// new coefficient 1, then recover the rest by linearity.
bool add_row(int h, int a) {
    int H = 1 << (2*h);
    for (int j = 0; j < H; ++j) {
        int x = j+H, y = tail[j]^a;
        int u = weight4(x), v = weight4(y);
        if (u+v < 6) return false;
        if (r == 5 && (v-u < -2 || v-u > 4)) return false;
        tail[x] = y;
    }
    for (int j = 0; j < 2*H; ++j) tail[j+2*H] = tail[j]^times_two[a];
    rows[h] = a;
    return true;
}

void triples(int h) {
    if (h == r) {
        ++trials;
        if (r == 5) { cerr << "Unexcluded five-row constituent\n"; exit(1); }
        if (!new_matrix()) return;
        for (int x = 0; x < Q; ++x) {
            int z = x + Q*tail[x];
            Word a = 0;
            for (int j = 0; j < b; ++j) {
                int v = digit(z,j);
                a |= Word(v ^ (v<<1)) << (3*j);
            }
            moving[x] = a;
        }
        return test_constituent();
    }
    int old = 0, same = 0;
    for (int i = 0; i < h; ++i) {
        old |= support(rows[i]);
        same |= support(rows[i] ^ (rows[i] >> 2));
    }
    for (int a : choices) {
        // A newly nonzero column begins with 1. Among the older
        // columns the first nonzero cell in this row also equals 1.
        int common = support(a) & old;
        if (common && digit(a, first(common)) != 1) continue;
        if ((a >> 1) & 0x555555 & ~old) continue;
        bool ok = true;
        for (int j = 0; j < m-1; ++j)
            if (!digit(same,j) && digit(a,j) > digit(a,j+1)) { ok = false; break; }
        if (ok && add_row(h,a)) triples(h+1);
    }
}

void short_cycles() {
    r = (11-f)/2;
    m = b-r;
    choices.clear();
    seen.clear();
    for (int a = 0; a < (1<<(2*m)); ++a) {
        times_two[a] = 0;
        for (int j = 0; j < m; ++j)
            times_two[a] |= product[2][digit(a,j)] << (2*j);
        if (weight4(a) >= 5) choices.push_back(a);
    }
    if (f == 5) prepare_cycles();
    if (r < 5) prepare_projective();
    triples(0);
}

// A witness just beyond the excluded lengths, checked without
// depending on the search routines. Rotate the first eleven triples.
void controls() {
    constexpr Word rows35[] = {
        3681288195, 7362576390, 3674320920, 7348641840, 3233493184,
        6450241920, 3905697280, 6857190400, 25887277055, 18119425592, 16121069511
    };
    set<int> columns;
    for (int j = 0; j < 35; ++j) {
        int c = 0;
        for (int i = 0; i < 11; ++i) c |= ((rows35[i] >> j) & 1) << i;
        columns.insert(c);
    }
    assert(columns.size() == 35 && !columns.count(0));
    set<Word> words{0};
    for (Word row : rows35) {
        assert(!(row >> 35));
        auto old = words;
        for (Word x : old) words.insert(x^row);
    }
    assert(words.size() == 2048);
    int distance = 35, bad = 0, punctured = 0;
    for (Word x : words) {
        Word y = x;
        for (int j = 0; j < 33; j += 3) {
            Word v = (x >> j) & 7;
            y ^= (v ^ ((v<<1) & 7) ^ (v>>2)) << j;
        }
        assert(words.count(y));
        if (!x) continue;
        distance = min(distance, wt(x));
        for (Word z : words) {
            if (z >= x) break;
            if (!z) continue;
            if (!(x & z)) ++bad;
            if (!(x & z & ~(Word(1)<<33))) ++punctured;
        }
    }
    assert(distance == 11 && bad == 0 && punctured == 9);
    cout << "length 35 distance " << distance << " disjoint " << bad
         << " after puncture " << punctured << endl;
}

void run(int prime, int blocks, int fixed) {
    p = prime;
    b = blocks;
    f = fixed;
    t = 34-p*b;
    Q = 1 << (11-f);
    field();
    // Simultaneous rotation acts transitively on nonzero F4 scalars.
    representatives = {0};
    for (int x = 1; x < Q; ++x)
        if (p != 3 || digit(x, first(support(x))) == 1) representatives.push_back(x);
    for (int s = 0; s < (1<<b); ++s) {
        repeated[s] = 0;
        for (int j = 0; j < b; ++j)
            if ((s>>j) & 1) repeated[s] |= ((Word(1)<<p)-1) << (p*j);
    }
    trials = constituents = projections = 0;
    if (p == 3) short_cycles();
    else long_cycles();
    cout << p << " " << b << " " << f << " " << trials << " "
         << constituents << " " << projections << endl;
}
} // namespace

int main() {
    controls();
    cout << "p b f trials constituents projections\n";
    run(11,3,1);
    run(5,6,3);
    run(3,11,1);
    run(3,10,3);
    run(3,10,5);
    run(3,11,3);
}
