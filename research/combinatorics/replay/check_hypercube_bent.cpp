// Emit the short-side counts for HYPERCUBE.md. No stored search input.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <utility>
#include <vector>

#ifdef NDEBUG
#error Enable assertions
#endif

using namespace std;
using Half = uint32_t;
using Word = uint64_t;
using Perm = array<uint8_t, 64>;
using Classes = array<Word, 4>;
constexpr Classes sizes{1777664, 239984640, 1343913984, 3839754240};
constexpr Classes near_sizes{0, 15622869, 15733077, 15617173};
constexpr Classes orbit_counts{0, 97, 279, 523};
constexpr Classes representatives{0, 0x693c5af066ccaa00, 0x5a963cf066ccaa00, 0x5a963c66f0ccaa00};

constexpr Word bit(int i) { return Word{1} << i; }

// Boolean polynomial coefficients indexed by the subsets of six variables.
Word planes[6], degree[7];
uint8_t ranks[1 << 20];
unsigned pack[8][256];

Word coefficients(Word f) {
    for (int j = 0; j < 6; ++j) f ^= (f << bit(j)) & planes[j];
    return f;
}

void prepare_ranks() {
    for (int i = 0; i < 64; ++i) {
        degree[popcount(unsigned(i))] |= bit(i);
        for (int j = 0; j < 6; ++j)
            if (i & bit(j)) planes[j] |= bit(i);
    }
    // Compress the twenty cubic coefficients, one byte at a time.
    vector<int> positions;
    for (int i = 0; i < 64; ++i) {
        if (!(degree[3] & bit(i))) continue;
        for (int b = 0; b < 256; ++b)
            if (b & bit(i % 8)) pack[i / 8][b] |= bit(positions.size());
        positions.push_back(i);
    }
    assert(positions.size() == 20);
    for (unsigned key = 0; key < (1 << 20); ++key) {
        Word c = 0;
        for (int j = 0; j < 20; ++j)
            if (key & bit(j)) c |= bit(positions[j]);
        // Rows are the quadratic parts of the six coordinate differences.
        Word row[6];
        for (int j = 0; j < 6; ++j) row[j] = (c & planes[j]) >> bit(j);
        int rank = 0;
        for (int j = 0; j < 6; ++j) {
            if (!row[j]) continue;
            ++rank;
            Word pivot = row[j] & -row[j];
            for (int k = j + 1; k < 6; ++k)
                if (row[k] & pivot) row[k] ^= row[j];
        }
        ranks[key] = rank == 0 ? 0 : rank == 3 ? 1 : rank == 5 ? 2 : rank == 6 ? 3 : 4;
    }
}

unsigned cubic_key(Word f) {
    Word c = coefficients(f);
    unsigned key = 0;
    for (int j = 0; j < 8; ++j) key |= pack[j][(c >> (8*j)) & 255];
    return key;
}

int group_of(Word f) {
    int t = ranks[cubic_key(f)];
    assert(t < 4);
    return t;
}

// Each ordered pair of buckets gives a Cartesian rectangle of bent words.
using Bucket = vector<Half>;
using Rectangles = vector<pair<Bucket, Bucket>>;

Rectangles generate() {
    vector<array<int, 16>> spectra(65536);
    map<unsigned, vector<unsigned>> by_residue;
    for (unsigned x = 0; x < 65536; ++x) {
        unsigned key = 0;
        bool possible = true;
        for (unsigned i = 0; i < 16; ++i) {
            int s = 0;
            for (unsigned j = 0; j < 16; ++j)
                s += (((x >> j) ^ popcount(i & j)) & 1) ? -1 : 1;
            spectra[x][i] = s;
            if (abs(s) > 8 || s % 4) possible = false;
            if (s % 8) key |= bit(i);
        }
        if (possible) by_residue[key].push_back(x);
    }
    map<Half, Bucket> buckets;
    for (const auto& [key, list] : by_residue) {
        for (auto x : list) for (auto y : list) {
            Half mask = 0;
            int i = 0;
            for (; i < 16; ++i) {
                int s = spectra[x][i], t = spectra[y][i];
                if (abs(s) + abs(t) > 8) break;
                if (s + t) mask |= bit(i);
                if (s - t) mask |= bit(i + 16);
            }
            if (i == 16) {
                assert(popcount(mask) == 16);
                buckets[mask].push_back(x | (y << 16));
            }
        }
    }
    Rectangles out;
    Word halves = 0, words = 0;
    Word high = degree[4] | degree[5] | degree[6];
    for (const auto& [mask, a] : buckets) {
        const auto& b = buckets.at(~mask);
        assert(a.size() <= 896);
        // Linearity of the coefficient transform checks every concatenation.
        Word common = coefficients(a.front()) & high;
        for (Half x : a) assert((coefficients(x) & high) == common);
        for (Half y : b) assert((coefficients(Word(y) << 32) & high) == common);
        halves += a.size();
        words += a.size() * b.size();
        out.emplace_back(a, b);
    }
    assert(out.size() == 36518 && halves == 14054656 && words == 5425430528);
    return out;
}

// Enumerate affine maps p with z(p(i)) xor z(i) affine. At stage j the
// images of 0,...,j-1 span an affine space of size j.
vector<Perm> stabilizer(Word z) {
    vector<Perm> group;
    Perm p{};
    auto extend = [&](auto& self, int j, Word used, Word signs) -> void {
        if (j == 64) {
            group.push_back(p);
            return;
        }
        for (Word free = ~used; free; free &= free - 1) {
            int a = countr_zero(free);
            Word next = used, s = signs;
            bool valid = true;
            for (int i = 0; i < j; ++i) {
                int v = p[i] ^ p[0] ^ a;
                p[j+i] = v;
                next |= bit(v);
                Word sign = ((z >> (j+i)) ^ (z >> v)) & 1;
                s |= sign << (j+i);
                if (((s >> i) ^ s ^ (s >> j) ^ sign) & 1) {
                    valid = false;
                    break;
                }
            }
            if (valid) self(self, 2*j, next, s);
        }
    };
    for (int i = 0; i < 64; ++i) {
        p[0] = i;
        extend(extend, 1, bit(i), (z ^ (z >> i)) & 1);
    }
    return group;
}

using Orbits = vector<pair<Word, Word>>;
Orbits short_sides(const Rectangles& blocks, int k) {
    Word z = representatives[k];
    vector<Word> differences;
    for (const auto& [a, b] : blocks) {
        for (Half x : a) {
            Half left = x ^ Half(z);
            int limit = 20 - popcount(left);
            if (limit < 0) continue;
            for (Half y : b) {
                Half right = y ^ Half(z >> 32);
                if (popcount(right) <= limit)
                    differences.push_back(left | (Word(right) << 32));
            }
        }
    }
    sort(differences.begin(), differences.end());
    assert(differences.size() == near_sizes[k] && differences.front() == 0);
    assert(adjacent_find(differences.begin(), differences.end()) == differences.end());
    assert(group_of(z) == k);
    auto group = stabilizer(z);
    Word order = 64 * 128;
    for (int j = 0; j < 6; ++j) order *= 64 - bit(j);
    assert(sizes[k] * group.size() == order);
    array<bool, 64> image{};
    for (const auto& p : group) image[p[0]] = true;
    assert(all_of(image.begin(), image.end(), [](bool a) { return a; }));
    // Difference zero is counted separately by distance_counts.
    vector<bool> seen(differences.size());
    Orbits out;
    for (size_t i = 1; i < differences.size(); ++i) {
        if (seen[i]) continue;
        Word d = differences[i], count = 0;
        for (const auto& p : group) {
            Word image = 0;
            for (Word v = d; v; v &= v - 1) image |= bit(p[countr_zero(v)]);
            size_t j = lower_bound(differences.begin(), differences.end(), image) - differences.begin();
            assert(j >= i && j < differences.size() && differences[j] == image);
            if (!seen[j]) {
                seen[j] = true;
                ++count;
            }
        }
        assert(seen[i] && count && group.size() % count == 0);
        out.emplace_back(d, count);
    }
    assert(out.size() == orbit_counts[k]);
    cerr << "class " << k << ", stabilizer " << group.size() << ", short sides "
         << differences.size() << ", nonzero orbits " << out.size() << '\n';
    return out;
}

// For fixed middle z, index by endpoint classes and the two distances
// from z in units of two. Entries include the factor 6/(number of minima).
using Counts = Word[4][4][33][33];

void distance_counts(const Rectangles& blocks, int k, Counts& result) {
    Word z = representatives[k];
    using Distances = array<array<Word, 33>, 4>;
    vector<Distances> local(blocks.size());
    #pragma omp parallel for schedule(dynamic)
    for (size_t s = 0; s < blocks.size(); ++s) {
        const auto& [a, b] = blocks[s];
        unsigned key[896];
        int distance[896];
        for (size_t i = 0; i < b.size(); ++i) {
            key[i] = cubic_key(Word(b[i]) << 32);
            distance[i] = popcount(b[i] ^ Half(z >> 32));
        }
        for (Half x : a) {
            unsigned base = cubic_key(x);
            int left = popcount(x ^ Half(z));
            for (size_t i = 0; i < b.size(); ++i) {
                int j = ranks[base ^ key[i]];
                int l = left + distance[i];
                assert(j < 4 && l % 2 == 0);
                ++local[s][j][l/2];
            }
        }
    }
    Classes totals{};
    for (const auto& row : local) for (int j = 0; j < 4; ++j) {
        for (int l = 0; l <= 32; ++l) {
            totals[j] += row[j][l];
            result[k][j][0][l] += row[j][l] * ((l == 0 || l == 32) ? 3 : 6);
        }
    }
    assert(totals == sizes);
    if (k == 1) assert(result[1][1][0][7] == 24576);  // distance 14 occurs
    assert(result[k][k][0][0] == 3 && result[k][k][0][32] == 3);
}

// A zero-slack pair of differences has disjoint supports in both halves.
void count_side(const Rectangles& blocks, Word z, Word d, Word multiplicity, Counts& out) {
    int h = popcount(d), i = group_of(z ^ d);
    assert(h % 2 == 0 && h <= 20);
    if (!i) return;
    for (const auto& [a, b] : blocks) {
        Half left[896];
        int n = 0;
        for (Half y : a)
            if (!((y ^ Half(z)) & Half(d))) left[n++] = y;
        if (!n) continue;
        for (Half y : b) {
            if ((y ^ Half(z >> 32)) & Half(d >> 32)) continue;
            for (int u = 0; u < n; ++u) {
                Word word = left[u] | (Word(y) << 32);
                int l = popcount(word ^ z), third = 64 - h - l;
                if (l < h || third < h) continue;
                int j = group_of(word);
                int ties = 1 + (l == h) + (third == h);
                out[i][j][h/2][l/2] += multiplicity * (6/ties);
            }
        }
    }
}

int main() {
    prepare_ranks();
    const auto blocks = generate();
    for (int k = 1; k <= 3; ++k) {
        const auto orbits = short_sides(blocks, k);
        Counts result{};
        distance_counts(blocks, k, result);
        #pragma omp parallel
        {
            Counts local{};
            #pragma omp for schedule(dynamic)
            for (size_t s = 0; s < orbits.size(); ++s)
                count_side(blocks, representatives[k], orbits[s].first, orbits[s].second, local);
            #pragma omp critical
            {
                for (int i = 1; i <= 3; ++i) for (int j = 1; j <= 3; ++j)
                    for (int h = 1; h <= 10; ++h) for (int l = h; l <= 32; ++l)
                        result[i][j][h][l] += local[i][j][h][l];
            }
        }
        for (int i = 1; i <= 3; ++i) for (int j = 1; j <= 3; ++j)
            for (int h = 0; h <= 10; ++h) for (int l = h; l <= 32; ++l)
                if (auto t = result[i][j][h][l])
                    cout << k << ' ' << sizes[k] << ' ' << i << ' ' << j << ' '
                         << 2*h << ' ' << 2*l << ' ' << t << '\n';
    }
}
