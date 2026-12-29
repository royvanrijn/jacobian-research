// Exhaust the even binary [28,10,>=10] codes containing the all-ones word.
// Build with g++ -O3 -std=c++17. All vectors are binary masks.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdlib>
#include <iostream>
#include <vector>
// See THETA_DIMENSION_TEN.md for the two shortenings and coset tests.
// This program does not use a prior classification of optimal codes.
using namespace std;
using List = vector<int>;
int wt(int x) {
    return __builtin_popcount(static_cast<unsigned>(x));
}
constexpr int N = 1 << 16;
List span(const List &basis) {
    List words{0};
    for (int u : basis) {
        int n = words.size();
        for (int i = 0; i < n; ++i)
            words.push_back(words[i] ^ u);
    }
    return words;
}
// The extra weights specify one even [20,4,10] code J.
struct Seed {
    List col, code;
    int high[16]{};
    List lo = List(N, 20), hi = List(N);
    array<List, 5> ok;
    array<List, 5> members;
    int twins = 0;
    // The final four columns are independent. Coset labels have those bits zero.
    int label(int x) const { return x ^ high[x >> 16]; }
    explicit Seed(List extra) {
        List piv, spanp{0};
        for (int a = 1; a < 16; a++) {
            int t = 0;
            for (int u : extra)
                t += wt(a & u) % 2;
            assert(!(t % 2));
            if (t && find(spanp.begin(), spanp.end(), a) == spanp.end()) {
                piv.push_back(a);
                spanp = span(piv);
                t -= 2;
            }
            col.insert(col.end(), t / 2, a);
        }
        assert(col.size() == 16 && piv.size() == 4);
        col.insert(col.end(), piv.begin(), piv.end());
        for (int u = 0; u < 16; u++) {
            int w = 0;
            for (int j = 0; j < 20; j++)
                w |= (wt(u & col[j]) % 2) << j;
            assert(u == 0 || wt(w) == 10 + 2 * count(extra.begin(), extra.end(), u));
            high[w >> 16] = w;
            code.push_back(w);
        }
        for (int i = 0; i < 16; ++i)
            assert((high[i] >> 16) == i);
        for (auto &row : ok)
            row.resize(N);
        for (int i = 0; i < N; i++) {
            for (int w : code) {
                lo[i] = min(lo[i], wt(i ^ w));
                hi[i] = max(hi[i], wt(i ^ w));
            }
            for (int s = 1; s <= 4; s++)
                if ((wt(i) + s) % 2 == 0 && lo[i] + s >= 10 && hi[i] + s <= 18) {
                    ok[s][i] = 1;
                    members[s].push_back(i);
                }
        }
        for (int i = 1; i < 16; ++i)
            if (col[i] == col[i - 1])
                twins |= 1 << i;
    }

    // Within each pair of equal nonpivot columns, the three new bits
    // are lexicographically least at the larger index. Compare x first.
    bool sorted(int x, int y, int z) const {
        int undecided = twins;
        for (int row : {x, y, z}) {
            int differ = undecided & (row ^ (row << 1));
            if (differ & row)
                return false;
            undecided ^= differ;
        }
        return true;
    }
    // A quotient label modulo K has 16 bits modulo J and one head bit.
    // deep[t] means that the entire coset has weight at least eight.
    List deep = List(2 * N), far;
    long long triples = 0, pairs = 0, withpairs = 0;
    void check24(int a, int b, int c, int x, int y, int z) {
        triples++;
        auto head = span({a, b, c}), tail = span({x, y, z});
        // Representatives in the four new coordinates are 0000 and 1000.
        // Only representatives with distance at least eight from K matter.
        far.clear();
        for (int h : {0, 8}) {
            int w[8];
            for (int i = 0; i < 8; i++)
                w[i] = wt(h ^ head[i]);
            for (int v : possible[h != 0]) {
                int m = lo[v] + w[0];
                for (int i = 1; i < 8 && m >= 8; i++)
                    m = min(m, lo[v ^ tail[i]] + w[i]);
                if (m < 8)
                    continue;
                assert(m == 8);
                int t = v + (h ? N : 0);
                far.push_back(t);
                deep[t] = 1;
            }
        }
        assert(head[7] == 7 || head[7] == 15);
        int ones = label((1 << 20) - 1) ^ tail[7] ^ ((15 ^ head[7]) ? N : 0);
        // In the outer four coordinates the only viable projection of D
        // is the even subspace of dimension three. Its weight-two words
        // have tails s,t,s+t and their complements modulo K.
        List both;
        for (int t : far)
            if (deep[t ^ ones])
                both.push_back(t);
        long long old = pairs;
        for (int s : both)
            for (int t : both)
                if (s < t && deep[s ^ t] && deep[s ^ t ^ ones]) {
                    pairs++;
                    // A coset missing the radius-eight balls would have to
                    // pass this test at all four singleton heads.
                    for (int v : far)
                        if (deep[v ^ s] && deep[v ^ t] && deep[v ^ s ^ t ^ ones]) {
                            cerr << "Unexcluded extension\n";
                            exit(1);
                        }
                }
        withpairs += pairs != old;
        for (int v : far)
            deep[v] = 0;
    }
    array<List, 2> possible;
    array<long long, 3> run() {
        array<long long, 3> result{};
        for (int h = 0; h <= 1; h++)
            for (int v = 0; v < N; v++)
                if (lo[v] + h >= 8)
                    possible[h].push_back(v);
        for (int r = 1; r <= 4; r++) {
            // One relation on the last r coordinates.
            int a = r == 4 ? 9 : 1, b = r >= 3 ? 10 : 2, c = r >= 2 ? 12 : 4;
            int first = 0;
            triples = pairs = withpairs = 0;
            for (int x : members[wt(a)])
                if (sorted(x, 0, 0)) {
                    first++;
                    List zs;
                    for (int z : members[wt(c)])
                        if (ok[wt(a ^ c)][x ^ z])
                            zs.push_back(z);
                    for (int y : members[wt(b)])
                        if (ok[wt(a ^ b)][x ^ y] && (a == 1 || x < y) && sorted(x, y, 0))
                            for (int z : zs)
                                if (ok[wt(b ^ c)][y ^ z] && ok[wt(a ^ b ^ c)][x ^ y ^ z] &&
                                    (r < 3 || y < z) && sorted(x, y, z))
                                    check24(a, b, c, x, y, z);
                }
            result[0] += triples;
            result[1] += withpairs;
            result[2] += pairs;
            cout << r << " " << first << " " << triples << " " << withpairs << " " << pairs
                 << endl;
        }
        return result;
    }
};
int main() {
#ifdef NDEBUG
#error Keep assertions enabled.
#endif
    array<long long, 3> total{};
    cout << "relation first triples with_pairs pairs" << endl;
    for (List extra : vector<List>{{1, 1, 1, 2, 3}, {1, 1, 2, 4, 6}, {1, 2, 4, 8, 15}}) {
        Seed J(extra);
        auto counts = J.run();
        for (int i = 0; i < 3; i++)
            total[i] += counts[i];
    }
    assert((total == array<long long, 3>{101667, 11567, 454560}));
    cout << "All surviving length-28 codes have covering radius at most eight." << endl;
}
