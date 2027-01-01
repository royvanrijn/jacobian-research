/* Binary length 23, distance >= 10, translation kernel dimension >= 4.
   Test whether five cosets can coexist. Also check local changes at length 22.
   g++ -std=c++17 -O3 -march=native -Wall -Wextra check_five_factor_kernel.cpp -o kernel && ./kernel
*/
#ifdef NDEBUG
#error Keep assertions enabled.
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <set>
#include <vector>
using namespace std;

using Word = uint32_t;
using List = vector<Word>;
using Table = array<int, 16>;
constexpr int n = 23, d = 10, r = 4;
constexpr Word limit = 1u << (n-r-1);
int weight(Word x) { return __builtin_popcount(x); }
int tested = 0, triples = 0;
uint64_t total = 0, anchored = 0, edges = 0;
vector<Table> group;
set<Table> seen;

// Enumerate GL(4,2) by specifying basis images successively.
void bases(Table b, int m) {
    if (m == 16) { group.push_back(b); return; }
    for (int p = 1; p < 16; ++p) {
        if (find(b.begin(), b.begin()+m, p) != b.begin()+m) continue;
        for (int j = 0; j < m; ++j) b[m+j] = b[j]^p;
        bases(b, 2*m);
    }
}

void search(const List& cols) {
    ++tested;
    List K, pivot(n), free;
    Word break_mask = 0;
    for (int i = 1; i < n; ++i)
        if (cols[i] == cols[i-1]) break_mask |= 1u << i;
    for (Word u = 0; u < 16; ++u) {
        Word a = 0;
        for (int i = 0; i < n; ++i) a |= (weight(u & cols[i]) & 1u) << i;
        assert(!(weight(a)%2) && (!u || weight(a) >= d));
        K.push_back(a);
        for (int i = 0; i < n; ++i) if ((a >> i) & 1) {
            if (!pivot[i]) { pivot[i] = a; break; }
            a ^= pivot[i];
        }
    }
    for (int i = 0; i < n; ++i) if (!pivot[i]) free.push_back(i);
    assert(free.size() == n-r);
    // Each even coset has one representative zero on the four pivots.
    // The last free position is the parity check on the other 18.
    List rep(limit), good;
    vector<char> ok(limit);
    for (Word i = 1; i < limit; ++i) {
        Word w = rep[i&(i-1)] ^ (1u<<free[__builtin_ctz(i)]) ^ (1u<<free.back());
        rep[i] = w;
        if (all_of(K.begin(), K.end(), [w](Word t){return weight(w^t) >= d;})) {
            good.push_back(i);
            ok[i] = 1;
        }
    }
    total += good.size();
    // Translate one coset to zero. Within each equal-column block, permute
    // bits in the next representative into a run of ones followed by zeros.
    for (Word a : good) {
        bool canonical = false;
        for (Word t : K) {
            Word w = rep[a]^t;
            if (!(w & ~(w<<1) & break_mask)) { canonical = true; break; }
        }
        if (!canonical) continue;
        ++anchored;
        List N;
        for (Word b : good) if (ok[a^b]) N.push_back(b);
        edges += N.size();
        // Five cosets exist precisely when some N contains a triangle.
        for (size_t j = 0; j < N.size(); ++j) {
            List common;
            for (size_t k = j+1; k < N.size(); ++k) if (ok[N[j]^N[k]]) {
                for (Word z : common) if (ok[z^N[k]]) {
                    cerr << "Found five cosets" << endl;
                    abort();
                }
                common.push_back(N[k]);
            }
        }
        if (!N.empty() && !triples++) {
            // Any edge yields a linear code of size 64 by including its sum.
            cout << "Six rows attaining 64 words:";
            for (int i = 1; i < 16; i *= 2) cout << ' ' << K[i];
            cout << ' ' << rep[a] << ' ' << rep[N[0]] << '\n';
        }
    }
}

// For each nonzero message u, prescribe weight 10+2h[u]. Fourier inversion
// gives the multiplicity of each nonzero column. m is the number of zeros.
void enumerate(Table h, int j, int m, int left) {
    if (j < 16) {
        int p = 1;
        while (2*p < j) p *= 2;
        // h[1], h[2], h[4], h[8] are successive maxima outside the span.
        int cap = j == 1 ? (n-d)/2 : h[p];
        if ((16-j)*cap < left) return;
        for (int x = 0; x <= min(left, cap); ++x) {
            h[j] = x;
            enumerate(h, j+1, m, left-x);
        }
        return;
    }
    if (left || seen.count(h)) return;
    List cols(m, 0);
    for (Word i = 1; i < 16; ++i) {
        int f = d;
        for (Word u = 1; u < 16; ++u) f += (weight(i&u)%2 ? 2 : -2)*h[u];
        if (f < 0 || f%8) return;
        cols.insert(cols.end(), f/8, i);
    }
    assert(cols.size() == n);
    for (const auto& b : group) {
        if (h[b[1]] != h[1]) continue;
        Table t = {};
        for (int i = 1; i < 16; ++i) t[i] = h[b[i]];
        seen.insert(t);
    }
    search(cols);
}

// Length 22. Can a larger even code retain at least 54 of these words?
// Each outside word forbids a mask of the original 64. Search cliques with
// at most ten forbidden words in the union. No linearity assumption.
namespace local {
using Mask = uint64_t;
struct Candidate { Word word; Mask forbidden; };
vector<Candidate> outside;
array<array<uint64_t,12>,11> tally;

void visit(const List& choices, Mask removed, unsigned inserted) {
    unsigned used = __builtin_popcountll(removed);
    assert(inserted <= used && used <= 10);
    ++tally[used][inserted];
    for (size_t i = 0; i < choices.size(); ++i) {
        const auto& a = outside[choices[i]];
        Mask next = removed | a.forbidden;
        List tail;
        for (size_t j = i+1; j < choices.size(); ++j) {
            const auto& b = outside[choices[j]];
            if (__builtin_popcountll(next | b.forbidden) <= 10 && weight(a.word ^ b.word) >= 10)
                tail.push_back(choices[j]);
        }
        visit(tail, next, inserted+1);
    }
}

void test(unsigned mode) {
    const Word masks[] = {3982095,4129776,4193280,265198,620646,1174154,
                          41504,163880,133582,2098193,81937};
    array<Word,64> code{};
    for (unsigned i = 0; i < 64; ++i) {
        int a = i&1, b = i>>1&1, c = i>>2&1, x = i>>3&1, y = i>>4&1, z = i>>5&1;
        int terms[] = {a,b,c,x,y,z,x*y,x*z,y*z,(a^b)*(a^c),(c^y^z)*(1^a^b)};
        for (unsigned j = 0; j < 9+mode; ++j) code[i] ^= terms[j]*masks[j];
        assert(weight(code[i])%2 == 0);
        for (unsigned j = 0; j < i; ++j) assert(weight(code[i]^code[j]) >= 10);
    }
    outside.clear();
    List all;
    for (Word w = 0; w < (1u<<22); ++w) {
        if (weight(w)%2 || find(code.begin(),code.end(),w) != code.end()) continue;
        Mask bad = 0;
        for (int j = 0; j < 64; ++j)
            if (weight(w ^ code[j]) < 10) bad |= Mask(1)<<j;
        if (__builtin_popcountll(bad) <= 10) {
            all.push_back(outside.size());
            outside.push_back({w, bad});
        }
    }
    tally = {};
    visit(all, 0, 0);
    uint64_t six = 0;
    for (auto& row : tally) {
        six += row[6];
        for (int j = 7; j <= 10; ++j) assert(!row[j]);
    }
    assert(six > 0);
    cout << "Code " << mode << ", candidates " << all.size() << ", six outsiders "
         << six << ", no gain through ten deletions" << endl;
}
}

int main() {
    bases({}, 1);
    assert(group.size() == 20160);
    for (int m = 0; 8*(n-m) >= 15*d; ++m)
        enumerate({}, 1, m, (8*(n-m)-15*d)/2);
    cout << tested << " kernels, " << total << " admissible nonzero cosets, "
         << anchored << " anchors, " << edges << " neighbors, no five cosets\n";
    assert(triples > 0 && tested == 519);
    for (int mode = 0; mode < 3; ++mode) local::test(mode);
}
