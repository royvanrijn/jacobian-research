// Finite steps of BINARY_22_UPPER.md. C++17, no external libraries or inputs.
#ifdef NDEBUG
#error Keep assertions enabled.
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <utility>
#include <vector>

using namespace std;
using List = vector<int>;
int weight(int x) { return __builtin_popcount(x); }

// Column j records the six-sets containing point j. Type 0 has one unused
// point, type 1 misses the first pair, type 2 has one triple point.
List incidence(int b, int type) {
    List col;
    if (type == 2) col.push_back(7);
    for (int i = 1; i < b; ++i) for (int j = 0; j < i; ++j) {
        if ((type == 1 && i == 1) || (type == 2 && i < 3)) continue;
        col.push_back((1 << i) | (1 << j));
    }
    for (int i = 0; i < b; ++i) {
        int n = 0;
        for (int c : col) n += (c >> i) & 1;
        assert(n <= 6);
        col.insert(col.end(), 6-n, 1 << i);
    }
    assert(col.size() == (type == 0 ? 21 : 22));
    col.resize(22);
    return col;
}

List candidates(int b, const List& col) {
    List blocks(b), words;
    for (int j = 0; j < 22; ++j) for (int i = 0; i < b; ++i)
        if ((col[j] >> i) & 1) blocks[i] |= 1 << j;
    for (int x = 0; x < (1 << 22); ++x) if (weight(x) == 8) {
        bool ok = true;
        for (int block : blocks) {
            int s = weight(x & block);
            if (s > 2 || (b == 6 && s != 2)) { ok = false; break; }
        }
        if (ok) words.push_back(x);
    }
    return words;
}

// Generate some point permutations preserving the family of six-sets.
// Completeness of this symmetry group is unnecessary.
vector<List> symmetries(int b, const List& col, const List& words) {
    vector<List> moves;
    auto add = [&](List p) {
        List q;
        for (int x : words) {
            int y = 0;
            for (int j = 0; j < 22; ++j) if ((x >> j) & 1) y |= 1 << p[j];
            auto it = lower_bound(words.begin(), words.end(), y);
            assert(it != words.end() && *it == y);
            q.push_back(it - words.begin());
        }
        moves.push_back(q);
    };
    List id(22);
    iota(id.begin(), id.end(), 0);
    for (int i = 0; i < 22; ++i) for (int j = 0; j < i; ++j)
        if (col[i] == col[j]) {
            List p = id;
            swap(p[i], p[j]);
            add(p);
        }
    for (int i = 0; i < b; ++i) for (int j = 0; j < i; ++j) {
        List p;
        map<int,List> dest;
        for (int h = 0; h < 22; ++h) dest[col[h]].push_back(h);
        for (int c : col) {
            if (((c >> i) ^ (c >> j)) & 1) c ^= (1 << i) | (1 << j);
            if (dest[c].empty()) break;
            p.push_back(dest[c].back());
            dest[c].pop_back();
        }
        if (p.size() == 22) add(p);
    }
    return moves;
}

constexpr int N = 820;
int8_t edge[N][N];  // -1 unavailable, 1 distance 12, 0 otherwise
struct Candidate { int id; unsigned hits; };
Candidate choices[18][N];
uint64_t nodes;

// b = 6. Look for 3n - J > 30 with all distance-12 degrees at most two.
// hits marks earlier distance-12 neighbours. once and twice are masks of
// the selected vertices of degree at least one and two, respectively.
void six(int n, int score, int len, unsigned once, unsigned twice) {
    ++nodes;
    assert(score <= 30 && n <= 15); // J <= n, so 3n-J >= 2n.
    auto c = choices[n], d = choices[n+1];
    for (int i = 0; i < len && score + 3*(len-i) > 30; ++i) {
        auto [x, hit] = c[i];
        int p = weight(hit);
        unsigned two = twice | (once & hit) | (unsigned(p == 2) << n);
        unsigned one = once | hit | (unsigned(p > 0) << n);
        int next = score + 3 - p, upper = next, count = 0;
        for (int j = i+1; j < len; ++j) {
            auto [y, f] = c[j];
            int e = edge[x][y];
            if (e < 0 || (f & two)) continue;
            if (e) {
                if (p == 2 || weight(f) == 2) continue;
                f |= 1u << n;
            }
            d[count++] = {y, f};
            upper += 3 - weight(f);
        }
        if (upper > 30) six(n+1, next, count, one, two);
    }
}

// b = 7. Check size and number J of distance-12 pairs directly.
void seven(int n, int J, int len) {
    ++nodes;
    assert(n < 10 && (n != 9 || J >= 9) && (n != 8 || J >= 2));
    auto c = choices[n], d = choices[n+1];
    for (int i = 0; i < len && n+len-i >= 8; ++i) {
        int x = c[i].id, count = 0;
        for (int j = i+1; j < len; ++j) {
            int y = c[j].id, e = edge[x][y];
            if (e >= 0) d[count++] = {y, c[j].hits + unsigned(e)};
        }
        seven(n+1, J + c[i].hits, count);
    }
}

void local(int b, int type) {
    auto col = incidence(b, type), words = candidates(b, col);
    auto moves = symmetries(b, col, words);
    int m = words.size(), anchors = 0;
    assert(m > 0 && m <= N);
    for (int i = 0; i < m; ++i) for (int j = 0; j < m; ++j) {
        int t = weight(words[i] & words[j]);
        edge[i][j] = t > 3 ? -1 : int(t == 2);
    }
    nodes = 0;
    // Visit one anchor per pair orbit. A violating family hits a first
    // orbit, so after moving its pair to the anchor no earlier orbit occurs.
    for (int i = 0; i < m; ++i) for (int j = i+1; j < m; ++j) {
        int e = edge[i][j];
        if (e < 0) continue;
        ++anchors;
        int len = 0;
        for (int h = 0; h < m; ++h) {
            int x = edge[i][h], y = edge[j][h];
            if (x >= 0 && y >= 0)
                choices[2][len++] = {h, unsigned(b == 6 ? x+2*y : x+y)};
        }
        if (b == 6) six(2, 6-e, len, e ? 3 : 0, 0);
        else seven(2, e, len);
        vector<pair<int,int>> pending;
        auto erase = [&](int x, int y) {
            if (edge[x][y] < 0) return;
            assert(edge[x][y] == e);
            edge[x][y] = edge[y][x] = -1;
            pending.emplace_back(x,y);
        };
        erase(i,j);
        while (!pending.empty()) {
            auto [x,y] = pending.back();
            pending.pop_back();
            for (const auto& p : moves) erase(p[x],p[y]);
        }
    }
    cout << b << " type " << type << ": " << m << " candidates, "
         << anchors << " anchors, " << nodes << " nodes" << endl;
}

// Check both row inequalities with denominators cleared by 22 * 8^2.
using Int = int64_t;
Int square(Int x) { return x*x; }
void profiles(int v, int slope, int linear, int quadratic, int loss) {
    int count = 0;
    Int least = INT64_MAX;
    for (int b = 0; b <= 7; ++b) for (int g : {0,4,5,6}) {
        if ((g >= 5 && b) || (g == 4 && b > 4)) continue;
        for (int a = 0; a+b+(g != 0) <= 81; ++a) {
            if ((b == 7 && a > 9) || (g == 6 && a)) continue;
            for (int t = 0; t+a+b+(g != 0) <= 81; ++t) {
                ++count;
                Int r = 46-t-2*a-3*b-g, z = 16*(2*a+6*b+g*(g-1))-996;
                int R = b == 6 ? max(0,3*a-30) : 0;
                if (b == 7) R = a == 9 ? 9 : a == 8 ? 2 : 0;
                Int X = 0, Y = 0, W = 0;
                auto layer = [&](int size, int e, Int scaled) {
                    Y += size*scaled;
                    X += size*(4*e-2)*scaled;
                    W += size*square(scaled);
                };
                layer(t, 1, v);
                layer(b, 3, 8*v);
                layer(g == 4, 4, 8*22);
                layer(g == 5, 5, 8*18);
                Int L = square(8*z+X) + 22*(-20*W-2*square(Y)
                        +16*((16*r-408)*Y+42*X+8*16*v*R));
                Int rhs = 22*64*(slope*z+linear*r-quadratic*square(r)-loss);
                assert(L >= rhs);
                least = min(least,L-rhs);
            }
        }
    }
    cout << "v=" << v << ": " << count << " profiles, minimum scaled slack "
         << least << endl;
}

int main() {
    // Also check the last comparison directly on every integer E.
    for (Int E = 880; E <= 6232; ++E) {
        bool low = E <= 1900;
        Int margin = 4*(low ? 2850 : 3500) - 82*(low ? 90 : 80);
        assert(margin > 0 && square(margin) >= E*square(low ? 90 : 80));
        Int excess = (low ? 58 : 102)*E - 82*(low ? 260 : 1300);
        assert(excess > 0 && square(excess) > E*E*E);
    }
    profiles(8,140,2850,90,260);
    profiles(9,184,3500,80,1300);
    for (int b : {7,6}) for (int k = 0; k < 3; ++k) local(b,k);
}
