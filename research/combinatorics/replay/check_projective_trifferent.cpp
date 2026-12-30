// Exact projective trifference search. See PROJECTIVE_TRIFFERENT.md.
#include <algorithm>
#include <array>
#include <bitset>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <iterator>
#include <set>
#include <vector>

#ifdef NDEBUG
#error "Run with assertions enabled"
#endif

using namespace std;
using Wide = __uint128_t;
using Points = vector<int>;
constexpr int power[] = {1, 3, 9, 27, 81, 243, 729};
int add3[243][243], inner[243][243], norm3[243];
bitset<243> orth[243];
Points pg[6];

void initialize() {
    for (int x = 0; x < 243; ++x) {
        for (int y = 0; y < 243; ++y) {
            for (int p = 1; p < 243; p *= 3) {
                add3[x][y] += p * ((x/p + y/p) % 3);
                inner[x][y] += (x/p % 3) * (y/p % 3);
            }
            inner[x][y] %= 3;
            orth[x][y] = !inner[x][y];
        }
        norm3[x] = min(x, add3[x][x]);
        if (x && norm3[x] == x)
            for (int d = 1; d <= 5; ++d)
                if (x < power[d]) pg[d].push_back(x);
    }
}

// For the initial section d <= 4. A key is the least sorted image
// over signed bases chosen in order of hyperplane incidence signatures.
Points representative(int d, const Points& a) {
    Wide sig[81] = {};
    for (int s : pg[d]) {
        int j = 0;
        for (int x : a) j += !inner[s][x];
        for (int x : a) if (!inner[s][x]) sig[x] += Wide(1) << (6*j);
    }
    int column[81] = {}, inverse[81] = {};
    Points best;
    auto visit = [&](auto& self, int size) -> void {
        if (size >= power[d]) {
            Points v;
            for (int x : a) v.push_back(norm3[inverse[x]]);
            sort(v.begin(), v.end());
            if (best.empty() || v < best) best = v;
            return;
        }
        Wide least = ~Wide(0);
        for (int x : a) if (!inverse[x]) least = min(least, sig[x]);
        for (int x : a) if (!inverse[x] && sig[x] == least) {
            for (int y : {x, add3[x][x]}) {
                for (int i = size; i < 3*size; ++i) {
                    column[i] = add3[column[i-size]][y];
                    inverse[column[i]] = i;
                }
                self(self, 3*size);
                for (int i = size; i < 3*size; ++i) inverse[column[i]] = 0;
            }
        }
    };
    visit(visit, 1);
    assert(!best.empty());
    return best;
}

// All affine extensions up to translation. Return the actual columns
// with leading digit 1, using the supplied columns at infinity.
template<class Callback>
void extend(int d, const Points& a, int r, Callback check) {
    Points b = a;
    b.push_back(power[d]);
    auto visit = [&](auto& self, int start, int left) -> void {
        if (!left) {
            check(b);
            return;
        }
        for (int x = start; x <= power[d]-left; ++x) {
            b.push_back(power[d]+x);
            self(self, x+1, left-1);
            b.pop_back();
        }
    };
    visit(visit, 1, r-1);
}

int pairs(int r) { return r*(r-1)/2; }
using Shape = array<int, 3>;
using Price = array<int, 7>;
const Price prices[] = {
    {279,87,63,63,51,27,0}, {104,28,24,44,32,20,0}, {48,20,16,36,20,12,0},
    {72,36,24,36,24,12,0}, {40,4,8,28,16,12,0}
};
int minimum_sum[5];

int type(Shape v) {
    // Sorted triples 006, 015, 024, 033, 114, 123, 222.
    return v[0] == 0 ? v[1] : v[0] == 1 ? 3+v[1] : 6;
}

// Six affine points in dimension five. Put an affine basis at
// 0,e_1,...,e_t, then take all choices for the remaining points.
void price_six() {
    fill_n(minimum_sum, 5, 1000000);
    for (int t = 1; t <= 5; ++t) {
        Points x{0};
        for (int i = 0; i < t; ++i) x.push_back(power[i]);
        auto visit = [&](auto& self, int start) -> void {
            if (x.size() == 6) {
                int counts[7] = {};
                for (int s : pg[5]) {
                    Shape bin{};
                    for (int p : x) ++bin[inner[s][p]];
                    sort(bin.begin(), bin.end());
                    ++counts[type(bin)];
                }
                for (int j = 0; j < 5; ++j) {
                    int total = 0;
                    for (int i = 0; i < 7; ++i) total += counts[i]*prices[j][i];
                    minimum_sum[j] = min(minimum_sum[j], total);
                }
                return;
            }
            for (int p = start; p < power[t]; ++p) if (find(x.begin(), x.end(), p) == x.end()) {
                x.push_back(p);
                self(self, p+1);
                x.pop_back();
            }
        };
        visit(visit, 1);
    }
    cout << "Six-point minima";
    for (int v : minimum_sum) cout << ' ' << v;
    cout << '\n';
}

// A row stores the weight and the dimension of the annihilator of
// the zero columns, for one projective functional on the section.
struct Row { int w, t; };
using Profile = vector<Row>;
Profile profile(int d, const Points& a) {
    Profile rows;
    bitset<243> all;
    for (int i = 0; i < power[d]; ++i) all.set(i);
    for (int s : pg[d]) {
        auto kernel = all;
        int w = 0;
        for (int x : a) {
            if (inner[s][x]) ++w;
            else kernel &= orth[x];
        }
        int n = int(kernel.count()), t = 0;
        while (power[t] < n) ++t;
        assert(power[t] == n && t >= 1);
        rows.push_back({w, t});
    }
    return rows;
}

// A table gives a constant plus the sum of its entries over the profile.
// Evaluate it one dimension earlier by minimizing each three-way split.
struct Bound {
    int base = 7; // zero and the two nonzero multiples defining the section
    int cost[19][7] = {};
    int eval(const Profile& rows) const {
        int value = base;
        for (auto [w,t] : rows) value += cost[w][t];
        return value;
    }
};

Bound lift(int d, int h, int r, int f, const Bound* next = nullptr) {
    Bound b;
    if (next) b.base = next->base + next->cost[r][1];
    // Negative indices select one of the computed six-point prices.
    b.base += f < 0 ? minimum_sum[-1-f] : f*pairs(r)*(power[d-1]-1)/2;
    for (int w = 1; w <= h; ++w) for (int t = 1; t <= d; ++t) {
        int best = 1000000;
        for (int i = 0; 3*i <= r; ++i) for (int j = i; 2*j <= r-i; ++j) {
            Shape v{i, j, r-i-j};
            if (v[2] > w) continue;
            int value = f < 0 ? -prices[-1-f][type(v)] : -f*(pairs(i)+pairs(j)+pairs(v[2]));
            for (int a : v) {
                int u = max(1, t+1-a);
                value += next ? next->cost[w+r-a][u] : 2*power[u];
            }
            best = min(best, value);
        }
        b.cost[w][t] = best;
    }
    return b;
}

int goal(int k, int m) {
    // Smallest integer at least 9^k beta^m.
    Wide a = Wide(power[k])*power[k]*power[k]*power[k], b = 1;
    for (int i = 0; i < m; ++i) { a *= 5; b *= 9; }
    int t = 0;
    for (int step = 1 << 20; step; step /= 2)
        if (Wide(t+step)*(t+step)*b < a) t += step;
    return t+1;
}

vector<int> choices(int d, int r) {
    vector<int> f = {0,2,4,6,8,10,12,16,18,20,24,28,30,32,36,40,44,48,54,60,
                     64,72,80,96,108,120,128,140,160,192,216,240,288,324,432,648};
    if (r == 6 && d == 5) for (int j = 1; j <= 5; ++j) f.push_back(-j);
    return f;
}

// Last resort: count every surviving pair on the section and all nine lifts.
int exact(int d, const Points& b, int h) {
    int total = 0;
    for (int s = 0; s < power[d]; ++s) for (int x = 0; x < power[d]; ++x) {
        bool ok = true;
        for (int i = 0; i < h; ++i)
            if (!inner[s][b[i]] && inner[x][b[i]]) { ok = false; break; }
        if (!ok) continue;
        for (int u = 0; u < 3; ++u) for (int v = 0; v < 3; ++v) {
            bool good = true;
            for (int i = h; i < int(b.size()); ++i) {
                int p = b[i]-power[d];
                if ((inner[s][p]+u)%3 == 0 && (inner[x][p]+v)%3 != 0) good = false;
            }
            total += good;
        }
    }
    return total;
}

long long expanded, tested, tight;

void finish(int d, const Points& a, const Profile& rows, int r,
            const vector<Bound>& bounds, int target) {
    for (auto [w,t] : rows) if (r > 3*w) return;
    for (const auto& b : bounds) if (b.eval(rows) >= target) return;
    assert(r == 3);
    extend(d, a, r, [&](const Points& x) {
        ++tested;
        int n = exact(d, x, int(a.size()));
        assert(n >= target);
        if (n == target) {
            assert(d == 5 && x.size() == 12 && n == 15625);
            ++tight;
        }
    });
}

void search(int d, int h, const set<Points>& level, int k, int limit) {
    vector<Profile> profiles;
    for (const auto& a : level) profiles.push_back(profile(d, a));
    int first = k == d+1 ? 0 : 1;
    int last = first ? limit-h-3 : 0;
    for (int u = first; u <= last; ++u) {
        for (int r = 3; h+u+r <= limit; ++r) {
            if (u && r > 3*u) continue;
            int target = goal(k, h+u+r);
            vector<Bound> bounds;
            for (int f : choices(k-1, r)) bounds.push_back(lift(k-1, h+u, r, f));
            vector<int> left;
            int index = 0;
            for (const auto& a : level) {
                const auto& rows = profiles[index];
                if (!u) finish(d, a, rows, r, bounds, target);
                else left.push_back(index);
                ++index;
            }
            if (!u) continue;
            // Minimize twice to avoid generating the intermediate rank-five section.
            for (const auto& b : bounds) {
                if (left.empty()) break;
                for (int g : choices(d, u)) {
                    Bound earlier = lift(d, h, u, g, &b);
                    erase_if(left, [&](int i) { return earlier.eval(profiles[i]) >= target; });
                    if (left.empty()) break;
                }
            }
            assert(left.empty() || u <= 4);
            for (int i : left) {
                const auto& a = *next(level.begin(), i);
                extend(d, a, u, [&](const Points& x) {
                    ++expanded;
                    auto rows = profile(d+1, x);
                    for (auto [w,t] : rows) if (w < u) return;
                    finish(d+1, x, rows, r, bounds, target);
                });
            }
        }
    }
}

int main() {
    initialize();
    price_six();
    assert(exact(1, {1,3,4,5}, 1) == 25 && goal(2, 4) == 25);
    assert(exact(1, {1,3,4}, 1) == 37);
    for (int k = 2; k <= 6; ++k) {
        int d = min(4, k-1);
        int limit = 0;
        while (goal(k, limit+1) > 3*power[k]-2) ++limit;
        int last = limit-3-(k-1-d);
        Points basis;
        for (int i = 0; i < d; ++i) basis.push_back(power[i]);
        set<Points> level{basis};
        expanded = tested = tight = 0;
        cout << "rank " << k << " through " << limit << " sections";
        for (int h = d; h <= last; ++h) {
            cout << ' ' << level.size() << flush;
            search(d, h, level, k, limit);
            if (h == last) break;
            set<Points> children;
            for (const auto& a : level) for (int x : pg[d]) {
                if (find(a.begin(), a.end(), x) != a.end()) continue;
                Points b = a;
                b.push_back(x);
                children.insert(representative(d, b));
            }
            level.swap(children);
        }
        cout << " expanded " << expanded << " tested " << tested
             << " at threshold " << tight << '\n';
    }
}
