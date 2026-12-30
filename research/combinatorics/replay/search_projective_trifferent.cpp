// Point swaps above the proved range. No exhaustion claim.
#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <random>
#include <string_view>
#include <vector>
using namespace std;

// Two bit planes represent coefficients 1 and -1, respectively.
using Word = uint32_t;
Word neg(Word x) { return rotl(x, 16); }
Word add(Word x, Word y) {
    return (x & ~(y | neg(y))) | (y & ~(x | neg(x))) | neg(x & y);
}
Word normalize(Word x) { return min(x, neg(x)); }

int rank_of(Word subset, const vector<Word>& columns) {
    Word basis[9]{};
    int rank = 0;
    for (; subset; subset &= subset-1) {
        Word v = columns[countr_zero(subset)];
        while (v) {
            int i = countr_zero(v | neg(v));
            if (!(v & (1u<<i))) v = neg(v);
            if (!basis[i]) {
                basis[i] = v;
                ++rank;
                break;
            }
            v = add(v, neg(basis[i]));
        }
    }
    return rank;
}

// A pair is on a full line precisely when the two remaining directions
// x+y and x-y are present. A newly inserted column is tested first.
int full_lines(const vector<Word>& cols, int inserted = -1) {
    auto has = [&](Word v) { return find(cols.begin(), cols.end(), normalize(v)) != cols.end(); };
    int pairs = 0;
    for (int i = 0; i < int(cols.size()); ++i) {
        if (inserted >= 0 && i != inserted) continue;
        for (int j = 0; j < int(cols.size()); ++j) {
            if (i == j || (inserted < 0 && j < i)) continue;
            if (has(add(cols[i], cols[j])) && has(add(cols[i], neg(cols[j])))) ++pairs;
        }
    }
    return pairs/(inserted < 0 ? 6 : 3);
}

int main(int argc, char** argv) {
    bool exclude = argc == 2 && string_view(argv[1]) == "--no-lines";
    if (argc != 1 && !exclude) return 2;
    int p[10]{1};
    for (int i = 1; i <= 9; ++i) p[i] = 3*p[i-1];
    for (int k = 7; k <= 9; ++k) {
        vector<Word> pg;
        for (int i = 1; i < p[k]; ++i) {
            Word x = 0;
            for (int j = 0; j < k; ++j) {
                int a = i/p[j]%3;
                if (a) x |= 1u << (j+16*(a-1));
            }
            if (normalize(x) == x) pg.push_back(x);
        }
        for (int m = 2*k; m <= 2*k+3; ++m) {
            mt19937 rng(1000*k+m);
            auto pick = [&](int n) { return int(rng()%n); };
            const int steps = 6000;
            const double target = p[k]*p[k]*pow(5./9, m/2.);
            int best = p[k]*p[k];
            vector<Word> winner;
            for (int restart = 0; restart < 3; ++restart) {
                vector<Word> cols;
                for (int i = 0; i < k; ++i) cols.push_back(1u<<i);
                auto fresh = [&](bool local) {
                    for (;;) {
                        Word x = pg[pick(int(pg.size()))];
                        if (local && pick(3)) {
                            Word y = cols[pick(m)], z = cols[pick(m)];
                            x = normalize(add(y, pick(2) ? z : neg(z)));
                        }
                        if (x && find(cols.begin(), cols.end(), x) == cols.end()) return x;
                    }
                };
                while (int(cols.size()) < m) {
                    cols.push_back(fresh(false));
                    if (exclude && full_lines(cols, int(cols.size())-1)) cols.pop_back();
                }
                auto score = [&]() {
                    int total = 1;
                    for (Word s : pg) {
                        Word zeros = 0;
                        for (int i = 0; i < m; ++i)
                            if ((popcount(s & cols[i])-popcount(neg(s) & cols[i]))%3 == 0)
                                zeros |= 1u << i;
                        total += 2*p[k-rank_of(zeros, cols)];
                    }
                    return total;
                };
                int current = score();
                for (int step = 0; step < steps; ++step) {
                    int i = pick(m);
                    Word old = cols[i];
                    cols[i] = fresh(true);
                    if ((exclude && full_lines(cols, i)) || rank_of((1u<<m)-1, cols) != k) {
                        cols[i] = old;
                        continue;
                    }
                    int trial = score();
                    double heat = .018*target*pow(.007, double(step)/steps);
                    if (trial <= current || rng()/4294967296.0 < exp((current-trial)/heat))
                        current = trial;
                    else cols[i] = old;
                    if (current < best) { best = current; winner = cols; }
                }
            }
            using Wide = __uint128_t;
            Wide a = Wide(best)*best, b = Wide(p[k])*p[k]*p[k]*p[k];
            for (int i = 0; i < m; ++i) { a *= 9; b *= 5; }
            cout << k << ' ' << m << ' ' << best << (a < b ? " gain" : a == b ? " equal" : " above");
            cout << ' ' << full_lines(winner);
            for (Word v : winner) {
                cout << ' ';
                for (int j = 0; j < k; ++j) cout << (((v>>j)&1)+2*((v>>(16+j))&1));
            }
            cout << endl;
        }
    }
}
