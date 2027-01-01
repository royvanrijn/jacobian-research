/* Quadratic perturbations f2(x) + w h(x), one fixed mask w.
   Compile with g++ -O3 -march=native -std=c++17 -Wall -Wextra.
*/
#ifdef NDEBUG
#error Keep assertions enabled.
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <set>
#include <map>
#include <vector>

using Mask = uint64_t;
using Word = unsigned;
using List = std::vector<Word>;

Word word(Word i) {
    const Word masks[] = {3982095,4129776,4193280,265198,620646,1174154,
                          41504,163880,133582,2098193,81937};
    Word a = i&1, b = i>>1&1, c = i>>2&1, x = i>>3&1, y = i>>4&1, z = i>>5&1;
    Word terms[] = {a,b,c,x,y,z,x*y,x*z,y*z,(a^b)*(a^c),(c^y^z)*(1^a^b)};
    Word w = 0;
    for (int j = 0; j < 11; ++j) w ^= terms[j]*masks[j];
    return w;
}

int weight(Word v) { return __builtin_popcount(v); }
Mask bit(int i) { return Mask(1)<<i; }
int low(Mask a) { assert(a); return __builtin_ctzll(a); }

// If x and y have distance <9 after exactly one is switched, they must
// be switched together or both left alone. Hence any component of more
// than 48 inputs excludes a nonconstant quadratic switch.
using Graph = std::array<Mask,64>;
bool large_component(const Graph& edges) {
    Mask unseen = ~Mask(0);
    while (unseen) {
        Mask todo = bit(low(unseen));
        unseen ^= todo;
        int n = 1;
        while (todo) {
            Mask fresh = edges[low(todo)] & unseen;
            unseen ^= fresh;
            todo = (todo & (todo-1)) | fresh;
            n += __builtin_popcountll(fresh);
            if (n > 48) return true;
        }
    }
    return false;
}

List clique(const List& V) {
    List best;
    for (std::size_t i = 0; i < V.size(); ++i) {
        List tail;
        for (std::size_t j = i+1; j < V.size(); ++j)
            if (weight(V[i]^V[j]) >= 9) tail.push_back(V[j]);
        List sub = clique(tail);
        sub.push_back(V[i]);
        if (sub.size() > best.size()) best = sub;
    }
    return best;
}


// Equations on 21 coefficients, for the six singletons and fifteen pairs.
// In a row, bit 0 is the right hand side. A solution has bit 0 set to one.
struct System {
    Word rows[22]{};
    int dim = 21;

    bool add(Word a) {
        while (a > 1) {
            int i = 31 - __builtin_clz(a);
            if (!rows[i]) { rows[i] = a; --dim; return true; }
            a ^= rows[i];
        }
        return !a;
    }

    template<class F>
    void enumerate(const F& visit, int i = 1, Word v = 1) const {
        for (; i <= 21; ++i) {
            if (!rows[i]) {
                enumerate(visit, i+1, v);
                v |= 1u<<i;
            } else if (weight(v & rows[i]) % 2) v |= 1u<<i;
        }
        visit(v);
    }
};

Word W[64], z[64];

Mask support(Word v) {
    Mask T = 0;
    for (int i = 0; i < 64; ++i)
        if (weight(v & z[i]) % 2) T |= bit(i);
    return T;
}

int extendible = 0, max_one = 0, max_many = 0;
void check(Word w, Mask T, const List& V) {
    if (V.empty()) return;
    ++extendible;
    max_one = std::max(max_one, int(V.size()));
    if (int(V.size()) <= max_many) return;
    List extra = clique(V);
    int k = extra.size();
    if (k <= max_many) return;
    max_many = k;
    std::cout << "Witness " << w << " " << T << " with " << k << " extensions";
    for (Word z : extra) std::cout << " " << z;
    std::cout << '\n';
    for (int i = 0; i < 64; ++i) extra.push_back(W[i] ^ ((T & bit(i)) ? w : 0));
    for (Word u : extra)
        for (Word v : extra) assert(u == v || weight(u^v) >= 9);
    assert(std::set<Word>(extra.begin(),extra.end()).size() == extra.size());
}

int main() {
    for (int i = 0; i < 64; ++i) {
        W[i] = word(i);
        for (int j = 0; j < i; ++j) assert(weight(W[i]^W[j]) >= 10);
        int k = 1;
        for (int m = 1; m < 64; ++m)
            if (weight(m) <= 2) {
                if ((i&m) == m) z[i] |= 1u<<k;
                ++k;
            }
        assert(k == 22);
    }

    const Word limit = 1u<<22;
    std::vector<Mask> near(limit);
    for (Word v = 0; v < limit; ++v) {
        Mask a = 0;
        for (int i = 0; i < 64; ++i)
            if (weight(v^W[i]) < 9) a |= bit(i);
        assert(a);
        near[v] = a;
    }

    int checked = 0, wide = 0, narrow = 0;
    std::map<Mask,List> groups;
    for (Word w = 1; w < limit; ++w) {
        Graph edges;
        for (int i = 0; i < 64; ++i) edges[i] = near[W[i]^w];
        if (large_component(edges)) continue;
        ++checked;
        System base;
        for (int i = 0; i < 64; ++i)
            for (int j = 0; j < i; ++j)
                if (edges[i] & bit(j)) assert(base.add(z[i]^z[j]));

        // Few switches. Enumerate their supports up to complementation
        // (translating the whole code by w). Handle all equal supports together.
        if (base.dim <= 12) {
            base.enumerate([&](Word v) {
                if (v == 1) return;
                ++narrow;
                Mask T = support(v);
                if (__builtin_popcountll(T) > 32) T = ~T;
                groups[T].push_back(w);
            });
            continue;
        }

        // Many switches. Start instead with a proposed extra word y.
        // Require h=1 on near[y] and h=0 on near[y^w].
        ++wide;
        std::map<Word,List> lists;
        for (Word y = 0; y < limit; ++y) {
            Mask a = near[y], b = near[y^w];
            if ((a & b) || (a & 1)) continue; // h(0) = 0 by translation
            System sys = base;
            bool ok = true;
            for (Mask c = a|b; c && ok; c &= c-1) {
                int i = low(c);
                ok = sys.add(z[i] | Word((a>>i)&1));
            }
            if (ok) sys.enumerate([&](Word v) { lists[v].push_back(y); });
        }
        for (auto& [v,V] : lists) check(w, support(v), V);
    }

    // Group y by the low 16 bits of near[y]. They must be a subset
    // of the low 16 bits of T. This only accelerates the full test below.
    constexpr Word B = 1u<<16;
    struct Entry {Mask a; Word y;};
    std::vector<std::vector<Entry>> buckets(B);
    for (Word y = 0; y < limit; ++y)
        buckets[near[y] & (B-1)].push_back({near[y], y});
    for (auto& [T,ws] : groups) {
        Word sub = T & (B-1);
        List possible;
        for (Word b = sub; ; b = (b-1) & sub) {
            for (auto [a,y] : buckets[b])
                if (!(a & ~T)) possible.push_back(y);
            if (!b) break;
        }
        for (Word w : ws) {
            List V;
            for (Word y : possible)
                if (!(near[y^w] & T)) V.push_back(y);
            check(w,T,V);
        }
    }

    std::cout << checked << " masks, " << wide << " with dimension > 12, "
              << narrow << " switches for lower dimensions, " << groups.size()
              << " grouped supports, " << extendible << " extendible, "
              << max_one << " candidates, largest clique " << max_many << '\n';
    assert(checked == 9599 && wide == 24 && narrow == 44509 && groups.size() == 13722);
    assert(extendible == 564420 && max_one == 60 && max_many == 12);
}
