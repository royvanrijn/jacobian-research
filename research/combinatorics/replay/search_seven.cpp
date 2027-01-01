// A finite heuristic for 128 words, length 23, distance ten.
// g++ -O3 -march=native -std=c++17 -Wall -Wextra search_seven.cpp -o search_seven
// This is an existence search, never an infeasibility certificate.
#ifdef NDEBUG
#error Keep assertions enabled.
#endif
#include <algorithm>
#include <array>
#include <vector>
#include <cassert>
#include <climits>
#include <cmath>
#include <cstdint>
#include <iostream>

using namespace std;
using Words = array<uint32_t, 128>;
using Form = array<int, 3>; // (a,b,l) means (a.x)(b.x)+(l.x) over GF(2).
using Map = array<Form, 23>;

uint32_t state;
uint32_t next32() {
    state ^= state << 13;
    state ^= state >> 17;
    return state ^= state << 5;
}
int draw(int n) { return (uint64_t(next32())*n) >> 32; }
int bit(int x) { return __builtin_parity(x); }
int eval(Form p, int x) {
    return (bit(p[0]&x) & bit(p[1]&x)) ^ bit(p[2]&x);
}

void change(Map& f, Words& c, int i, Form p) {
    for (int x=0; x<128; ++x) c[x] ^= (eval(p,x)^eval(f[i],x)) << i;
    f[i] = p;
}

array<int,2> plane() {
    int a = draw(127)+1, b;
    do b = draw(127)+1; while (a==b);
    return {a,b};
}

int cost[24];
int score(const Words& c, int cutoff=INT_MAX) {
    int s = 0;
    for (int i=1; i<128; ++i) {
        for (int j=0; j<i; ++j) s += cost[__builtin_popcount(c[i]^c[j])];
        if (s > cutoff) return s;
    }
    return s;
}

// Every candidate contains zero. Every period must be a word.
bool valid(const Words& c) {
    Words s = c;
    sort(s.begin(),s.end());
    if (unique(s.begin(),s.end()) != s.end()) return false;
    for (int i=1; i<128; ++i) {
        bool period = true;
        for (auto w:c) if (!binary_search(s.begin(),s.end(),w^s[i])) {
            period = false;
            break;
        }
        if (period) return false;
    }
    return true;
}

// Change product basis without changing the Boolean function.
Form basis(Form p) {
    auto& [a,b,l] = p;
    if (a && draw(2)) swap(a,b);
    if (a && draw(2)) { b ^= a; l ^= a; }
    return p;
}
Form normalize(int a, int b, int l) {
    if (a==b) return {0,0,l^a};
    if (!b) return {0,0,l};
    return {a,b,l};
}

// Add the same linear function or product to two outputs. Adding au to
// ab and uv preserves their factorizations. A zero product can use either
// first factor. Equal first factors allow any common change a*h.
bool mutate(Map& f, Words& c,int run) {
    int i=draw(23), j=draw(23);
    if (i==j) return false;
    if (draw(run%2 ? 4 : 100000)) {
        int l = draw(127)+1;
        if (!draw(2)) l = 1 << draw(7);
        auto p=f[i], q=f[j];
        p[2] ^= l; q[2] ^= l;
        if (!p[2] || !q[2]) return false;
        change(f,c,i,p); change(f,c,j,q);
    } else {
        auto [a,b,z] = basis(f[i]);
        auto [u,v,w] = basis(f[j]);
        if (!a && !u) {
            auto h = plane();
            a = h[0]; u = h[1];
        } else if (!a) a = draw(127)+1;
        else if (!u) u = draw(127)+1;
        else if (a==u) {
            int h = draw(127)+1;
            b ^= h; v ^= h;
        }
        if (a!=u) { b ^= u; v ^= a; }
        change(f,c,i,normalize(a,b,z));
        change(f,c,j,normalize(u,v,w));
    }
    return true;
}

// Rank-two outputs are balanced when their linear parts lie outside
// the two-dimensional polar row space. Reject distances below eight.
bool balanced(const Map& f) {
    int nonlinear=0;
    for (auto [a,b,l]:f) {
        if (!l || l==a || l==b || l==(a^b)) return false;
        nonlinear += a!=0;
    }
    return nonlinear>=9;
}

bool eligible(const Map& f,const Words& c) {
    if (!balanced(f)) return false;
    for (int i=1; i<128; ++i)
        for (int j=0; j<i; ++j)
            if (__builtin_popcount(c[i]^c[j])<8) return false;
    return valid(c);
}

// All seven-variable quadratics with zero constant term are indexed by
// 28 coefficients. Use masks of message variables for the monomials.
using Poly = array<uint32_t,128>;
Poly coefficients(const Words& c) {
    auto q = c;
    for (int i=1; i<128; i*=2)
        for (int x=0; x<128; ++x)
            if (i & x) q[x] ^= q[x^i];
    for (int x=0; x<128; ++x)
        if (!x || __builtin_popcount(x)>2) assert(!q[x]);
    return q;
}
int polarRank(const Poly& q, int j) {
    int pivot[7]={}, rank=0;
    for (int a=0; a<7; ++a) {
        int row=0;
        for (int b=0; b<7; ++b)
            if (a!=b) row |= int(q[(1<<a)|(1<<b)]>>j&1)<<b;
        while (row) {
            int k=__builtin_ctz(row);
            if (!pivot[k]) { pivot[k]=row; ++rank; break; }
            row ^= pivot[k];
        }
    }
    return rank;
}
void wide(const Words& seed) {
    Words winner{};
    int best=INT_MAX;
    auto consider = [&](const Words& c, int e) {
        if (e>=best || !valid(c)) return;
        for (int x=1; x<128; ++x)
            for (int y=0; y<x; ++y)
                if (__builtin_popcount(c[x]^c[y])<8) return;
        auto q=coefficients(c);
        for (int i=0; i<23; ++i) if (polarRank(q,i)>2) {
            best=e; winner=c; break;
        }
    };

    // Exact neighborhood of the first winner. Add the same q to two
    // positions. To preserve d>=8, any d=8 pair differing in both positions
    // requires q(x)=q(y). Gaussian elimination gives all available q.
    uint32_t mon[128]={};
    int j=0;
    for (int m=1; m<128; ++m) if (__builtin_popcount(m)<=2) {
        for (int x=0; x<128; ++x)
            if ((m&x)==m) mon[x] |= 1u<<j;
        ++j;
    }
    assert(j==28);
    int floor=INT_MAX, base=score(seed);
    uint64_t checked=0;
    for (int a=1; a<23; ++a) for (int b=0; b<a; ++b) {
        uint32_t mask=(1u<<a)|(1u<<b), rows[28]={}, idx[128]={};
        for (int x=1; x<128; ++x) for (int y=0; y<x; ++y) {
            auto d=seed[x]^seed[y];
            if (__builtin_popcount(d)!=8 || (d&mask)!=mask) continue;
            uint32_t r=mon[x]^mon[y];
            while (r) {
                int i=__builtin_ctz(r);
                if (!rows[i]) { rows[i]=r; break; }
                r ^= rows[i];
            }
        }
        int dim=0;
        for (int h=0; h<28; ++h) if (!rows[h]) {
            uint32_t r=1u<<h;
            for (int i=27; i>=0; --i) if (bit(rows[i]&r)) r |= 1u<<i;
            for (int x=0; x<128; ++x) idx[x] |= bit(mon[x]&r)<<dim;
            ++dim;
        }
        int n=1<<dim;
        checked += n;
        // A separated pair at distance ten differing in both positions
        // becomes a new eight. A separated eight agreeing in both disappears.
        // The Walsh transform gives the signed cut count for every q.
        vector<int> t(n);
        int sum=0;
        for (int x=1; x<128; ++x) for (int y=0; y<x; ++y) {
            auto d=seed[x]^seed[y];
            int w=__builtin_popcount(d);
            if (w==8 && (d&mask)==mask) assert(idx[x]==idx[y]);
            int z=(w==10 && (d&mask)==mask)-(w==8 && (d&mask)==0);
            t[idx[x]^idx[y]] += z;
            sum += z;
        }
        for (int s=1; s<n; s*=2)
            for (int h=0; h<n; h+=2*s) for (int i=h; i<h+s; ++i) {
                int u=t[i], v=t[i+s];
                t[i]=u+v; t[i+s]=u-v;
            }
        for (int l=0; l<n; ++l) {
            int e=base+(sum-t[l])/2;
            floor=min(floor,e);
            if (e>=best) continue;
            auto c=seed;
            for (int x=0; x<128; ++x) if (bit(l&idx[x])) c[x] ^= mask;
            assert(score(c)==e);
            consider(c,e);
        }
    }
    assert(checked==34620298 && floor==568 && best==592);
    cout << "Two-column quadratic changes " << checked << " minimum eights " << floor
         << " wider winner " << best << endl;

    // Unrestricted moves. The two-output monomial toggles span every
    // zero-constant quadratic map of even parity. Also try linear products.
    constexpr int runs=50, steps=50000;
    state=20270101;
    for (int r=0; r<runs; ++r) {
        Words c=seed;
        int current=score(c);
        for (int k=0; k<steps; ++k) {
            int i=draw(23), j=draw(23);
            if (i==j) continue;
            uint32_t mask=(1u<<i)|(1u<<j);
            int a=1<<draw(7), b=1<<draw(7);
            if (draw(2)) { a=1+draw(127); b=1+draw(127); }
            if (draw(2)) b=a;
            auto v=c;
            for (int x=0; x<128; ++x)
                if (bit(x&a) & bit(x&b)) v[x] ^= mask;
            double temp=(r%2?160:28)*pow(.02,double(k)/steps);
            int cutoff=current-int(temp*log((next32()+1.)/4294967296.));
            int next=score(v,cutoff);
            if (next>cutoff) continue;
            c=v; current=next;
            consider(c,current);
        }
    }
    assert(valid(winner) && score(winner)==best);
    auto q=coefficients(winner);
    array<int,24> counts{};
    for (int x=0; x<128; ++x) {
        assert(!bit(winner[x]));
        for (int y=0; y<x; ++y) ++counts[__builtin_popcount(winner[x]^winner[y])];
    }
    cout << "Wider search distances";
    for (int i=0; i<24; ++i) if (counts[i]) cout << " " << i << "=" << counts[i];
    cout << "\nPolar ranks";
    for (int i=0; i<23; ++i) cout << " " << polarRank(q,i);
    cout << "\nMonomial masks";
    for (int i=1; i<128; ++i) if (q[i]) cout << " " << i << "=" << q[i];
    cout << endl;
    assert(best==counts[8]);
}

int main() {
    constexpr int runs=100, steps=50000;
    state = 315;
    for (int d=0; d<10; ++d) cost[d] = d>=8 ? 1 : d>=6 ? 12 : 120;
    Map winner{};
    Words words{};
    int best = INT_MAX;
    for (int run=0; run<runs; ++run) {
        // Five repeated planes and 13 linear coordinates give an even start.
        // The moves can change every coordinate, including the final one.
        Map f{};
        Words c{};
        int sum=0;
        for (int i=0; i<22; i+=2) {
            auto [a,b] = plane();
            if (i>=10) a=b=0;
            for (int j:{i,i+1}) {
                int l;
                do l = draw(127)+1; while (l==a || l==b || l==(a^b));
                change(f,c,j,{a,b,l});
                sum ^= l;
            }
        }
        change(f,c,22,{0,0,sum});
        int current = score(c);
        for (int k=0; k<steps; ++k) {
            auto g=f;
            auto v=c;
            if (!mutate(g,v,run) || !balanced(g)) continue;
            double temp = 160*pow(.02,double(k)/steps);
            int cutoff = current-int(temp*log((next32()+1.)/4294967296.));
            int next = score(v,cutoff);
            if (next>cutoff) continue;
            f=g; c=v; current=next;
            if (next<best && eligible(f,c)) { best=next; winner=f; words=c; }
        }
    }
    // Full verification of the returned witness, independent of lazy scoring.
    assert(eligible(winner,words));
    array<int,24> counts{};
    for (int x=0; x<128; ++x) {
        assert(!bit(words[x]));
        for (int i=0; i<23; ++i) assert(eval(winner[i],x)==int(words[x]>>i&1));
        for (int y=0; y<x; ++y) ++counts[__builtin_popcount(words[x]^words[y])];
    }
    cout << "Cost " << best << "\nDistances";
    for (int i=0; i<24; ++i) if (counts[i]) cout << " " << i << "=" << counts[i];
    cout << "\nMasks";
    for (auto [a,b,l]:winner) cout << " " << a << "," << b << "," << l;
    cout << endl;
    assert(best==counts[8] && counts[8]==616);
    for (int i=0; i<23; ++i) {
        for (int j=0; j<i; ++j) {
            array<int,4> pattern{};
            for (auto v:words) ++pattern[2*((v>>i)&1)+((v>>j)&1)];
            for (auto n:pattern) assert(n==32);
        }
    }
    wide(words);
}
