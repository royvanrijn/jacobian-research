// Ordered interval counts in the shortened six-variable construction.
// C++20 with unsigned __int128. No data input. Optional OpenMP.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <vector>
using namespace std;
using Half=uint32_t;
using Word=uint64_t;
using Wide=unsigned __int128;
using Map=array<uint8_t,64>;
void check(bool ok) {
    if (!ok) { cerr<<"bent block check failed\n"; abort(); }
}
constexpr array<Word,4> representative{0,0x693c5af066ccaa00,0x5a963cf066ccaa00,0x5a963c66f0ccaa00};
constexpr array<Word,4> sizes{1777664,239984640,1343913984,3839754240};
constexpr Word bit(int i) {return Word(1)<<i;}
struct Entry { Half truth,key; };
using Bucket=vector<Entry>;
struct Box { Bucket lo,hi; };
vector<Box> boxes;
uint8_t type[1<<20];

// Coordinate order for cubic coefficients: first the ten triples
// containing variable 5, then the ten triples not containing it.
vector<int> monomials(int size) {
    vector<int> out;
    for (unsigned i=1;i<32;++i) if (popcount(i)==size) out.push_back(i);
    check(out.size()==10);
    return out;
}
void make_types() {
    auto pairs=monomials(2);
    auto triples=monomials(3);
    triples.insert(triples.begin(),10,0);
    for (int i=0;i<10;++i) triples[i]=pairs[i]+32;
    // Each row is a quadratic polynomial, encoded by one bit per pair.
    Word diff[20][6]{};
    for (int i=0;i<20;++i) for (int j=0;j<6;++j)
        if (triples[i]&(1<<j)) diff[i][j]=bit(triples[i]^(1<<j));
    for (unsigned key=0;key<(1u<<20);++key) {
        Word q[6]{},direction[64]{};
        for (unsigned m=key;m;m&=m-1)
            for (int j=0;j<6;++j) q[j]^=diff[countr_zero(m)][j];
        int nulls=1;
        for (unsigned v=1;v<64;++v) {
            direction[v]=direction[v&(v-1)]^q[countr_zero(v)];
            nulls+=direction[v]==0;
        }
        check(has_single_bit(unsigned(nulls)));
        type[key]=nulls==8?1:nulls==2?2:nulls==1?3:0;
        if (type[key]==0 && key) type[key]=4;
    }
}

Half truth_table(int mask) {
    Half x=0;
    for (int u=0;u<32;++u) if ((u&mask)==mask) x|=Half(1)<<u;
    return x;
}
void make_boxes() {
    vector<int> basis=monomials(2), cubic=monomials(3);
    basis.insert(basis.end(),cubic.begin(),cubic.end());
    Half mono[20],linear[32]{};
    for (int j=0;j<20;++j) mono[j]=truth_table(basis[j]);
    for (int i=0;i<32;++i) for (int j=0;j<5;++j)
        if (i&(1<<j)) linear[i]^=truth_table(1<<j);
    // Enumerate the algebraic normal forms on five variables with zero
    // affine part. Adding a linear form translates the Walsh spectrum.
    map<Half,Bucket> buckets;
    Word halves=0;
    for (unsigned k=0;k<(1u<<20);++k) {
        Half f=0;
        for (unsigned v=k;v;v&=v-1) f^=mono[countr_zero(v)];
        Half support=0;
        bool good=true;
        for (int a=0;a<32;++a) {
            int s=32-2*popcount(f^linear[a]);
            if (s==8 || s==-8) support|=Half(1)<<a;
            else if (s!=0) {good=false; break;}
        }
        if (!good) continue;
        check(popcount(support)==16);
        for (int a=0;a<32;++a) {
            Half moved=0;
            for (Half v=support;v;v&=v-1) moved|=Half(1)<<(countr_zero(v)^a);
            auto& dst=buckets[moved];
            Half x=f^linear[a];
            dst.push_back({x,k});
            dst.push_back({~x,k});
            halves+=2;
        }
    }
    check(buckets.size()==36518 && halves==14054656);
    Word count=0;
    for (auto& [s,lo] : buckets) {
        const auto& hi=buckets.at(~s);
        // The two cubic parts agree. In f(u,t)=lo+t*(lo+hi), only
        // the XOR of their quadratic parts contributes new cubics.
        unsigned common=lo.front().key>>10;
        for (auto x : lo) check((x.key>>10)==common);
        for (auto y : hi) check((y.key>>10)==common);
        check(lo.size()<=896 && hi.size()<=896);
        boxes.push_back({lo,hi});
        for (auto& y : boxes.back().hi) y.key&=1023;
        count+=lo.size()*hi.size();
    }
    check(count==5425430528ULL);
}

// p(u) = a + L(u). Choose the columns of L one at a time.
// The required affine correction has its constant and linear terms
// forced by the values at 0 and the basis. Check it on each new coset.
vector<Map> symmetries(Word f) {
    vector<Map> maps;
    Map L{}, correction{};
    for (int a=0;a<64;++a) {
        correction[0]=(f^(f>>a))&1;
        auto fill=[&](auto& self,int n,Word span)->void {
            if (n==64) {
                Map p;
                for (int j=0;j<64;++j) p[j]=a^L[j];
                maps.push_back(p);
                return;
            }
            for (Word v=~span;v;v&=v-1) {
                int col=countr_zero(v);
                int delta=correction[0]^(((f>>(a^col))^(f>>n))&1);
                Word next=span;
                bool ok=true;
                for (int j=0;j<n;++j) {
                    L[n+j]=col^L[j];
                    correction[n+j]=delta^correction[j];
                    if ((((f>>(a^L[n+j]))^(f>>(n+j)))&1)!=correction[n+j]) {
                        ok=false; break;
                    }
                    next|=bit(L[n+j]);
                }
                if (ok) self(self,n*2,next);
            }
        };
        fill(fill,1,1);
    }
    return maps;
}

using Tensor=array<Word,64>;
int cell(int i,int j,int k) {return (i*4+j)*4+k;}
// Factor 6 times the number of admissible marks, before dividing by 128.
// A full group of cyclic rotations contributes once per minimum.
void add(Tensor& t,int i,int j,int k,int h,int l,Word copies) {
    int d=64-h-l;
    if (h>l || h>d || !i || !j) return;
    Word u=copies*(6/(1+(l==h)+(d==h)));
    t[cell(i,j,k)]+=u*d;
    t[cell(j,k,i)]+=u*l;
    t[cell(k,i,j)]+=u*h;
}
struct Orbit { Word delta, size; int kind; };
// Hash only the differences covered so far. Collisions use linear probing.
struct Covered {
    vector<Word> table=vector<Word>(1u<<25);
    size_t used=0;
    bool insert(Word v) {
        check(v && used<table.size()/2);
        size_t i=(v*0x9e3779b97f4a7c15ULL)>>(64-25);
        while (table[i]) {
            if (table[i]==v) return false;
            i=(i+1)&(table.size()-1);
        }
        table[i]=v;
        ++used;
        return true;
    }
};
vector<Orbit> partition(int k,Tensor& zero) {
    Word z=representative[k];
    auto maps=symmetries(z);
    Word order=128*64;
    for (int i=0;i<6;++i) order*=64-bit(i);
    check(sizes[k]*maps.size()==order);
    // Full product traversal. Record the small distances and independently
    // recover total class sizes, the z-class, and all x=z contributions.
    using Hist=array<array<Word,65>,4>;
    vector<Hist> hist(boxes.size());
    vector<vector<pair<Word,int>>> near(boxes.size());
    #pragma omp parallel for schedule(dynamic)
    for (int r=0;r<int(boxes.size());++r) {
        const auto& box=boxes[r];
        auto& row=hist[r];
        for (auto a : box.lo) {
            Half x=a.truth^Half(z);
            int w=popcount(x);
            for (auto b : box.hi) {
                Half y=b.truth^Half(z>>32);
                int j=type[a.key^b.key];
                int h=w+popcount(y);
                check(j<4 && h%2==0);
                ++row[j][h];
                if (h<=20 && h>0) near[r].emplace_back(x|(Word(y)<<32),j);
            }
        }
    }
    Hist total{};
    for (const auto& histo : hist) for (int j=0;j<4;++j)
        for (int h=0;h<=64;h+=2) total[j][h]+=histo[j][h];
    for (int j=0;j<4;++j) {
        Word sum=0;
        for (int l=0;l<=64;l+=2) {
            sum+=total[j][l];
            add(zero,k,j,k,0,l,total[j][l]);
        }
        check(sum==sizes[j] && total[j][0]==Word(k==j));
        // The shell calculation needs the pair distribution before shortening.
        if (j>=k) for (int l=0;l<=64;l+=2)
            cout<<"D "<<k<<" "<<j<<" "<<l<<" "<<total[j][l]<<"\n";
    }
    Covered seen;
    vector<Orbit> result;
    size_t count=0;
    for (const auto& group : near) for (auto [v,j] : group) {
        ++count;
        if (!seen.insert(v)) continue;
        Word n=1;
        for (const auto& m : maps) {
            Word w=0;
            for (Word b=v;b;b&=b-1) w|=bit(m[countr_zero(b)]);
            n+=seen.insert(w);
        }
        check(maps.size()%n==0);
        result.push_back({v,n,j});
    }
    check(count==seen.used);
    cerr<<"class "<<k<<" stabilizer "<<maps.size()<<" near including zero "<<count+1
        <<" nonzero orbits "<<result.size()<<'\n';
    return result;
}

// Keep halves of y that agree with the fixed middle on the support of
// the first difference. Short-circuit whenever one list is empty.
Tensor evaluate(int k,Orbit o) {
    Tensor t{};
    if (!o.kind) return t;
    Word z=representative[k], d=o.delta;
    int h=popcount(d);
    for (const auto& box : boxes) {
        Entry high[896];
        int m=0;
        for (auto y : box.hi) {
            Half q=y.truth^Half(z>>32);
            if (!(q&Half(d>>32))) high[m++]={Half(popcount(q)),y.key};
        }
        if (!m) continue;
        for (auto y : box.lo) {
            Half q=y.truth^Half(z);
            if (q&Half(d)) continue;
            for (int a=0;a<m;++a) {
                int l=popcount(q)+high[a].truth;
                int j=type[y.key^high[a].key];
                add(t,o.kind,j,k,h,l,1);
            }
        }
    }
    return t;
}

int main() {
    make_types();
    make_boxes();
    array<Wide,64> sum{};
    for (int k=1;k<=3;++k) {
        Tensor zero{};
        auto orbits=partition(k,zero);
        vector<Tensor> values(orbits.size());
        #pragma omp parallel for schedule(dynamic)
        for (int i=0;i<int(orbits.size());++i) values[i]=evaluate(k,orbits[i]);
        for (int c=0;c<64;++c) {
            Wide subtotal=zero[c];
            for (size_t s=0;s<orbits.size();++s)
                subtotal+=Wide(values[s][c])*orbits[s].size;
            sum[c]+=subtotal*sizes[k];
        }
    }
    // Return the 27 triple entries in the units of the article.
    constexpr Word divisor=Word(6)*128*23998464;
    for (int i=1;i<=3;++i) for (int j=1;j<=3;++j) for (int k=1;k<=3;++k) {
        Wide v=sum[cell(i,j,k)];
        check(v>0 && v%divisor==0 && (v/divisor)>>64==0);
        check(v==sum[cell(j,i,k)]);
        cout<<i<<" "<<j<<" "<<k<<" "<<Word(v/divisor)<<"\n";
    }
}
