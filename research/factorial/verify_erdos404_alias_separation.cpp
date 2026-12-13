// Fixed-boundary Fourier test for p=257. Check the two disjoint alphabets,
// the three transfer constants, and every four-layer window at depth 17.
// Assertions are part of the proof.
#ifdef NDEBUG
#error Enable assertions for this replay.
#endif
// g++ -std=c++17 -O3 -march=native -fopenmp verify_erdos404_alias_separation.cpp
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace {
using U = uint64_t;
using Wide = __uint128_t;
constexpr int p = 257, layers = 249, block = 4;
constexpr int bits = 13, grid = 1 << bits, scale = 1 << 16;
constexpr int limit = 146*scale;
constexpr std::array<int,9> anchors{4,9,43,115,143,165,199,211,234};
constexpr std::array<int,10> digits{0,14,60,64,71,186,208,220,237,246};
constexpr int sites = p - anchors.size() - digits.size();
using Phase = std::array<uint32_t,sites>;
using Counts = std::array<U,block>;
std::array<bool,p> omit{};
std::array<uint32_t,grid/2> loss{};
constexpr U power(int n) { return n ? p*power(n-1) : 1; }

template<size_t n>
void reserve(const std::array<int,n> &list) {
    std::array<bool,p> seen{};
    seen[0]=true;
    for (int j : list) {
        assert(!omit[j]);
        omit[j]=true;
        int a=1;
        for(int i=1;i<=j;++i) a=a*i%p;
        auto old=seen;
        for(int i=0;i<p;++i) if(old[i]) seen[(i+a)%p]=true;
    }
    assert(std::count(seen.begin(),seen.end(),true)==p);
}

constexpr U unit = U(1) << 56;

// Fixed precision upper bounds for the positive Fourier majorants.
void transfer(int j) {
    constexpr int m=8;
    constexpr U expected[] = {0, 280393964727600, 1150596348537, 183257600882};
    const int size=power(j);
    std::vector<U> walk(size), next(size);
    std::vector<unsigned char> covered(size);
    walk[0]=unit;
    int w=1;
    const int first = j==2 ? 20 : 29;
    const int skip = j==2 ? 40 : 57;
    for(int s=0;s<p;++s) {
        if(s) w=int(int64_t(w)*(s-p+size)%size);
        if(j==1 && omit[s]) continue;
        if(j!=1 && s<skip) {
            if(s==0 || s==first) {
                std::fill(covered.begin(),covered.end(),0);
                covered[0]=1;
            }
            for(int i=0;i<size;++i) {
                const int b=i>=w ? i-w : i-w+size;
                next[i]=covered[i] || covered[b];
            }
            std::copy(next.begin(),next.end(),covered.begin());
            if(s+1==first || s+1==skip)
                assert(std::count(covered.begin(),covered.end(),1)==size);
            continue;
        }
        // |cos(pi x)|^(2/m) <= 1 - sin^2(pi x)/m.
        // Transition weights (1,4m-2,1)/(4m).
        for(int i=0;i<size;++i) {
            const int a=i>=w ? i-w : i-w+size;
            const int b=i+w>=size ? i+w-size : i+w;
            next[i]=((4*m-2)*walk[i]+walk[a]+walk[b]+4*m-1)/(4*m);
        }
        walk.swap(next);
    }
    assert(walk[0]==expected[j]);
    std::printf("depth %d, m %d, return at most %llu / 2^56\n",j,m,
                (unsigned long long)walk[0]);
}

void penalties() {
    // At distance x to the nearest integer, -2 log cos(pi x/2)
    // is at least 2.467 x^2 + 1.014 x^4 + 0.667 x^6.
    for(int i=1;i<grid/2;++i) {
        Wide z=Wide(i-1)*(i-1), g=Wide(grid)*grid;
        loss[i]=scale*z*(2467*g*g+1014*z*g+667*z*z)/(1000*g*g*g);
    }
}

struct Window {
    // Index l is always counted from the right, modulo p^(l+1).
    Phase increment[block][block][p];
    Counts live{};
    explicit Window(int end) {
        const int start=(end+1-block-p)*p; // At N=0, in actual index units.
        const U mod=power(block);
        U w=1;
        for(int l=block-1;l>=0;--l) {
            const U divisor=power(block-1-l);
            int s=0;
            for(int j=0;j<p;++j) {
                const int i=(block-1-l)*p+j;
                if(i) w=Wide(w)*(mod-U(-start-i))%mod;
                assert(w%divisor==0 && w/divisor%p!=0);
                if(omit[j]) continue;
                for(int t=0;t<=l;++t) {
                    const U m=power(l+1-t);
                    for(U d=0;d<p;++d) {
                        U a=(w/divisor%m)*d%m;
                        increment[l][t][d][s]=(Wide(a)<<32)/m;
                    }
                }
                ++s;
            }
            assert(s==sites);
        }
    }

    template<int l>
    void extend(const std::array<int,block> &prefix, int cost) {
        Phase fixed{};
        for(int t=0;t<l;++t) {
            const auto &inc=increment[l][t][prefix[t]];
            for(int s=0;s<sites;++s) fixed[s]+=inc[s];
        }
        // Opposite frequencies have the same exact loss.
        for(int d=(l==0);d<(l==0 ? (p+1)/2 : p);++d) {
            const auto &inc=increment[l][l][d];
            int sum=cost;
            #pragma omp simd reduction(+:sum)
            for(int s=0;s<sites;++s) {
                const uint32_t x=fixed[s]+inc[s];
                sum+=loss[std::min(x,~x)>>(32-bits)];
            }
            if(sum>=limit) continue;
            ++live[l];
            if constexpr(l+1<block) {
                auto next=prefix;
                next[l]=d;
                extend<l+1>(next,sum);
            }
        }
    }
};
}

int main() {
    reserve(anchors);
    reserve(digits);
    for(int j=1;j<=3;++j) transfer(j);
    penalties();
    constexpr int last=layers-1;
    std::array<Counts,layers> counts{};
    #pragma omp parallel for schedule(dynamic)
    for(int k=block-1;k<=last;++k) {
        auto *window=new Window(k);
        window->extend<0>({},0);
        counts[k]=window->live;
        delete window;
    }
    Counts totals{};
    for(int k=block-1;k<=last;++k) {
        for(int i=0;i<block;++i) totals[i]+=counts[k][i];
        if(counts[k].back()) std::printf("unresolved end %d\n",k);
    }
    std::printf("ends %d..%d, %d spare sites per layer, threshold %d\n",
                block-1,last,sites,limit/scale);
    for(int i=0;i<block;++i)
        std::printf("live through %d digits: %llu\n",i+1,(unsigned long long)totals[i]);
    constexpr Counts expected{31488,8092416,42217820,0};
    assert(totals==expected);
    return totals.back()!=0;
}
