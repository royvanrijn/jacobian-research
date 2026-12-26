// Exact layer constants for the value and derivative collision transfer.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

constexpr int p=257, s=p*p, m=p*s;
using Counts=std::vector<std::uint32_t>;

void check(bool good) {
    if (!good) throw std::runtime_error("invalid layer bound");
}

// Integer checks of the margins, using theta < 1/128. In the long
// estimate the coefficient of j is 7+3. In the short estimate
// u > floor(a/10)-2j, and j+2G costs at most 3j+2+2 theta a.
static_assert(13*13<p);
static_assert(128*(2*p-1)<p*(p-1));
static_assert(10*128+3*100+128 < 15*128);
static_assert(5*128+2*100+128 < 10*128);
static_assert(19*512>385*25 && 19*64>43*25);

void layer_counts() {
    constexpr std::array<int,8> minima{5,7,8,5,7,9,6,6};
    constexpr std::array<int,8> maxima{61,68,66,61,65,63,64,60};
    std::array<int,p> a{}, b{}, c{};
    a[0]=c[0]=1;
    for (int i=1;i<p;++i) {
        a[i]=a[i-1]*i%s;
        b[i]=(a[i-1]+b[i-1]*i)%p;
        c[i]=std::int64_t(c[i-1])*(m+i-p)%m;
    }
    const std::array<int,9> anchors{4,9,43,115,143,165,199,211,234};
    std::vector<int> sites;
    for (int i=2;i<p-1;++i) {
        if (std::find(anchors.begin(),anchors.end(),i)==anchors.end())
            sites.push_back(i);
    }
    Counts f(m), next(m);
    for (int j=0;j<8;++j) {
        int low=0, high=0;
        for (bool mixed: {true,false}) {
            std::fill(f.begin(),f.end(),0);
            f[0]=1;
            for (int t=0;t<29;++t) {
                int i=sites.at(8*t+j);
                int cols=mixed?s:m, rows=mixed?p:1;
                int shift=mixed?a[i]:c[i], step=mixed?b[i]:0;
                for (int y=0;y<rows;++y) {
                    int r=y*cols, u=((y+rows-step)%rows)*cols;
                    for (int x=0;x<shift;++x)
                        next[r+x]=f[r+x]+f[u+cols-shift+x];
                    for (int x=shift;x<cols;++x)
                        next[r+x]=f[r+x]+f[u-shift+x];
                }
                f.swap(next);
            }
            std::int64_t total=0;
            for(auto x:f) total+=x;
            check(total==(1LL<<29));
            if (mixed) low=*std::min_element(f.begin(),f.end());
            else high=*std::max_element(f.begin(),f.end());
        }
        std::cout << j << " min=" << low << " max=" << high << std::endl;
        check(low==minima[j] && high==maxima[j]);
        check(low>0 && high<=13*low);
    }
}

// Check (7)-(8) at p=3 for all pairs of masks in a layer. Compare
// character sums over both lifting axes as integer coefficient lists.
// The polynomial 1+X^(Q/3)+X^(2Q/3) vanishes at exp(2 pi i/Q).
int value(int x, int mask) {
    return (mask&1)+((mask>>1)&1)*(x+1)+(mask>>2)*(x+1)*(x+2);
}

int derivative(int x, int mask) {
    return ((mask>>1)&1)+(mask>>2)*(2*x+3);
}

int multiplier(int x) {
    return (x+1)*(x+2)*(x+3);
}

void lifted_pairs(int n, int D) {
    // D=3^d and U=3^u. Use u=2d, enough for this expansion.
    int U=D*D, Q=U*D, B=multiplier(n);
    int Bprime=(n+1)*(n+2)+(n+3)*(2*n+3);
    check(B%D==0 && (B/D)%3!=0);
    for (int beta=1; beta<U; ++beta) if (beta%3) {
        for (int i=0; i<8; ++i) for (int j=0; j<8; ++j) {
            int y=value(n,i)-value(n,j);
            int dy=derivative(n,i)-derivative(n,j);
            bool match=(y%D==0 && (B*dy-Bprime*y)%(D*D)==0);
            std::vector<int> counts(Q);
            for (int v=0;v<D;++v) {
                int x=n+U*v, delta=value(x,i)-value(x,j);
                int unit=multiplier(x)/D%U, num=0;
                for (int alpha=0;alpha<Q;++alpha) if (alpha*unit%U==beta) {
                    ++counts[(alpha*delta%Q+Q)%Q];
                    ++num;
                }
                check(num==D);
            }
            if (match) {
                int k=0;
                while (k<U && (k*(B/D)%U!=beta)) ++k;
                check(k<U);
                counts[(k*y%Q+Q)%Q]-=D*D;
            }
            for (int z=0;z<2*Q/3;++z) check(counts[z]==counts[z+Q/3]);
        }
    }
}

int main() {
    layer_counts();
    for (int n: {3,6,12,15}) lifted_pairs(n,(n+3)%9 ? 3 : 9);
    std::cout << "Checked simultaneous lifts at 3 with jumps 1 and 2.\n";
}
