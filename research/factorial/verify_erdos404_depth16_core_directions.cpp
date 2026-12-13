#include <algorithm>
#include <array>
#include <bitset>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

// The only input is the physical pair list, one mask per layer in hex.
// All arithmetic uses the trailing 3p normalization, with N=p^16*u.
namespace {
constexpr int p=257, order=p*p;
using Sites=std::bitset<2*p>;
using Digits=std::array<int,18>;
struct Mask { Sites bits; int a,b; };
struct Switch { Sites changed; int z,slope; };

void require(bool ok) {
    if (!ok) throw std::runtime_error("invalid depth-16 switch certificate");
}

Digits advance(Digits x,int factor,Digits add={}) {
    int carry=0;
    for (int j=0;j<18;++j) {
        const int n=x[j]*factor+carry+add[j];
        x[j]=(n%p+p)%p;
        carry=(n-x[j])/p;
    }
    return x;
}

Sites parse(const std::string& hex,int layer) {
    require(hex.size()<=65 && !hex.empty());
    Sites result;
    int pos=0;
    for(auto i=hex.rbegin();i!=hex.rend();++i) {
        auto n=std::string("0123456789abcdef").find(*i);
        require(n<16);
        for(int b=0;b<4;++b,++pos) if((n>>b)&1) {
            require(pos<p);
            result.set(layer*p+pos);
        }
    }
    return result;
}

std::vector<Mask> load() {
    Sites allowed;
    for(int layer=0;layer<=1;++layer) {
        int count=0;
        for(int j=0;j<p;++j) {
            constexpr std::array<int,9> anchor{4,9,43,115,143,165,199,211,234};
            if(std::find(anchor.begin(),anchor.end(),j)!=anchor.end()) continue;
            if(!layer || count<240) allowed.set(layer*p+j);
            ++count;
        }
    }
    std::array<Digits,2*p> weights{};
    std::array<int,2*p> derivatives{};
    weights[0][0]=1;
    for(int j=1;j<2*p;++j) {
        const int f=j-3*p;
        const auto& w=weights[j-1];
        weights[j]=advance(w,f);
        derivatives[j]=((derivatives[j-1]*f+w[0]+p*w[1])%order+order)%order;
    }
    std::vector<Mask> masks;
    std::string a,b;
    while(std::cin>>a) {
        require(bool(std::cin>>b));
        const auto sites=parse(a,0)|parse(b,1);
        require((sites&~allowed).none());
        Digits sum{};
        int slope=0;
        for(int j=0;j<2*p;++j) if(sites[j]) {
            sum=advance(sum,1,weights[j]);
            slope=(slope+derivatives[j])%order;
        }
        for(int j=0;j<16;++j) require(sum[j]==0);
        masks.push_back({sites,sum[16]+p*sum[17],slope});
    }
    require(std::cin.eof() && masks.size()==3312);
    for (std::size_t i=0;i<masks.size();++i)
        for (std::size_t j=0;j<i;++j) require(masks[i].bits!=masks[j].bits);
    return masks;
}
}

int main() {
    const auto masks=load();
    int mindegree=p, minpairs=std::numeric_limits<int>::max(), minchanged=2*p, minfull=order;
    int disjoint=0, failed=0;
    #pragma omp parallel for schedule(dynamic) reduction(min:mindegree,minpairs,minchanged,minfull) reduction(|:disjoint,failed)
    for(int h=0;h<p;++h) {
        // At u=h+p*k each row's common low digit is independent of k.
        std::array<std::vector<Mask>,p> rows;
        for(auto m:masks) {
            const int v=(m.a+h*m.b)%order;
            rows[v%p].push_back({m.bits,v/p,m.b%p});
        }
        std::vector<Switch> moves;
        for(const auto& row:rows) {
            for(std::size_t i=0;i<row.size();++i) for(std::size_t j=0;j<i;++j) {
                const int z=(row[i].a+p-row[j].a)%p, slope=(row[i].b+p-row[j].b)%p;
                if(z==0 && slope==0) continue;
                auto delta=row[i].bits^row[j].bits;
                minchanged=std::min(minchanged,int(delta.count()));
                moves.push_back({delta,z,slope});
            }
        }
        // Even candidates before testing k are required to intersect.
        // A shared site in the first 64 positions suffices. Otherwise
        // compare the entire symmetric differences, including the other layer.
        std::vector<std::uint64_t> low;
        for(auto& m:moves) {
            auto w=(m.changed&Sites(~std::uint64_t(0))).to_ullong();
            for(std::size_t j=0;j<low.size();++j)
                if(!(w&low[j]) && (moves[j].changed&m.changed).none()) disjoint=1;
            low.push_back(w);
        }
        for(int k=0;k<p;++k) {
            int full=0;
            for(const auto& row:rows) {
                std::bitset<p> digits;
                for(auto& m:row) digits.set((m.a+k*m.b)%p);
                full+=digits.count();
                mindegree=std::min(mindegree,int(digits.count()));
            }
            minfull=std::min(minfull,full);
            std::array<int,129> counts{};
            std::array<Sites,129> shared;
            for(auto& s:shared) s.set();
            for(auto& m:moves) {
                const int z=(m.z+k*m.slope)%p;
                const int d=std::min(z,p-z);
                if(d) {
                    ++counts[d];
                    shared[d]&=m.changed;
                }
            }
            for(int i=1;i<=128;++i) {
                minpairs=std::min(minpairs,counts[i]);
                if(shared[i].any()) failed=1;
            }
        }
    }
    std::cout<<"records "<<masks.size()<<" parameters "<<order
             <<" min row "<<mindegree<<" min support "<<minfull
             <<" min pairs per sign "<<minpairs<<" minimum changed "<<minchanged
             <<" disjoint "<<disjoint<<" one-deletion failure "<<failed<<'\n';
    require(!disjoint && !failed && mindegree==2 && minfull==3189);
    require(minpairs==99 && minchanged==187);
}
