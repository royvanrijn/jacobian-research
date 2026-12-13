// Print binary masks on terminal offsets 37..168 whose sums vanish modulo p^9.
// The separate verifier needs only the physical masks, not the join traces.
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <iomanip>
#include <stdexcept>
#include <vector>
#include <omp.h>
namespace {
using U=std::uint32_t;
using W=std::uint64_t;
using Big=unsigned __int128;
constexpr W p=257,m=p*p,cube=p*m,four=m*m,five=four*p;
constexpr Big guard=Big(four)*five, mask33=(Big(1)<<33)-1, mask66=(Big(1)<<66)-1;
constexpr int buckets=1024, stride=buckets;
static_assert(five < (W(1)<<41));
using Group=std::array<std::vector<Big>,buckets>;
using Leaves=std::array<std::vector<Big>,p>;
using Tree=std::array<Leaves,8>;
Tree leaves(){
    Tree tree;
    std::array<Big,p> w{1};
    for(W i=1;i<p;++i) w[i]=((guard-w[i-1])*(p-i))%guard;
    for(int k=0;k<8;++k) {
        const int start=37+33*(k/2)+16*(k%2), width=16+k%2;
        Big sum=0;
        U bits=0;
        for(U j=0;j<(1u<<width);++j){
            if(j){
                U bit=std::countr_zero(j), flag=1u<<bit;
                Big delta=w[start+bit];
                sum+=(bits&flag)?guard-delta:delta;
                if(sum>=guard)sum-=guard;
                bits^=flag;
            }
            tree[k][sum%p].push_back((sum<<33)|(W(bits)<<(k%2?16:0)));
        }
    }
    return tree;
}
// Use both signs of the same low digit t. Negating the residue on the
// right makes the next join an equality of low four digits.
void singles(const Tree& tree,int k,U t,Group& out){
    for(auto& row:out)row.reserve(36000);
    for(U i=0;i<p;++i){
        U j=((k%2?p-t:t)+p-i)%p;
        for(auto a:tree[2*k][i])for(auto b:tree[2*k+1][j]){
            Big bits=(a|b)&mask33;
            Big s=(a>>33)+(b>>33);
            if(s>=guard)s-=guard;
            if(k%2 && s)s=guard-s;
            W high=s/four, low=W(s-Big(high)*four)/p;
            out[low%buckets].push_back((Big(low/buckets)<<74)|(Big(high)<<33)|bits);
        }
    }
}
void halves(const Tree& tree,int side,U t,Group& out){
    Group a,b;
    singles(tree,2*side,t,a);
    singles(tree,2*side+1,t,b);
    for(auto& row:out)row.reserve(70000);
    std::vector<int> head(cube/buckets+1),next;
    for(int k=0;k<buckets;++k){
        std::fill(head.begin(),head.end(),-1);
        next.resize(a[k].size());
        for(int i=0;i<int(a[k].size());++i){
            U index=a[k][i]>>74;
            next[i]=head[index];
            head[index]=i;
        }
        for(Big y:b[k])for(int i=head[y>>74];i>=0;i=next[i]){
            Big x=a[k][i];
            W left=W(x>>33)&((W(1)<<41)-1), right=W(y>>33)&((W(1)<<41)-1);
            W key=side?right+five-left:left+five-right;
            if(key>=five)key-=five;
            Big bits=(x&mask33)|((y&mask33)<<33);
            out[key%stride].push_back((Big(key/stride)<<66)|bits);
        }
    }
}
struct Solution {Big left,right;};
}
int main(int argc,char** argv){
    if(argc!=2 && argc!=3)throw std::runtime_error("expected count [first]");
    int n=std::stoi(argv[1]);
    int first=argc==3?std::stoi(argv[2]):0;
    if(n<=0 || n>int(p) || first<0 || first>int(p)-n)throw std::runtime_error("invalid digit count");
    auto tree=leaves();
    std::vector<Group> groups(2*n);
    #pragma omp parallel for schedule(dynamic)
    for(int i=0;i<2*n;++i){
        halves(tree,i%2,first+i/2,groups[i]);
        W count=0;
        for(auto& row:groups[i])count+=row.size();
        #pragma omp critical
        std::cerr<<"side "<<i%2<<" digit "<<first+i/2<<" matches "<<count<<'\n';
    }
    std::vector<std::vector<Solution>> answers(stride);
    #pragma omp parallel for schedule(dynamic)
    for(int k=0;k<stride;++k){
        W count=0;
        for(int i=0;i<n;++i)count+=groups[2*i][k].size();
        W length=std::bit_ceil(2*count+1);
        std::vector<Big> table(length,~Big(0));
        auto slot=[&](Big value){
            W key=value>>66, j=key&(length-1);
            while(table[j]!=~Big(0) && table[j]>>66!=key)j=(j+1)&(length-1);
            return j;
        };
        // One left witness per residue suffices.
        for(int i=0;i<n;++i)for(Big a:groups[2*i][k])table[slot(a)]=a;
        for(int i=0;i<n;++i)for(Big b:groups[2*i+1][k]){
            Big a=table[slot(b)];
            if(a!=~Big(0))answers[k].push_back({a&mask66,b&mask66});
        }
    }
    W total=0;
    std::cout<<std::hex<<std::setfill('0');
    for(const auto& row:answers){
        for(auto [a,b]:row) {
            std::cout<<W(b>>62)<<std::setw(16)<<W((b<<2)|(a>>64))<<std::setw(16)<<W(a)<<'\n';
        }
        total+=row.size();
    }
    std::cerr<<"Root witnesses "<<total<<'\n';
}
