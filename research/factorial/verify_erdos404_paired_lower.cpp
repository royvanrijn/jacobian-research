// Lower payments with two permitted edits at depth 18. Verify both
// translated four-digit covers and both fixed-prefix three-digit tables.
// Build with g++ -O3 -std=c++20 -march=native -fopenmp on 64-bit Linux.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <string>
#include <stdexcept>
#include <vector>
#include <omp.h>
namespace {
using U=std::uint32_t;
using W=std::uint64_t;
using I=__int128;
constexpr int p=257;
constexpr int anchors[]={4,9,43,115,143,165,199,211,234};
constexpr I pw(int n){I z=1;while(n-->0)z*=p;return z;}
constexpr W m=pw(6), q=pw(4), b=pw(3);
constexpr I guard=pw(13);
void require(bool ok){if(!ok)throw std::runtime_error("invalid arithmetic or input");}
bool reserved(int i){return std::find(std::begin(anchors),std::end(anchors),i%p)!=std::end(anchors);}
struct Value {
    // Residue mod p^19 as lo + p^13 hi in nonnegative limbs.
    I lo=0;W hi=0;
    Value operator+(Value y) const{
        I z=lo+y.lo;
        W a=hi+y.hi+(z>=guard);
        return {z>=guard?z-guard:z, a>=m?a-m:a};
    }
    Value operator-() const{
        return {lo?guard-lo:0,(m-hi-(lo!=0))%m};
    }
};
std::array<Value,12*p> weights;
void init(){
    weights[0]={1,0};
    for(int i=1;i<12*p;i++){
        auto [lo,hi]=weights[i-1];
        // Multiply by 2 p^18 - d. Scale the signed low carry exactly.
        I d=12*p-i;
        I y=-d*lo;
        I c=(y-(guard-1))/guard;
        I x=-d*hi+c+2*pw(5)*(lo%p);
        weights[i]={y-c*guard,W((x%m+m)%m)};
        require(weights[i].lo>=0&&weights[i].lo<guard);
    }
}
using Vec=std::vector<Value>;
std::array<Vec,p> buckets[10];
std::vector<Value> tail;
std::vector<U> where;
void init_anchors(){
    Vec last(1);
    for(int j=0;j<12;j++){
        Vec tmp(1);
        for(int i:anchors){
            auto& out=j<10?tmp:last;
            int n=out.size();
            for(int t=0;t<n;t++)out.push_back(out[t]+weights[j*p+i]);
        }
        if(j<10)for(auto x:tmp)buckets[j][x.lo/pw(j)%p].push_back(x);
    }
    for(auto x:last) require(x.lo%pw(10)==0);
    std::sort(last.begin(),last.end(),[](Value x,Value y){return x.lo<y.lo;});
    tail=std::move(last);
    where.resize(b+1);
    for(auto x:tail)where[x.lo/pw(10)+1]++;
    for(W i=1;i<=b;i++)where[i]+=where[i-1];
}
// Choose every matching anchor path. Store the six-digit request for
// the independent masks in layers 11-12.
template<int j> void pay(Value goal,std::vector<W>& requests){
    if constexpr(j==10){
        require(goal.lo%pw(10)==0);
        U i=goal.lo/pw(10);
        for(U t=where[i];t<where[i+1];t++){
            auto x=tail[t];
            require(x.lo==goal.lo);
            requests.push_back((m+goal.hi-x.hi)%m);
        }
    }else{
        U digit=goal.lo/pw(j)%p;
        for(auto x:buckets[j][digit])pay<j+1>(goal+-x,requests);
    }
}
Vec edits(int layer){
    Vec choices;
    for(int i=0;i<p;i++)if(!reserved(i)){
        auto w=weights[(12-layer)*p+i];
        choices.push_back(w);
        choices.push_back(-w);
    }
    return choices;
}
std::vector<W> collect(int first,int second,int part){
    auto l=edits(first),r=edits(second);
    // Include the known joint payment R_0 up to precision 19.
    Value target=part ? Value{guard-1,b-1}:Value{};
    W paid=b+2*q+3*W(pw(5));
    target=target+-Value{0,paid};
    std::vector<std::vector<W>> out(l.size());
    #pragma omp parallel for schedule(dynamic)
    for(unsigned i=0;i<l.size();i++)for(auto y:r)pay<0>(target+-l[i]+-y,out[i]);
    std::vector<W> result;
    for(auto &v:out)result.insert(result.end(),v.begin(),v.end());
    return result;
}

using Bitmap=std::vector<W>;
constexpr W size4=(q+63)/64;
void mark(Bitmap& output,W value){output[value/64]|=W(1)<<(value%64);}
// Read 64 consecutive bits starting at x modulo q. The only used bit
// of the last word is its bit zero.
W read(const Bitmap& input,W x){
    W j=x/64,t=x%64;
    W r=input[j]>>t;
    if(t&&j+1<size4)r|=input[j+1]<<(64-t);
    if(x+64>q)r|=input[0]<<(q-x);
    return r;
}
void translated(const Bitmap& input,const std::vector<W>& shifts){
    W hits=0,miss=0;
    for(W x:shifts)require(x<q);
    require(input.size()==size4&&input.back()<2);
    #pragma omp parallel for reduction(+:hits,miss) schedule(dynamic,2048)
    for(W i=0;i<size4;i++){
        hits+=std::popcount(input[i]);
        W remaining=i==size4-1?1:~W(0);
        W start=64*i;
        for(auto x:shifts){
           remaining&=~read(input,start<x?start+q-x:start-x);
           if(!remaining)break;
        }
        miss+=std::popcount(remaining);
    }
    require(hits==(shifts.size()==2048?132406678ULL:2091175886ULL));
    std::cout<<"base "<<hits<<" shifts "<<shifts.size()<<" missing "<<miss<<std::endl;
    require(miss==0);
}
void thirteen(){
    // In the last three layers the nine anchors per layer are
    // disjoint from both edited sites.
    Bitmap support(size4);
    std::vector<W> sums(1);
    for(int j=9;j<12;j++)for(int i:anchors){
        W w=weights[j*p+i].lo/pw(9);
        if(sums.size()==(1<<26)){
            for(W v:sums){mark(support,v);mark(support,(v+w)%q);}
        }else{
            int n=sums.size();
            for(int t=0;t<n;t++)sums.push_back((sums[t]+w)%q);
        }
    }
    // Even indices of edits(3) are insertions. Visit unordered pairs
    // in increasing order of their two physical offsets.
    auto v=edits(3);
    std::vector<W> shifts;
    for(U i=0;i<v.size()&&shifts.size()<2048;i+=2)
        for(U j=i+2;j<v.size()&&shifts.size()<2048;j+=2)if(i/2!=j/2)
            shifts.push_back((v[i]+v[j]).lo/pw(9));
    translated(support,shifts);
}
struct Requests {
    std::vector<U> offsets,targets;
    void init(){
        offsets.resize(b+1);
        std::array<std::vector<W>,2> all;
        for(int part=0;part<2;part++){
            auto &v=all[part];
            for(int j=9;j>=9-part;j--){
                auto more=collect(10,j,part);
                require(more.size()==(part==0?3792636u:(j==9?1883574u:1877725u)));
                std::cout<<"prefix "<<part<<" layers 10 and "<<j<<" requests "<<more.size()<<std::endl;
                v.insert(v.end(),more.begin(),more.end());
            }
            for(W x:v)offsets[x%b]++;
        }
        for(W i=1;i<=b;i++)offsets[i]+=offsets[i-1];
        targets.resize(offsets[b]);
        for(int part=0;part<2;part++)for(W x:all[part])
            targets[--offsets[x%b]]=U((x/b)*2+part);
    }
};
struct Output{
    Bitmap four=Bitmap(size4);
    std::array<Bitmap,2> three{Bitmap((b+63)/64),Bitmap((b+63)/64)};
    W count=0;
    // For each mask in the root retain its four-digit projection.
    // Also join its low three digits to compensating lower requests.
    void insert(W x,const Requests& r){
        ++count;
        if(x>=m)x-=m;
        mark(four,x%q);
        W residue=x%b;
        U stop=r.offsets[residue+1];
        for(U i=r.offsets[residue];i<stop;i++){
            U t=r.targets[i];
            mark(three[t&1],(x/b+b-t/2)%b);
        }
    }
    void merge(const Output& o){
        count+=o.count;
        for(W i=0;i<size4;i++)four[i]|=o.four[i];
        for(int t=0;t<2;t++)for(U i=0;i<three[t].size();i++)three[t][i]|=o.three[t][i];
    }
};

// item.key() + p^13 * item.high is a legal subset sum modulo p^19.
struct Item {
    W lo;
    std::int64_t top;
    W high;
    Item(I a,W y) : lo(a),top(a>>64),high(y){}
    I key() const{return I(top)*(I(1)<<64)+lo;}
    bool operator<(const Item& o)const{
        return top<o.top||(top==o.top&&lo<o.lo);
    }
};
using List=std::vector<Item>;
std::array<List,64> tree;
std::vector<int> sites;
int first(int j){return j/2*31+j%2*15;}
void leaf(int n){
    auto &v=tree[n];int j=n-32;
    v.emplace_back(0,0);
    for(int i=0;i<15+j%2;i++){
        auto [x,y]=weights[sites[first(j)+i]];
        for(int t=0;t<(1<<i);t++){
            I a=v[t].key()+x;
            W h=v[t].high+y;
            if(a>guard/2){a-=guard;h++;}
            v.emplace_back(a,h>=m?h-m:h);
        }
    }
    std::sort(v.begin(),v.end());
}
void join(int n,int depth){
    auto &l=tree[2*n],&r=tree[2*n+1],&out=tree[n];
    const I radius=(guard>>(7+25*(depth-1)))*123/100;
    constexpr U limits[]={0,42000000,53000000,79000000,185000000};
    out.reserve(limits[depth]);
    // The correction k*guard in the low part costs k units above it.
    int wrap=depth==1;
    for(int k=-wrap;k<=wrap;k++){
        U lower=r.size(),upper=lower;
        for(const auto& item:l){
            I x=item.key()+k*guard;
            while(lower&&r[lower-1].key()+x>=-radius)--lower;
            while(upper&&r[upper-1].key()+x>radius)--upper;
            for(U i=lower;i<upper;i++){
                require(out.size()<limits[depth]);
                W h=item.high+r[i].high+m-k;
                if(h>=m)h-=m;
                if(h>=m)h-=m;
                out.emplace_back(x+r[i].key(),h);
            }
        }
    }
    List().swap(l);List().swap(r);
    std::sort(out.begin(),out.end());
}
void roots(const Requests& r,Output& out){
    for(int i=0;i<p;i++)if(!reserved(i)){sites.push_back(i);sites.push_back(i+p);}
    require(sites.size()==496);
    #pragma omp parallel for
    for(int i=32;i<64;i++)leaf(i);
    for(int d=1;d<=4;d++){
        int n=32>>d;
        #pragma omp parallel for
        for(int j=n;j<2*n;j++)join(j,d);
        std::cout<<"level "<<d<<" first list "<<tree[n].size()<<std::endl;
    }
    const auto &a=tree[2],&c=tree[3];
    std::vector<Output> buffers(omp_get_max_threads());
    #pragma omp parallel for schedule(dynamic,8192)
    for(U i=0;i<a.size();i++){
        auto &target=buffers[omp_get_thread_num()];
        I key=-a[i].key();
        auto it=std::lower_bound(c.begin(),c.end(),Item(key,0));
        for(;it!=c.end()&&it->key()==key;it++)target.insert(a[i].high+it->high,r);
    }
    for(auto& entry:buffers)out.merge(entry);
    std::cout<<"roots "<<out.count<<std::endl;
}
}
int main(int argc,char**argv){
    require(argc==2);
    static_assert(q%64==1);
    init();
    thirteen();
    init_anchors();
    Requests r;
    r.init();
    Output out;
    roots(r,out);
    for(int i=0;i<2;i++){
        W cnt=0;
        for(auto word:out.three[i])cnt+=std::popcount(word);
        require(cnt==b);
        std::cout<<"prefix "<<i<<" covered "<<cnt<<" missing "<<b-cnt<<std::endl;
    }
    require(out.count==2847378841ULL);
    std::ifstream in(std::string(argv[1])+"/paired14.txt");
    std::vector<W> shifts;
    W x;
    while(in>>x)shifts.push_back(x);
    require(shifts.size()==128);
    translated(out.four,shifts);
}
