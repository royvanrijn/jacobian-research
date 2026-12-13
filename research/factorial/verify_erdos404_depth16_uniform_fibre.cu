// The packed input streams use p^4 limbs, as in the paired depth-16 replay.
// Each match fixes the low five digits. Only the last two are affine in u.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>
#include <omp.h>
#include <cuda_runtime.h>

namespace {
using U=std::uint32_t;
using W=unsigned long long;
static_assert(sizeof(W)==8);
constexpr U p=257, m=p*p, tile=1u<<28, cap=1u<<26;
constexpr W base=W(m)*m;
constexpr int tiles=(base+tile-1)/tile;
void need(bool x,const char* msg) { if(!x) throw std::runtime_error(msg); }
void check(cudaError_t x){need(x==cudaSuccess,cudaGetErrorString(x));}
template<class T> struct Device {
    T* data;
    explicit Device(size_t n) { check(cudaMalloc(&data,n*sizeof(T))); }
    explicit Device(const std::vector<T>& v):Device(v.size()) {
        check(cudaMemcpy(data,v.data(),v.size()*sizeof(T),cudaMemcpyHostToDevice));
    }
    void get(T* out,size_t n) {check(cudaMemcpy(out,data,n*sizeof(T),cudaMemcpyDeviceToHost));}
    Device(const Device&)=delete;
    ~Device(){cudaFree(data);}
};

struct Input {
    U x,y,b;
    W low() const { return x|(W(b&1)<<32); }
    W high() const { return y|(W(b>>1)<<32); }
    bool valid() const { return b<=3 && low()<base && high()<base; }
};
static_assert(sizeof(Input)==12);
std::vector<Input> read(const std::string& path){
    std::ifstream in(path,std::ios::binary|std::ios::ate);
    auto n=in.tellg();
    need(n>0 && n%sizeof(Input)==0 && n/sizeof(Input)<=544797645,"missing or truncated input");
    std::vector<Input> v(n/sizeof(Input));
    in.seekg(0);
    need(bool(in.read(reinterpret_cast<char*>(v.data()),n)),"input read");
    return v;
}
// Bucket sorting avoids a single comparison sort over a whole stream.
template<class T,class Bucket,class Less>
std::vector<T> bucket(std::vector<T> v,int n,Bucket key,Less less){
    std::vector<U> starts(n+1);
    for(auto x:v) ++starts[key(x)+1];
    for(int i=1;i<=n;++i) starts[i]+=starts[i-1];
    auto pos=starts;
    std::vector<T> out(v.size());
    for(auto x:v) out[pos[key(x)]++]=x;
    std::vector<T>().swap(v);
    #pragma omp parallel for schedule(dynamic)
    for(int i=0;i<n;++i) std::sort(out.begin()+starts[i],out.begin()+starts[i+1],less);
    return out;
}

struct Affine { W low; U a,b; }; // value low + base*(a + m*u*b), low below base
std::vector<Affine> paired(const std::string& zero,const std::string& one,bool middle) {
    auto x=read(zero),y=read(one);
    need(x.size()==y.size() && x.size()==(middle?544797645:387),"paired lengths");
    std::vector<Affine> v(x.size());
    int bad=0;
    #pragma omp parallel for reduction(|:bad)
    for(int i=0;i<int(v.size());++i) {
        const auto s=x[i],t=y[i];
        W d=(t.high()+base-s.high())%base;
        bad|=!s.valid() || !t.valid() || s.low()!=t.low() || d%(middle?p*m:m)!=0;
        v[i]={s.low(),U(s.high()),U(d/m)};
        // The high limb may need a 33rd bit. Store it separately in the low word.
        v[i].low|=(s.high()>>32)<<33;
    }
    need(!bad,"inconsistent affine inputs");
    return v;
}
__host__ __device__ W low(Affine x){return x.low&((1ull<<33)-1);}
__host__ __device__ W high(Affine x){return x.a|((x.low>>33)<<32);}

std::vector<W> ranks(const std::string& dir,U id) {
    auto v=read(dir+"/tile_"+std::to_string(id)+".bin");
    need(v.size()<=tile,"tile size");
    std::vector<W> out(v.size());
    int bad=0;
    #pragma omp parallel for reduction(|:bad)
    for(int i=0;i<int(v.size());++i) {
        const auto x=v[i];
        bad|=!x.valid() || x.low()/tile!=id;
        out[i]=((x.low()%tile)<<34)|((x.high()%m)<<17)|(x.high()/m);
    }
    need(!bad,"invalid early input");
    std::vector<Input>().swap(v);
    return bucket(std::move(out),1<<12,[](W x){return x>>50;},[](W a,W b){return a<b;});
}
struct Packed {std::vector<U> offset;std::vector<W> value;};
Packed interpolate(const std::vector<W>& x,const std::vector<W>& y,U span){
    need(x.size()==y.size(),"early length");
    Packed result{std::vector<U>(span+1),{}};
    result.value.reserve(x.size());
    for(size_t i=0;i<x.size();){
        W key=x[i]>>17;
        size_t j=i;
        for(;j<x.size() && x[j]>>17==key;++j)
            need(y[j]>>17==key,"ambiguous early alignment");
        if(j==i+1) {
            U first=x[i]&131071, second=y[i]&131071;
            U slope=(second+m-first)%m, c=(first+m-slope)%m;
            W v=(key&131071)+W(m)*c;
            ++result.offset[(key>>17)+1];
            result.value.push_back(v|(W(slope)<<33));
        }
        i=j;
    }
    for(U i=1;i<=span;++i)result.offset[i]+=result.offset[i-1];
    return result;
}
struct Line {U a,b;};
__global__ void join(const Affine* mid,U start,U n,Affine aux,W left,U span,
                     const U* off,const W* early,Line* lines,U* counter){
    U i=blockDim.x*blockIdx.x+threadIdx.x;
    if(i>=n)return;
    auto x=mid[start+i];
    W l=low(x)+low(aux);
    W e=(2*base-l)%base;
    if(e<left || e>=left+span){atomicExch(counter+1,1u);return;}
    U idx=U(e-left);
    W a=high(x)+high(aux)+(e+l)/base;
    const U end=off[idx+1];
    for(U j=off[idx];j<end;++j){
        W w=early[j], total=a+(w&((1ull<<33)-1));
        if(total%p)continue;
        U row=total/p%p;
        U pos=atomicAdd(counter,1u);
        if(pos>=cap) atomicExch(counter+1,1u);
        if(pos<cap) lines[pos]={U(row*m+total/m%m),U((x.b+aux.b+(w>>33))%m)};
    }
}
constexpr U words=(m+31)/32;
__global__ void evaluate(const Line* lines,U n,U* missing) {
    __shared__ U bits[words];
    U u=blockIdx.x;
    for(U i=threadIdx.x;i<words;i+=blockDim.x)bits[i]=0;
    __syncthreads();
    for(U i=threadIdx.x;i<n;i+=blockDim.x) {
        Line line=lines[i];
        U v=(line.a+W(u)*line.b)%m;
        atomicOr(bits+v/32,1u<<(v%32));
    }
    __syncthreads();
    for(U i=threadIdx.x;i<words;i+=blockDim.x){
        U full=i==words-1?1u:~0u; // 66049 = 2064*32+1
        if(bits[i]!=full) atomicAdd(missing+u,__popc(full&~bits[i]));
    }
}
void verify(const std::vector<Line>& lines){
    Device<Line> d(lines);
    Device<U> missing(m);
    check(cudaMemset(missing.data,0,m*sizeof(U)));
    evaluate<<<m,512>>>(d.data,lines.size(),missing.data);
    check(cudaGetLastError());
    std::vector<U> counts(m);
    missing.get(counts.data(),m);
    W total=0;
    for(U c:counts)total+=c;
    std::cout<<"parameters "<<m<<" targets "<<base<<" missing "<<total<<std::endl;
    need(!total,"uncovered parameter and target");
}
}
int main(int argc,char** argv) try {
    need(argc==8,"expected M0 M1 E1_DIR E2_DIR A0 A1 OUTPUT");
    auto begin=std::chrono::steady_clock::now();
    auto mid=bucket(paired(argv[1],argv[2],true),int(base/(1<<19)+1),
                    [](Affine a){return low(a)>>19;},[](Affine a,Affine b){return low(a)<low(b);});
    auto aux=paired(argv[5],argv[6],false);
    Device<Affine> md(mid);
    Device<Line> result(cap);
    Device<U> count(2);
    check(cudaMemset(count.data,0,2*sizeof(U)));
    std::array<U,2> counts{};
    std::array<std::vector<Line>,p> rows;
    for(auto& row:rows) row.reserve(3150000);
    W probes=0, unique=0;
    auto elapsed=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();};
    std::cout<<mid.size()<<" middle, "<<aux.size()<<" shifts"<<std::endl;
    auto bound=[&](W l){return U(std::lower_bound(mid.begin(),mid.end(),l,
                     [](Affine x,W v){return low(x)<v;})-mid.begin());};
    for(U t=0;t<tiles;++t) {
        W left=W(t)*tile,right=std::min(base,left+tile);
        auto x=ranks(argv[3],t),y=ranks(argv[4],t);
        auto pairs=interpolate(x,y,U(right-left));
        Device<U> off(pairs.offset);
        Device<W> val(pairs.value);
        for(auto a:aux){
            auto run=[&](W l,W r){
                U i=bound(l),n=bound(r)-i;
                if(!n)return;
                probes+=n;
                join<<<(n+255)/256,256>>>(md.data,i,n,a,left,right-left,off.data,val.data,result.data,count.data);
            };
            W l=(2*base-low(a)-(right-1))%base;
            W r=l+(right-left);
            run(l,std::min(r,base));
            if(r>base)run(0,r-base);
        }
        check(cudaGetLastError());
        count.get(counts.data(),2);
        need(counts[0]<=cap && !counts[1],"join bounds");
        unique+=pairs.value.size();
        std::vector<Line> hits(counts[0]);
        result.get(hits.data(),hits.size());
        for(auto line:hits) {
            U row=line.a/m;
            need(row<p && line.b<m,"invalid hit");
            rows[row].push_back({line.a%m,line.b});
        }
        check(cudaMemset(count.data,0,2*sizeof(U)));
        std::cout<<"tile "<<t<<" unique "<<pairs.value.size()<<" lines "<<counts[0]<<" time "
                 <<elapsed()<<std::endl;
    }
    need(probes==W(mid.size())*aux.size(),"query coverage");
    std::cout<<"probes "<<probes<<" unique "<<unique<<std::endl;
    std::vector<Affine>().swap(mid);
    #pragma omp parallel for schedule(dynamic)
    for(U i=0;i<p;++i) {
        auto& row=rows[i];
        std::sort(row.begin(),row.end(),[](auto x,auto y){return x.a!=y.a?x.a<y.a:x.b<y.b;});
    }
    std::ofstream out(argv[7],std::ios::binary);
    W total=0;
    for(const auto& row:rows) {
        U size=row.size();
        need(size>0 && size==row.size(),"row count");
        total+=size;
        out.write(reinterpret_cast<const char*>(&size),sizeof(size));
        out.write(reinterpret_cast<const char*>(row.data()),size*sizeof(Line));
    }
    out.close(); need(bool(out),"output");
    for(U i=0;i<p;++i) {
        std::cout<<"row "<<i<<" size "<<rows[i].size()<<" time "<<elapsed()<<" ";
        verify(rows[i]);
    }
    std::cout<<"matches "<<total<<" tested "<<p*base<<" time "<<elapsed()<<std::endl;
} catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
