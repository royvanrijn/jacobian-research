// Index terminal layer 2 using one legal record per four-digit key.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#include <omp.h>
namespace {
using U=uint32_t;
using W=uint64_t;
using D=unsigned __int128;
constexpr W p=257,k=p*p*p*p;
constexpr D m=D(k)*k;
constexpr U width=200000000;
constexpr U bits=20, span=1u<<bits, bins=(k+span-1)/span;
void require(bool ok){if(!ok)throw std::runtime_error("invalid input or index");}
D mul(D x,D y){
    return ((x%k)*(y%k)+(((x/k)*(y%k)+(x%k)*(y/k))%k)*k)%m;
}
struct Record {
    U key,lo,hi,slope;
    U index()const{return key&0x7fffffffu;}
    D value()const{return lo+(D(hi)<<32)+(D(key>>31)<<64);}
};
using List=std::vector<Record>;
List read(const char *file){
    FILE *f=fopen(file,"rb");require(f);
    require(!fseek(f,0,SEEK_END));
    long len=ftell(f); require(len>0&&len%16==0&&len/16<1200000000);
    rewind(f);
    List a(len/16);
    require(fread(a.data(),16,a.size(),f)==a.size()&&!fclose(f));
    U prev=0;
    for(auto x:a){
        require(x.index()>=prev&&x.index()<=width&&x.value()<m&&x.slope<p);
        prev=x.index();
    }
    return a;
}
constexpr U parts=24;
struct Bin {
    std::vector<W> v;
    std::array<W,16> buffer;
    U n=0;
    void flush(){
        v.insert(v.end(),buffer.begin(),buffer.begin()+n);
        n=0;
    }
    void add(W x){
        buffer[n++]=x;
        if(n==16)flush();
    }
};
std::vector<Bin> rows(parts*bins);
void generate(){
    D omega=m-1;
    for(U i=1;i<p;i++)omega=mul(omega,m-2*p+i);
    D inv=1,base=omega;
    for(D h=m-m/p-1;h;h>>=1){
        if(h&1)inv=mul(inv,base);
        base=mul(base,base);
    }
    require(mul(inv,omega)==1);
    auto a=read("2-0"),b=read("2-1");
    std::cerr<<"right halves "<<a.size()<<" "<<b.size()<<" "<<omp_get_wtime()<<std::endl;
    W hits=0,kept=0;
    #pragma omp parallel for reduction(+:hits,kept) schedule(dynamic)
    for(U part=0;part<parts;part++){
        auto find=[](const List& v,U x){
            return std::lower_bound(v.begin(),v.end(),x,[](Record r,U i){return r.index()<i;})-v.begin();
        };
        auto bucket=&rows[part*bins];
        for(U j=0;j<bins;j++)bucket[j].v.reserve(18000);
        U first=W(width+1)*part/parts, stop=W(width+1)*(part+1)/parts;
        U i=find(a,first),end=find(b,width-first+1);
        while(i<a.size()&&end){
            U x=a[i].index(), y=b[end-1].index();
            if(x>=stop)break;
            if(x+y<width){i++;continue;}
            if(x+y>width){end--;continue;}
            U l=i,r=end;
            while(i<a.size()&&a[i].index()==x)i++;
            while(end&&b[end-1].index()==y)end--;
            for(;l<i;l++)for(U j=end;j<r;j++){
                D z=mul(a[l].value()+b[j].value(),inv);
                W h=z/k, key=z%k;
                U slope=(a[l].slope+b[j].slope)*W(inv%p)%p;
                ++hits;
                // Filter so a payload occupies just 40 bits.
                if(h>>32 || slope>=256)continue;
                bucket[key>>bits].add(((key%span)<<40)|(W(slope)<<32)|h);
                ++kept;
            }
        }
        for(U j=0;j<bins;j++)bucket[j].flush();
        std::cerr<<"segment "<<part<<" "<<omp_get_wtime()<<std::endl;
    }
    std::cout<<"records "<<hits<<" eligible "<<kept<<std::endl;
}
void pack(){
    constexpr W empty=1ull<<40;
    std::vector<W> index((k+31)/32),offset(bins+1);
    std::vector<std::vector<W>> payload(bins);
    #pragma omp parallel for schedule(dynamic)
    for(U j=0;j<bins;j++){
        std::vector<W> v(span,empty);
        for(U part=0;part<parts;part++){
            auto &a=rows[part*bins+j].v;
            for(W x:a)v[x>>40]=std::min(v[x>>40],x&(empty-1));
            std::vector<W>().swap(a);
        }
        auto &out=payload[j];
        out.reserve(375000);
        for(U t=0;t<span;t++)if(v[t]!=empty){
            W key=W(j)*span+t;
            require(key<k);
            index[key/32]|=1ull<<(key%32);
            out.push_back(v[t]);
        }
        offset[j+1]=out.size();
    }
    for(U j=0;j<bins;j++)offset[j+1]+=offset[j];
    W n=0;
    for(W& x:index){
        require(n<(1ull<<32));
        W cnt=std::popcount(x);
        x|=n<<32;
        n+=cnt;
    }
    require(n==offset[bins]);
    std::cout<<"distinct keys "<<n<<std::endl;
    FILE *f=fopen("index","wb");require(f);
    require(fwrite(&n,8,1,f)==1&&fwrite(index.data(),8,index.size(),f)==index.size());
    for(U j=0;j<bins;j++){
        std::vector<uint8_t> v;
        v.reserve(5*payload[j].size());
        for(W x:payload[j])for(int i=0;i<5;i++)v.push_back(x>>(i*8));
        require(fwrite(v.data(),1,v.size(),f)==v.size());
    }
    require(!fclose(f));
}
}
int main(){
    static_assert(sizeof(Record)==16);
    generate();
    pack();
}
