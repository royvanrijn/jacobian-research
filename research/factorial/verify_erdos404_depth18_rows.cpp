// Minimum attained digit counts for the depth-18 matched terminal lists.
// Scalar cross-checks for every 1024th row and an all-direction run test.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#include <omp.h>
#if defined(__AVX512F__) && defined(__AVX512VPOPCNTDQ__)
#include <immintrin.h>
#endif
namespace {
using U=uint32_t;
using W=uint64_t;
constexpr U p=257,d=p*p*p,width=16384;
void require(bool ok){if(!ok)throw std::runtime_error("row verification failed");}
using Counts=std::array<U,p>;
U scalar(const U *begin,const U *end,U u){
  W bits[5]{};
  for(auto it=begin;it!=end;++it){
    U pt=*it, z=(pt%p+u*(pt/p))%p;
    bits[z>>6]|=W(1)<<(z&63);
  }
  U n=0;for(W v:bits)n+=std::popcount(v);return n;
}
struct Block{alignas(64) U word[9][16];};
Counts evaluate(const U *begin,const U *end,Block *blocks){
  Counts out{};
#if defined(__AVX512F__) && defined(__AVX512VPOPCNTDQ__)
  const auto lanes=_mm512_setr_epi32(0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15);
  for(U first=0;first<256;first+=16){
    auto u=_mm512_add_epi32(lanes,_mm512_set1_epi32(first));
    __m512i seen[9]{};
    for(auto it=begin;it!=end;++it){
      U pt=*it;
      auto z=_mm512_add_epi32(_mm512_set1_epi32(pt%p),_mm512_mullo_epi32(u,_mm512_set1_epi32(pt/p)));
      z=_mm512_sub_epi32(_mm512_and_si512(z,_mm512_set1_epi32(255)),_mm512_srli_epi32(z,8));
      z=_mm512_mask_add_epi32(z,_mm512_cmplt_epi32_mask(z,_mm512_setzero_si512()),z,_mm512_set1_epi32(p));
      #pragma GCC unroll 9
      for(int j=0;j<9;j++){
        auto shift=_mm512_sub_epi32(z,_mm512_set1_epi32(32*j));
        seen[j]=_mm512_or_si512(seen[j],_mm512_sllv_epi32(_mm512_set1_epi32(1),shift));
      }
    }
    auto n=_mm512_setzero_si512();
    for(U j=0;j<9;j++){
      _mm512_store_si512(blocks[first/16].word[j],seen[j]);
      n=_mm512_add_epi32(n,_mm512_popcnt_epi32(seen[j]));
    }
    _mm512_storeu_si512(out.data()+first,n);
  }
  out[256]=scalar(begin,end,256);
  for(auto &a:blocks[16].word){std::fill_n(a,16,~0u);a[0]=0;}
  for(auto it=begin;it!=end;it++){
    U z=(*it%p+p-*it/p)%p;
    blocks[16].word[z/32][0]|=1u<<(z%32);
  }
#else
#error "The progression test uses AVX-512"
#endif
  return out;
}

// For each step up to sign, mark 26 starts spaced by at most ten.
// Every run of 19 holes contains ten holes at one of these starts.
struct Sieve {
  uint16_t at[129][26][10];
  Sieve(){
    for(U t=1;t<=128;t++)for(U b=0;b<26;b++)for(U j=0;j<10;j++)
      at[t][b][j]=((10*b+j)*t)%p;
  }
};
using Run=std::array<U,5>; // length, row, parameter, step, first hole
Run longest(const Sieve &s,const Block *v,U block,U row0){
  // Transpose 512 (row,parameter) masks. Unused lanes have no holes.
  alignas(64) uint16_t missing[p][32];
  for(U lane=0;lane<32;lane++)for(U k=0;k<9;k++){
    auto w=_mm512_load_si512(v[lane].word[k]);
    for(U b=0;b<(k==8?1u:32u);b++)
      missing[k*32+b][lane]=_mm512_testn_epi32_mask(w,_mm512_set1_epi32(1u<<b));
  }
  Run best{};
  for(U t=1;t<=128;t++)for(U b=0;b<26;b++){
    auto &list=s.at[t][b];
    auto mask=_mm512_load_si512(missing[list[0]]);
    #pragma GCC unroll 9
    for(int j=1;j<10;j++)mask=_mm512_and_si512(mask,_mm512_load_si512(missing[list[j]]));
    if(!_mm512_test_epi64_mask(mask,mask))continue;
    alignas(64) uint16_t candidates[32];
    _mm512_store_si512(candidates,mask);
    for(U lane=0;lane<32;lane++){
      U bits=candidates[lane];
      while(bits){
        U bit=std::countr_zero(bits);bits&=bits-1;
        auto hole=[&](U x){return (missing[x][lane]>>bit)&1;};
        U a=list[0],n=10;
        while(n<p&&hole((a+p-t)%p)){++n;a=(a+p-t)%p;}
        while(n<p&&hole((a+n*t)%p))++n;
        U r=block+lane;
        best=std::max(best,Run{n,row0+r/17,(r%17)*16+bit,t,a});
      }
    }
  }
  return best;
}

struct Report{
  W histogram[p+1]{},sum=0;
  U minimum=p+1,x=0,u=0;
  void log(U row,U v,U n){
    require(n<=p);
    if(n<minimum){minimum=n;x=row;u=v;}
    ++histogram[n];
    sum+=n;
  }
};
}
int main(int argc,char **argv){
  require(argc==1||argc==3);
  U start=argc==1?0:std::stoul(argv[1]);
  U stop=argc==1?(d+width-1)/width:std::stoul(argv[2]);
  require(start<stop&&stop<=(d+width-1)/width);
  W total=0;
  Report all,deep;
  Sieve sieve;
  Run best{};
  std::vector<U> v,sorted;
  for(U i=start;i<stop;i++){
    FILE *f=std::fopen(("rows"+std::to_string(i)).c_str(),"rb");require(f);
    require(!std::fseek(f,0,SEEK_END));
    long len=std::ftell(f);require(len>0&&len%4==0&&len<1L<<32);
    std::rewind(f);
    v.resize(len/4);sorted.resize(v.size());
    require(std::fread(v.data(),4,v.size(),f)==v.size());
    require(std::fgetc(f)==EOF&&!std::ferror(f));require(!std::fclose(f));
    U count=std::min(width,d-i*width);
    std::vector<U> pos(count+1);
    total+=v.size();
    for(U a:v){
      U row=a>>17;
      require(row<count&&(a&131071)<p*p);
      ++pos[row+1];
    }
    for(U j=1;j<=count;j++)pos[j]+=pos[j-1];
    auto write=pos;
    for(U a:v)sorted[write[a>>17]++]=a&131071;
    std::vector<Counts> sizes(count);
    U groups=(17*count+31)/32;
    std::vector<Block> blocks(groups*32);
    for(U j=17*count;j<groups*32;j++)
      for(auto &w:blocks[j].word)std::fill_n(w,16,~0u);
    #pragma omp parallel for schedule(static)
    for(U j=0;j<count;j++){
      auto lo=sorted.data()+pos[j],hi=sorted.data()+pos[j+1];
      sizes[j]=evaluate(lo,hi,&blocks[j*17]);
      if(!(j%1024))
        for(U u=0;u<p;u++)if(sizes[j][u]!=scalar(lo,hi,u))std::abort();
    }
    for(U j=0;j<count;j++){
      for(U u=0;u<p;u++)all.log(i*width+j,u,sizes[j][u]);
      deep.log(i*width+j,0,sizes[j][0]);
    }
    std::vector<Run> runs(groups);
    #pragma omp parallel for schedule(static)
    for(U j=0;j<groups;j++)runs[j]=longest(sieve,&blocks[32*j],32*j,i*width);
    best=std::max(best,*std::max_element(runs.begin(),runs.end()));
    if(i%32==0)std::cerr<<"bin "<<i<<" run "<<best[0]<<" minimum "<<all.minimum<<" "<<omp_get_wtime()<<std::endl;
  }
  std::cout<<"longest (if >=19)";for(auto x:best)std::cout<<" "<<x;std::cout<<'\n';
  std::cout<<"records "<<total<<'\n';
  for(const auto *r:{&all,&deep}){
    std::cout<<"minimum "<<r->minimum<<" at "<<r->x<<" "<<r->u<<" sum "<<r->sum<<'\n';
    W count=0;
    for(U n=0;n<=p;n++)if(r->histogram[n]){
      std::cout<<n<<" "<<r->histogram[n]<<'\n';
      count+=r->histogram[n];
    }
    require(count==W(std::min(d,stop*width)-start*width)*(r==&all?p:1));
  }
}
