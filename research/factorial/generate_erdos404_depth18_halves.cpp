// Generate the two terminal catalogues at p=257 and depth 18 in twelve layers.
// Each retained record is a sum on disjoint children of the list tree.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#include <omp.h>
#include <sys/mman.h>
#include <new>
#include <memory>
namespace {
using U=uint32_t;
using W=uint64_t;
using D=unsigned __int128;
using I=__int128;
constexpr W p=257;
constexpr D power(int n){D a=1;while(n--)a*=p;return a;}
constexpr D m=power(8);
constexpr W k=power(4);
constexpr U anchors[]={4,9,43,115,143,165,199,211,234};
void require(bool ok){if(!ok)throw std::runtime_error("range or count");}
// Constant = low + guard*high, with the low limb centered. The slope
// is needed only for layer two. Both limbs are exact residues.
struct Value {I low; D high; U slope;};
// These buffers are overwritten completely. Let the parallel writer
// touch the pages, without first filling the entire vector with zeros.
template<class T> struct Scratch : std::allocator<T> {
  using value_type=T;
  template<class U> struct rebind { using other=Scratch<U>; };
  template<class X> void construct(X* x) { ::new(static_cast<void*>(x)) X; }
  template<class X,class Y> void construct(X* x,Y&& y){
    ::new(static_cast<void*>(x)) X(std::forward<Y>(y));
  }
  T* allocate(size_t n) {
    auto ptr=std::allocator<T>::allocate(n);
    auto start=(uintptr_t(ptr)+4095)&~uintptr_t(4095);
    auto end=uintptr_t(ptr+n)&~uintptr_t(4095);
    if(end>start+16777216)madvise((void*)start,end-start,MADV_HUGEPAGE);
    return ptr;
  }
};
struct Search {
  int j;
  I guard,r1,r2,r3;
  std::array<Value,248> w;
  std::array<std::vector<Value>,16> leaves;
  Value add(Value a, Value b)const{
    a.low+=b.low; a.high+=b.high; a.slope+=b.slope;
    if(a.low>guard/2){a.low-=guard;++a.high;}
    if(a.low<-guard/2){a.low+=guard;a.high+=m-1;}
    if(a.high>=m)a.high-=m;
    if(a.high>=m)a.high-=m;
    if(a.slope>=p)a.slope-=p;
    return a;
  }
  Search(int layer):j(layer),guard(power(9+j)){
    r1=guard/8;r2=(guard>>31)*3/4;
    r3=j==1?550000:100000000;
    Value a{1,0,0}; U t=0;
    for(U i=0;i<p;++i){
      if(i){
        I x=i-I(j*p), c=a.low*x;
        I q=(c+guard/2+guard*p*2)/guard-2*p;
        a.slope=j==1?0:U((a.low+guard+I(a.slope)*i)%p);
        a.low=c-q*guard;
        a.high=(I(a.high)*x+q+I(m)*1024)%m;
      }
      if(std::find(std::begin(anchors),std::end(anchors),i)==std::end(anchors))
        w.at(t++)=a;
    }
    require(t==w.size());
    // Each consecutive pair of leaves uses 15 + 16 distinct free sites.
    for(int h=0;h<16;++h){
      auto &v=leaves[h];v.push_back({0,0,0});
      int first=31*(h/2)+15*(h%2);
      for(int b=0;b<15+h%2;b++)for(int l=0;l<(1<<b);++l)
        v.push_back(add(v[l],w[first+b]));
    }
  }
  using List=std::vector<D,Scratch<D>>;
  static constexpr D mask=(D(1)<<73)-1;
  static D tail(D key,D payload,int bits){
    require(!(key>>(128-bits)) && !(payload>>bits));
    return (key<<bits)|payload;
  }
  static D code(Value a){return D(a.high)*p+a.slope;}
  static Value decode(D entry,I rad){
    D bits=entry&mask;
    return {I(entry>>73)-rad,bits/p,U(bits%p)};
  }
  Value from_first(D entry,int node)const{
    U pair=U(entry)&0x7fffffffu;
    return add(leaves[2*node][pair>>16],leaves[2*node+1][pair&65535]);
  }
  Value from_second(D entry,int node)const{
    return add(from_first(entry>>31,node*2),from_first(entry,node*2+1));
  }
  // Split by the top key bits, then sort each bucket, including all ties.
  static void sort_list(List& a,D bound){
    constexpr int bins=4096, parts=12;
    int shift=0;while(bound>=bins){bound>>=1;shift++;}
    std::vector<std::array<U,bins>> c(parts);
    List b(a.size());
    require(b.size()<1u<<31);
    auto start=[&](int i){return U(a.size()*i/parts);};
    #pragma omp parallel for
    for(int i=0;i<parts;i++)
      for(U h=start(i);h<start(i+1);h++)++c[i][a[h]>>shift];
    std::array<U,bins+1> pos;
    U sum=0;
    for(int l=0;l<bins;l++){
      pos[l]=sum;
      for(int i=0;i<parts;i++){
        U x=c[i][l];c[i][l]=sum;sum+=x;
      }
    }
    pos[bins]=sum;require(sum==a.size());
    #pragma omp parallel for
    for(int i=0;i<parts;i++){
      std::array<std::array<D,8>,bins> buf;
      std::array<U,bins> fill{};
      for(U h=start(i);h<start(i+1);h++){
        U l=a[h]>>shift;
        buf[l][fill[l]++]=a[h];
        if(fill[l]==8){
          std::copy_n(buf[l].data(),8,b.data()+c[i][l]);
          c[i][l]+=8;fill[l]=0;
        }
      }
      for(int l=0;l<bins;l++)if(fill[l])
        std::copy_n(buf[l].data(),fill[l],b.data()+c[i][l]);
    }
    a.swap(b);List().swap(b);
    #pragma omp parallel for schedule(dynamic)
    for(int l=0;l<bins;l++)std::sort(a.begin()+pos[l],a.begin()+pos[l+1]);
  }
  List leaf(int h)const{
    List a;
    for(D i=0;i<leaves[h].size();++i)
      a.push_back(tail(leaves[h][i].low+guard/2,i,16));
    std::sort(a.begin(),a.end());return a;
  }
  List build(int level,int node)const{
    if(!level)return leaf(node);
    List left=build(level-1,2*node),right=build(level-1,2*node+1);
    I old=level==1?guard/2:level==2?r1:r2;
    I rad=level==1?r1:level==2?r2:r3;
    // Leaves carry a mask. At the first two joins concatenate the masks
    // (31 and 62 bits). At the third join reconstruct the exact values.
    int from=level==1?16:level==2?31:62;
    int to=level==1?31:level==2?62:73;
    constexpr int parts=24;
    std::array<U,parts+1> count{};
    List v;
    for(int pass=0;pass<2;pass++){
      #pragma omp parallel for schedule(dynamic)
      for(int h=0;h<parts;h++){
        U at=pass?count[h]:0;
        for(int wrap=level==1?-1:0;wrap<=(level==1?1:0);++wrap){
          U r=right.size(),end=r;
          U l=left.size()*h/parts,stop=left.size()*(h+1)/parts;
          if(l==stop)continue;
          I init=I(left[l]>>from)-old-wrap*guard;
          auto find=[&](I x){return U(std::lower_bound(right.begin(),right.end(),D(std::max(I(0),x+old))<<from)-right.begin());};
          r=find(-rad-init);end=find(rad+1-init);
          for(;l<stop;l++){
            I x=I(left[l]>>from)-old-wrap*guard;
            while(r&&I(right[r-1]>>from)-old+x>=-rad)--r;
            while(end&&I(right[end-1]>>from)-old+x>rad)--end;
            if(!pass){at+=end-r;continue;}
            if(end==r)continue;
            if(level==1){
              for(U z=r;z<end;z++){
                U id=(U(left[l])&65535)*65536+(U(right[z])&65535);
                v[at++]=tail(x+I(right[z]>>from)-old+rad,id,to);
              }
            }else if(level==2){
              for(U z=r;z<end;z++){
                W id=(W(left[l])&0x7fffffffu)<<31|(W(right[z])&0x7fffffffu);
                v[at++]=tail(x+I(right[z]>>from)-old+rad,id,to);
              }
            }else{
              Value a=from_second(left[l],node*2);
              for(U z=r;z<end;z++){
                Value b=from_second(right[z],node*2+1);
                Value s=add(a,b);
                if(s.low!=x+I(right[z]>>from)-old)std::abort();
                v[at++]=tail(s.low+rad,code(s),to);
              }
            }
          }
        }
        if(!pass)count[h+1]=at;
        else if(count[h+1]!=at)std::abort();
      }
      if(!pass){
        for(int h=0;h<parts;h++)count[h+1]+=count[h];
        require(count[parts]<1200000000);
        v.resize(count[parts]);
      }
    }
    List().swap(left);List().swap(right);
    sort_list(v,tail(2*rad,(D(1)<<to)-1,to));
    std::cerr<<level<<" "<<node<<" "<<v.size()<<" "<<omp_get_wtime()<<std::endl;
    return v;
  }

  void half(int n)const{
    List a=build(3,n);
    FILE *f=std::fopen((std::to_string(j)+"-"+std::to_string(n)).c_str(),"wb");require(f);
    std::vector<U> fields;
    for(D x:a){
      Value v=decode(x,r3);
      require(v.low>=-r3 && v.low<=r3 && r3*2<(I(1)<<30) && v.high<m && v.slope<p);
      // The top bit in the key word carries bit 64 of the high limb.
      fields.push_back(U(v.low+r3));
      fields.push_back(U(v.high));
      fields.push_back(U(v.high>>32));
      fields[fields.size()-3]|=U(v.high>>64)<<31;
      if(j==2)fields.push_back(v.slope);
      if(fields.size()>=65536){
        require(std::fwrite(fields.data(),4,fields.size(),f)==fields.size());
        fields.clear();
      }
    }
    require(std::fwrite(fields.data(),4,fields.size(),f)==fields.size());
    require(!std::fclose(f));
  }
};
}
int main(int argc,char**argv){
  require(argc==3);
  int layer=std::stoi(argv[1]),side=std::stoi(argv[2]);
  require((layer==1||layer==2)&&(side==0||side==1));
  Search(layer).half(side);
}
