// Generate the two terminal catalogues at p=257 and depth 17.
// Each retained record is a sum on disjoint children of the list tree.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <vector>
#include <omp.h>
namespace {
using U=uint32_t;
using W=uint64_t;
using D=unsigned __int128;
using I=__int128;
constexpr W p=257;
constexpr D power(int n){D a=1;while(n--)a*=p;return a;}
constexpr W m=power(7), k=power(3);
constexpr U anchors[]={4,9,43,115,143,165,199,211,234};
void require(bool ok){if(!ok)throw std::runtime_error("range or count");}
struct Value {I low; W high; U slope;};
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
    r1=guard>>(j==1?6:4);r2=guard>>31;
    r3=j==1?guard>>57:(guard>>60)*13/10;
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
    for(int h=0;h<16;++h){
      auto &v=leaves[h];v.push_back({0,0,0});
      int first=31*(h/2)+15*(h%2);
      for(int b=0;b<15+h%2;b++)for(int l=0;l<(1<<b);++l)
        v.push_back(add(v[l],w[first+b]));
    }
  }
  using List=std::vector<D>;
  static constexpr D mask=(D(1)<<65)-1;
  static D tail(D key,D payload,int bits){
    if(key>> (128-bits) || payload>>bits)std::abort();
    return (key<<bits)|payload;
  }
  static D code(Value a){return D(a.high)*p+a.slope;}
  static Value decode(D entry,I rad){
    D bits=entry&mask;
    return {I(entry>>65)-rad,W(bits/p),U(bits%p)};
  }
  Value from_first(D entry,int node)const{
    U pair=U(entry)&0x7fffffffu;
    return add(leaves[2*node][pair>>16],leaves[2*node+1][pair&65535]);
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
    int from=level==1?16:level==2?31:65;
    int to=level==1?31:65;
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
            }else{
              Value a=level==2?from_first(left[l],node*2):decode(left[l],old);
              for(U z=r;z<end;z++){
                Value b=level==2?from_first(right[z],node*2+1):decode(right[z],old);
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
        require(count[parts]<1000000000);
        v.resize(count[parts]);
      }
    }
    List().swap(left);List().swap(right);
    sort_list(v,tail(2*rad,(D(1)<<to)-1,to));
    std::cerr<<level<<" "<<node<<" "<<v.size()<<" "<<omp_get_wtime()<<std::endl;
    return v;
  }
  void run(const char *file)const{
    List a=build(3,0),b=build(3,1);
    FILE *f=std::fopen(file,"wb");require(f);
    // Convert layer two to units of (N-p)! / p at the shared guard.
    W unit=m-1;
    for(U i=1;i<p;i++)unit=D(unit)*(m-2*p+i)%m;
    W inverse=1;
    if(j==2)for(W h=m-m/p-1;h;h>>=1){
      if(h&1)inverse=D(inverse)*unit%m;
      unit=D(unit)*unit%m;
    }
    W total=0;
    constexpr U block=1u<<19;
    std::vector<W> values(block);
    std::vector<uint8_t> slopes(block);
    U n=0;
    auto flush=[&](){
      require(std::fwrite(values.data(),8,n,f)==n);
      if(j==2)require(std::fwrite(slopes.data(),1,n,f)==n);
      n=0;
    };
    U l=0,r=b.size();
    while(l<a.size()&&r){
      auto x=I(a[l]>>65), y=I(b[r-1]>>65);
      I sum=x+y-2*r3;
      if(sum<0){++l;continue;}
      if(sum>0){--r;continue;}
      U i=l,h=r;
      while(l<a.size()&&I(a[l]>>65)==x)++l;
      while(r&&I(b[r-1]>>65)==y)--r;
      for(;i<l;++i)for(U s=r;s<h;++s){
        auto v=add(decode(a[i],r3),decode(b[s],r3));
        require(v.low==0);
        U slope=v.slope*(inverse%p)%p;
        W z=D(v.high)*inverse%m;
        values[n]=z | (W(slope>>8)<<63);
        slopes[n]=slope&255;
        ++total;
        if(++n==block)flush();
      }
    }
    flush();require(!std::fclose(f));
    std::cerr<<"records "<<total<<std::endl;
  }
};
}
int main(int argc,char**argv){
  require(argc==3);
  int layer=std::stoi(argv[1]);require(layer==1||layer==2);
  Search(layer).run(argv[2]);
}
