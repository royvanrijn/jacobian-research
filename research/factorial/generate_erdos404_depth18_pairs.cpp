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
    r1=j==1?(guard>>5)*7/4:guard>>4;r2=guard>>31;
    r3=j==1?(guard>>57)*2/25:(guard>>60)*13/10;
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
  using List=std::vector<D>;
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
        require(count[parts]<1000000000);
        v.resize(count[parts]);
      }
    }
    List().swap(left);List().swap(right);
    sort_list(v,tail(2*rad,(D(1)<<to)-1,to));
    std::cerr<<level<<" "<<node<<" "<<v.size()<<" "<<omp_get_wtime()<<std::endl;
    return v;
  }

  // Sort right records by key. Each block of eight keys stores one
  // offset and eight four-bit multiplicities, checked before packing.
  void join(const char *file)const{
    List a=build(3,0),b=build(3,1);
    FILE *f=std::fopen(file,"rb");require(f);
    std::vector<W> idx(k/8+1);
    constexpr U block=1<<18;
    std::vector<std::array<W,2>> buf(block);
    std::vector<W> data;
    for(int pass=0;pass<2;pass++){
      W n=0;
      for(;;){
        U got=std::fread(buf.data(),sizeof(buf[0]),block,f);
        if(!got)break;
        n+=got;
        for(U i=0;i<got;i++){
          auto [key,value]=buf[i];
          require(key<k&&value<k*p);
          W &s=idx[key/8]; U t=(key%8)*4;
          if(!pass){
            require(((s>>t)&15)<15);
            s+=W(1)<<t;
          }else{
            U dest=s>>32;
            data.at(dest)=(value<<3)|(key%8);
            s+=W(1)<<32;
          }
        }
      }
      require(std::feof(f)&&n==668550612);
      if(!pass){
        W pos=0;
        for(W &s:idx){
          s|=pos<<32;
          for(int i=0;i<8;i++)pos+=(s>>(4*i))&15;
        }
        require(pos==n);
        data.resize(pos);
        std::rewind(f);
      }
    }
    require(!std::fclose(f));
    #pragma omp parallel for
    for(W i=0;i<idx.size();i++){
      U lo=i?idx[i-1]>>32:0,hi=idx[i]>>32;
      for(U x=lo+1;x<hi;x++){
        W v=data[x];U y=x;
        while(y>lo&&(data[y-1]&7)>(v&7)){
          data[y]=data[y-1];--y;
        }
        data[y]=v;
      }
    }
    std::cerr<<"index ready "<<omp_get_wtime()<<std::endl;
    constexpr U d=power(3),bins=(d+16383)/16384,parts=256;
    std::array<FILE*,bins> out;
    for(U i=0;i<bins;i++){
      out[i]=std::fopen(("rows"+std::to_string(i)).c_str(),"wb");
      require(out[i]);
    }
    struct Limbs {W low,high;};
    auto next=[](std::vector<Limbs>& dest,const List &v,U &pos,I key){
      dest.clear();
      while(pos<v.size()&&I(v[pos]>>73)==key){
        D z=(v[pos++]&mask)/p;
        dest.push_back({W(z%k),W(z/k)});
      }
    };
    auto start=[](const List &v,I x){
      return U(std::lower_bound(v.begin(),v.end(),D(x)<<73)-v.begin());
    };
    W roots=0,hits=0;
    #pragma omp parallel reduction(+:roots,hits)
    {
      std::vector<Limbs> left,right;
      std::array<std::vector<U>,bins> queue;
      auto flush=[&](U i){
        auto &v=queue[i];
        if(!v.empty())require(std::fwrite(v.data(),sizeof(U),v.size(),out[i])==v.size());
        v.clear();
      };
      #pragma omp for schedule(dynamic)
      for(U part=0;part<parts;part++){
        I first=(2*r3+1)*part/parts,stop=(2*r3+1)*(part+1)/parts;
        U l=start(a,first),end=start(b,2*r3-first+1);
        for(I x=first;x<stop;x++){
          I y=2*r3-x;
          next(left,a,l,x);
          while(end&&I(b[end-1]>>73)==y)--end;
          U r=end;next(right,b,r,y);
          roots+=W(left.size())*right.size();
          for(auto aa:left)for(auto bb:right){
            W sum=aa.low+bb.low;
            // Match the remaining four-digit guard. The right key is
            // -sum mod k, so the carry is ceil(sum/k), even at sum=k.
            W key=sum>k?2*k-sum:(sum?k-sum:0);
            W packed=idx[key/8];
            U tail=U(packed)>>(4*(key%8)),num=tail&15;
            if(!num)continue;
            // Sum the remaining base-16 digits including this one.
            U tot=(tail&0x0f0f0f0f)+((tail>>4)&0x0f0f0f0f);
            tot=(tot*0x01010101u)>>24;
            U offset=U(packed>>32)-tot;
            hits+=num;
            for(U h=offset;h<offset+num;h++){
              W z=data[h];if((z&7)!=(key%8))std::abort();
              z>>=3;
              W high=aa.high+bb.high+z/p+(sum>0)+(sum>k);
              if(high>=k)high-=k;
              if(high>=k)high-=k;
              U row=high%d,point=high/d+p*(z%p);
              U which=row>>14;
              queue[which].push_back(((row&16383)<<17)|point);
              if(queue[which].size()==2048)flush(which);
            }
          }
        }
        if(part%16==0)std::cerr<<"part "<<part<<" "<<omp_get_wtime()<<std::endl;
      }
      for(U i=0;i<bins;i++)flush(i);
    }
    for(auto g:out)require(!std::fclose(g));
    std::cerr<<"roots "<<roots<<" pairs "<<hits<<std::endl;
  }

  void run(const char *file)const{
    if(j==1)return join(file);
    List a=build(3,0),b=build(3,1);
    FILE *f=std::fopen(file,"wb");require(f);
    // Right list in units of p^10 (N-p)!. Use two limbs of base p^4.
    D omega=m-1;
    auto mul=[](D x,D y){
      return ((x%k)*(y%k)+(((x/k)*(y%k)+(x%k)*(y/k))%k)*k)%m;
    };
    for(U i=1;i<p;i++)omega=mul(omega,m-2*p+i);
    // Invert the unit by Euler, retaining all eight digits.
    D inv=1;
    for(D h=m-m/p-1;h;h>>=1){
      if(h&1)inv=mul(inv,omega);
      omega=mul(omega,omega);
    }
    require(j==2);
    W total=0;
    U l=0,r=b.size();
    while(l<a.size()&&r){
      auto x=I(a[l]>>73), y=I(b[r-1]>>73);
      I sum=x+y-2*r3;
      if(sum<0){++l;continue;}
      if(sum>0){--r;continue;}
      U i=l,h=r;
      while(l<a.size()&&I(a[l]>>73)==x)++l;
      while(r&&I(b[r-1]>>73)==y)--r;
      for(;i<l;++i)for(U s=r;s<h;++s){
        auto v=add(decode(a[i],r3),decode(b[s],r3));
        require(v.low==0);
        W slope=v.slope*(inv%p)%p;
        D z=mul(v.high,inv);
        W t[2]={W(z%k),W(z/k)*p+slope};
        require(std::fwrite(t,sizeof(W),2,f)==2);
        ++total;
      }
    }
    require(!std::fclose(f));
    std::cerr<<"records "<<total<<std::endl;
  }
};
}
int main(int argc,char**argv){
  require(argc==3);
  int layer=std::stoi(argv[1]);require(layer==1||layer==2);
  Search(layer).run(argv[2]);
}
