// Verify the five-digit payment on layers 3 to 6 at depth nineteen.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <vector>
#include <stdexcept>
#include <string>
#include <sys/mman.h>
#include <omp.h>
namespace {
using U=uint32_t;
using W=uint64_t;
using D=unsigned __int128;
constexpr W p=257,m=p*p*p*p*p;
constexpr W block=1ull<<35, cut=11*block;
W span,size,beginning,stop;
constexpr W scale=12111, origin=380945706194;
U use;
void check(bool v){if(!v)throw std::runtime_error("invalid input or count");}
using List=std::vector<W>;
std::array<List,p> left;
List right,shift;
void load(int j,U n){
    std::ifstream f("scaled"+std::to_string(j),std::ios::binary);
    W z;
    // Undo the stored factor 339 and apply the common unit scale.
    W inverse=1;
    while((inverse*339)%p!=1)++inverse;
    for(int k=0;k<3;++k)inverse=(D(inverse)*(2+340*m*p-339*inverse))%(m*p);
    check(inverse*339%(m*p)==1);
    W unit=inverse*scale%(m*p);
    for(U i=0;i<n;++i){
        check(bool(f.read((char*)&z,8))&&z<m*p);
        z=D(z)*unit%(m*p);
        if(j==3)left[z%p].push_back(z/p);
        else right.push_back((((z+p-1)/p)%m<<9)|((p-z%p)%p));
    }
    check(!f.read((char*)&z,1));
}
constexpr W step=1ull<<25;
W assign(W* out,W first,W len){
    W cnt=0;
    for(U j=0;j<use;j++){
        W item=right[j];
        const List& v=left[item&511];
        W b=item>>9;
        // The preimage of this target interval can wrap modulo m.
        W i=first+(first<b?m:0)-b;
        W until=i+len;
        W offset=0;
        for(;;){
            auto a=std::lower_bound(v.begin(),v.end(),i);
            W base=offset-i, stop=std::min(m,until);
            for(;a!=v.end()&&*a<stop;++a){
                W pos=base+*a;
                out[pos>>6]|=W(1)<<(pos&63);
                ++cnt;
            }
            if(until<=m)break;
            offset+=m-i;i=0;until-=m;
        }
    }
    return cnt;
}
bool repair(W target){
    for(U j=use;j<right.size();j++){
        W item=right[j];
        const List& v=left[item&511];
        W x=target+m-(item>>9);
        for(W s:shift){
            W key=x+(x<s?m:0)-s;
            if(key>=m)key-=m;
            if(std::binary_search(v.begin(),v.end(),key))return true;
        }
    }
    return false;
}
constexpr W batch=512;
void merge(W * __restrict word,const W * __restrict a,W n,U offset){
    if(offset){
        for(W j=0;j<n;j++)
            word[j]|=a[j]>>offset|a[j+1]<<(64-offset);
    }else{
        for(W j=0;j<n;j++)word[j]|=a[j];
    }
}
W cover(const W* data,W pos,W target,W width){
    alignas(64) W word[batch];
    W missing=0;
    std::fill_n(word,batch,0);
    for(W z:shift){
        W i=(pos+size-z)%size,hoff=i/64;
        W n=std::min(batch,(size-i)/64);
        merge(word,data+hoff,n,i&63);
        // Join the last partial word before the ring wraps to word zero.
        if(n<batch){
            if(i%64){
                word[n]|=data[size/64-1]>>(i%64)|data[0]<<(64-(i%64));
                ++n;
            }
            merge(word+n,data,batch-n,i&63);
        }
    }
    for(W j=0;j<batch&&64*j<width;j++){
        W h=~word[j];
        while(h){
            W delta=j*64+std::countr_zero(h);
            if(delta<width){
                check(repair(target+delta));++missing;
            }
            h&=h-1;
        }
    }
    return missing;
}
// Compare the actual ring reader with scalar addition at both ends of a
// circular bitmap, including offsets at the last bit and partial tails.
void controls(){
    size=4*64*batch;
    List data(size/64);
    W state=193;
    for(W& z:data){
        state=state*6364136223846793005ull+1;
        z=state;
    }
    W trials=0;
    for(W pos:{W(0),64*batch,3*64*batch}){
        for(W z:{W(0),W(1),W(9),W(63),W(64),W(65),size-1,size-64,64*batch-7,64*batch+2}){
            for(W width:{W(1),W(127),64*batch-13,64*batch}){
                shift={z};
                // Arrange exactly the queried bits. Removing one of them
                // must then enter repair, where the spare list is empty.
                auto dst=[=](W j){return (pos+j+size-z)%size;};
                for(W j=0;j<width;++j){
                    W i=dst(j);data[i/64]|=W(1)<<(i%64);
                }
                check(!cover(data.data(),pos,0,width));
                W h=dst(width-1);
                data[h/64]^=W(1)<<(h%64);
                bool rejected=false;
                try{cover(data.data(),pos,0,width);}
                catch(const std::runtime_error&){rejected=true;}
                check(rejected);
                ++trials;
            }
        }
    }
    // Compare scaled sums with low digit matches, including overflow and
    // wrap into a short output interval. Exercise both repair outcomes.
    const List L={0,1,2,p-1,p,m*p-1,(m-2)*p,65*p+1,19*p+200};
    const List R={0,1,p-1,p,m*p-1,(m-1)*p,128*p-1,57};
    for(W x:L)left[x%p].push_back(x/p);
    for(auto& col:left)std::sort(col.begin(),col.end());
    for(W y:R)right.push_back((((y+p-1)/p)%m<<9)|((p-y%p)%p));
    for(U split=0;split<=R.size();++split){
        use=split;
        shift={0,2,63,64,200};
        for(W first:{W(0),m-129,m-1}){
            constexpr W length=311;
            List expected(5,0),got(5,0);
            W count=0;
            for(W x:L)for(U j=0;j<use;++j){
                W y=R[j];
                if((x+y)%p)continue;
                W d=((x+y)/p+m-first)%m;
                if(d<length){expected[d/64]|=W(1)<<(d%64);++count;}
            }
            check(assign(got.data(),first,length)==count&&expected==got);
            for(W i=0;i<length;++i){
                W target=(first+i)%m;
                bool ok=false;
                for(W x:L)for(U j=use;j<R.size();++j)for(W s:shift)
                    if((x+R[j]+p*s)%(m*p)==p*target)ok=true;
                check(repair(target)==ok);
            }
        }
    }
    std::cout<<trials<<" ring cases, "<<trials<<" deliberate omissions, 27 joins, 8397 repair tests\n";
}
}
int main(int argc,char** argv){
    if(argc==1){controls();return 0;}
    check(argc==2);
    int part=std::stoi(argv[1]);
    check(part==1||part==2);
    beginning=part==1?0:cut;
    stop=part==1?cut:m;
    use=part==1?250000:420000;
    span=part==1?10*block:6*block;
    size=span+block;
    std::ifstream f("shifts99");
    W x;
    while(f>>x){
        check(x<m);
        W z=(x*scale+m-origin)%m;
        if(z<span)shift.push_back(z);
    }
    check(shift.size()==(part==1?99:61));
    std::sort(shift.begin(),shift.end());
    load(3,300823584);load(4,2470015);
    #pragma omp parallel for schedule(dynamic)
    for(int j=0;j<int(p);j++)std::sort(left[j].begin(),left[j].end());
    std::sort(right.begin(),right.begin()+use);
    std::cout<<"inputs ready "<<omp_get_wtime()<<std::endl;
    W* bits=(W*)mmap(nullptr,size/8,PROT_READ|PROT_WRITE,MAP_PRIVATE|MAP_ANONYMOUS,-1,0);
    check(bits!=MAP_FAILED);
    madvise(bits,size/8,MADV_HUGEPAGE);
    W hits=0,repairs=0;
    for(W a=0;a<span+stop-beginning;a+=block){
        W pos=a%size,start=(beginning+a+m-span)%m,len=std::min(block,span+stop-beginning-a);
        W count=0,miss=0;
        #pragma omp parallel for schedule(dynamic) reduction(+:count)
        for(W i=0;i<len;i+=step){
            W* buf=bits+(pos+i)/64;
            std::fill_n(buf,step/64,0);
            count+=assign(buf,(start+i)%m,std::min(step,len-i));
        }
        if(a>=span){
            // The preceding span bits are still present at this point.
            check(start+len<=stop);
            hits+=count;
            #pragma omp parallel for schedule(dynamic,64) reduction(+:miss)
            for(W j=0;j<len;j+=64*batch)
                miss+=cover(bits,pos+j,start+j,std::min(len-j,64*batch));
            repairs+=miss;
        }
        std::cout<<"block "<<a/block<<" pairs "<<count<<" repairs "<<miss<<" "<<omp_get_wtime()<<std::endl;
    }
    std::cout<<"total "<<hits<<" repaired "<<repairs<<std::endl;
}
