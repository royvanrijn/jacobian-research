// Audit the rows touched by the unshifted key-zero bucket. Discard
// that bucket entirely and compute the true factorial shifts from
// nonzero keys by integer division, independently of the bitmap join.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#include <omp.h>
namespace {
using U=std::uint32_t;
using W=std::uint64_t;
constexpr U p=257,k=p*p*p,r=p*p,words=(r+31)/32;
constexpr W m=W(k)*k*p;
constexpr U suspect=12766117;
void check(bool valid){if(!valid)throw std::runtime_error("audit failed");}
struct Reader {
    FILE *f;
    std::vector<U> pos;
    std::vector<W> data;
    Reader(const std::string& dir,U j):pos(k+1){
        f=std::fopen((dir+"/packed"+std::to_string(j)).c_str(),"rb");check(f!=nullptr);
        check(std::fread(pos.data(),4,k+1,f)==k+1);
        check(pos[0]==0&&std::is_sorted(pos.begin(),pos.end()));
        check(pos[k]==(j==1?4141390730ull:668550612ull));
    }
    void read(U first,U last){
        data.resize(pos[last]-pos[first]);
        check(std::fread(data.data(),8,data.size(),f)==data.size());
    }
    void finish(){check(std::fgetc(f)==EOF&&!std::ferror(f));check(std::fclose(f)==0);}
};
}
int main(int argc,char**argv)try{
    check(argc==2);
    Reader a(argv[1],1),b(argv[1],2);
    std::vector<U> bad(k),row;
    auto mark=[&](U x){
        if(!bad[x]){row.push_back(x);bad[x]=row.size();}
    };
    a.read(0,1);b.read(0,1);
    check(a.data.size()==252&&b.data.size()==41);
    // Without a carry these pairs were included in encoded row x.
    // The true row that must be rechecked is x+1 modulo k.
    for(W i:a.data)for(W j:b.data)mark(((i>>18)+(j>>18)+1)%k);
    std::cout<<"zero-bucket rows "<<row.size()<<std::endl;
    check(!bad[suspect+1]);mark(suspect+1);
    std::vector<U> table(row.size()*words);
    std::vector<W> mask((k+63)/64);
    for(U x:row)mask[x/64]|=W(1)<<(x%64);
    constexpr U step=32768;
    W pairs=0;
    for(U start=1;start<k;start+=step){
        U end=std::min(start+step,k);
        a.read(start,end);b.read(start,end);
        #pragma omp parallel for reduction(+:pairs) schedule(dynamic,128)
        for(U c=start;c<end;++c){
            U l=a.pos[c]-a.pos[start],h=a.pos[c+1]-a.pos[start];
            U s=b.pos[c]-b.pos[start],t=b.pos[c+1]-b.pos[start];
            pairs+=W(h-l)*(t-s);
            for(U j=s;j<t;++j){
                W y=b.data[j];
                U v=(y>>18)+1;
                for(U i=l;i<h;++i){
                    W x=a.data[i];
                    U z=(x>>18)+v;
                    if(z>=k)z-=k;
                    if(!((mask[z/64]>>(z%64))&1))continue;
                    W L=c+W(k)*((x>>18)+W(k)*((x>>9)&511));
                    W R=k-c+W(k)*((y>>18)+W(k)*(((y>>9)&511)-1));
                    if(!bad[z]||L>=m||R>=m||(L+R)%k||(L+R)/k%k!=z)std::abort();
                    U digit=(L+R)/k/k%p;
                    U at=digit+p*(y&511);
                    if(at>=r)std::abort();
                    __atomic_fetch_or(&table[W(bad[z]-1)*words+at/32],1u<<(at%32),__ATOMIC_RELAXED);
                }
            }
        }
        if((start-1)%(step*64)==0)std::cerr<<"through key "<<end-1<<" at "<<omp_get_wtime()<<std::endl;
    }
    a.finish();b.finish();
    check(pairs+252*41==163109912003ull);
    W holes=0;
    #pragma omp parallel for reduction(+:holes) schedule(dynamic)
    for(U i=0;i<row.size();++i){
        std::vector<U> points;
        for(U j=0;j<r;++j)
            if((table[W(i)*words+j/32]>>(j%32))&1)points.push_back(j);
        for(U v=0;v<p;++v){
            std::array<bool,p> seen{};
            U n=0;
            for(U j:points){
                U z=(j%p+v*(j/p))%p;
                n+=!seen[z];seen[z]=true;
                if(n==p)break;
            }
            if(n!=p){
                for(U z=0;z<p;++z)if(!seen[z]){
                    #pragma omp critical
                    std::cout<<"true row "<<row[i]<<" parameter "<<v<<" missing "<<z<<std::endl;
                }
                check(row[i]==suspect+1&&v==231);
                holes+=p-n;
            }
        }
    }
    std::cout<<"nonzero pairs "<<pairs<<" audited rows "<<row.size()<<" holes "<<holes<<std::endl;
    check(holes==1);
}catch(const std::exception& e){std::cerr<<e.what()<<std::endl;return 1;}
