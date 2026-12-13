// For each signed pair count distinct digits of masks permitting BOTH edits.
#include <array>
#include <bit>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>
#include <omp.h>
using U=std::uint64_t;
using Bits=U __attribute__((vector_size(64)));
constexpr int p=257;
void check(bool x){if(!x)throw std::runtime_error("invalid input");}
struct Point {
    std::array<U,4> left;
    Bits right;
    int a,b;
};
using Row=std::vector<Point>;
struct Result {
    Bits allowed[512];
    Result(){for(auto& x:allowed)x=~Bits{};}
};
using Mask=std::array<unsigned char,257>;

// A column represents one of 256 possible signed sites in either orientation.
Bits enough(Bits* a){
    Bits c[9]{};
    for(int y=0;y<p;y++){
        Bits digit=a[y];
        for(int i=0;i<9 && (1<<i)<=y+1;i++){
            Bits tmp=c[i]&digit;
            c[i]^=digit;
            digit=tmp;
        }
    }
    // 116 = 64 + 32 + 16 + 4
    return c[8]|c[7]|(c[6]&c[5]&c[4]&(c[3]|c[2]));
}
// One bit per sign of each right site, with eight padding bits per
// half. A bit can enter a digit only from a mask also having the
// prescribed left bit. Union within a digit before applying the count.
void screen(const Row& row,Result& res){
    alignas(64) Bits by_digit[2][p];
    std::vector<int> y(row.size());
    for(int v=0;v<p;v++){
        for(unsigned t=0;t<row.size();t++) y[t]=(row[t].a+v*row[t].b)%p;
        for(int i=0;i<248;i++){
            std::memset(by_digit,0,sizeof(by_digit));
            for(unsigned t=0;t<row.size();t++){
                auto& w=row[t];
                by_digit[(w.left[i/64]>>(i%64))&1][y[t]] |= w.right;
            }
            for(int bit=0;bit<2;bit++) res.allowed[i+256*bit]&=enough(by_digit[bit]);
        }
    }
}
struct Data{int a,b,idx;};
using Source=std::array<std::vector<Data>,p>;
constexpr int anchor[]={4,9,43,115,143,165,199,211,234};
constexpr int count=322382;
std::vector<int> offsets(){
    std::vector<int> out;
    for(int k=0;k<p;k++){
        bool valid=true;
        for(int i:anchor)if(k==i)valid=false;
        if(valid)out.push_back(k);
    }
    check(out.size()==248);
    return out;
}
static const auto sites=offsets();
int position(int layer,int col){return (10-layer)*p+sites.at(col%256);}
int bit(const Mask& mask,int i){return (mask[i/8]>>(i%8))&1;}
int verify(const std::vector<Mask>&masks,const Source& points,int l,int r){
    std::vector<Result> local(omp_get_max_threads());
    #pragma omp parallel for schedule(dynamic)
    for(int j=0;j<p;j++){
        Row row;
        for(auto q:points[j]){
            auto &m=masks.at(q.idx);
            Point w{};
            for(int k=0;k<248;k++){
                if(bit(m,position(l,k)))w.left[k/64]|=U(1)<<(k%64);
                w.right[k/64+bit(m,position(r,k))*4]|=U(1)<<(k%64);
            }
            w.a=q.a;w.b=q.b;row.push_back(w);
        }
        screen(row,local[omp_get_thread_num()]);
    }
    Result global;
    for(auto &s:local)for(int k=0;k<512;k++)global.allowed[k]&=s.allowed[k];
    int total=0,lost=0;
    for(int k=0;k<512;k++)if(k%256<248){
        for(int h=0;h<512;h++)if(h%256<248&&(l!=r||h%256>k%256)){
            if(global.allowed[k][h/64]>>(h%64)&1)total++;
            else {
                if(lost++<5)std::cerr<<"lost "<<l<<" "<<r<<" "<<(k<256?1:-1)*(1+position(l,k))<<" "<<(h<256?1:-1)*(1+position(r,h))<<"\n";
            }
        }
    }
    std::cout<<l<<" "<<r<<" "<<total<<" "<<lost<<std::endl;
    check(lost==0 && total==(l==r?122512:246016));
    return total;
}
int main(int argc,char**argv){
    check(argc==2);
    static_assert(std::endian::native==std::endian::little);
    std::ifstream in(std::string(argv[1])+"/paired.bin",std::ios::binary);
    std::vector<Mask> masks(count);
    Source rows;
    for(int i=0;i<count;i++){
        std::uint16_t entry[3];
        check(bool(in.read(reinterpret_cast<char*>(entry),6)));
        check(bool(in.read(reinterpret_cast<char*>(masks[i].data()),257)));
        auto [z,a,b]=entry;
        check(z<p&&a<p&&b<p);
        rows[z].push_back({a,b,i});
    }
    check(in.peek()==EOF);
    for(const auto& row:rows) check(row.size()>=1146&&row.size()<=1349);
    int total=0;
    for(int l=10;l>=3;--l)
        for(int r=l;r>=3;--r)
            total+=verify(masks,rows,l,r);
    check(total==7868544);
    std::cout<<"certified signed pairs "<<total<<std::endl;
}
