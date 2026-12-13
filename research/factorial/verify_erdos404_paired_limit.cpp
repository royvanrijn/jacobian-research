// Rule out all triples for the 116-digit test on the enlarged catalogue.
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
using U=std::uint64_t;
constexpr int p=257,n=1984;
using Plane=std::array<U,22>;
struct Data{int y,b;};
struct Row{
    std::array<Plane,n> bits{};
    std::array<int,n> cnt{};
    std::vector<Data> points;
};
void require(bool ok){if(!ok)throw std::runtime_error("invalid input");}
constexpr int anchor[]={4,9,43,115,143,165,199,211,234};
bool reserved(int k){return std::find(std::begin(anchor),std::end(anchor),k%p)!=std::end(anchor);}
std::vector<Row> rows(p);
void load(char* dir){
    std::ifstream in(std::string(dir)+"/paired.bin",std::ios::binary);
    for(int q=0;q<322382;q++){
        std::uint16_t entry[3];
        require(bool(in.read((char*)entry,6)));
        auto [z,a,b]=entry;
        require(a<p&&b<p&&z<p);
        unsigned char m[p];
        require(bool(in.read((char*)m,p)));
        Row& r=rows[z];
        int i=r.points.size();
        require(i<22*64);
        int j=0;
        for(int k=0;k<8*p;k++)if(!reserved(k)){
            if((m[k/8]>>(k%8))&1){
                r.bits[j][i/64]|=U(1)<<(i%64);
                r.cnt[j]++;
            }
            j++;
        }
        require(j==n);
        r.points.push_back({a,b});
    }
    require(in.peek()==EOF);
    for(const auto& row:rows)require(row.points.size()>=1146&&row.points.size()<=1349);
    std::stable_sort(rows.begin(),rows.end(),[](auto&x,auto&y){return x.points.size()<y.points.size();});
}
// A return value of 1 rules out a third site by cardinality.
// A return value of 2 uses the multiplicities of the actual digits.
// For either one the orientation of a subsequent site is unrestricted.
int obstruction(int i,int j,int start,int limit){
    int best=2000,t=0,sign=0;
    for(int a=start;a<limit;a++){
        auto &r=rows[a];int both=0;
        for(int k=0;k<22;k++)both+=std::popcount(r.bits[i][k]&r.bits[j][k]);
        int c[]={int(r.points.size())-r.cnt[i]-r.cnt[j]+both,r.cnt[i]-both,r.cnt[j]-both,both};
        for(int k=0;k<4;k++)if(c[k]<best){best=c[k];t=a;sign=k;}
        if(best<232)return 1;
    }
    auto&r=rows[t];
    // Only the smallest of four orientation classes is needed.
    require(0<=best&&best<=352);
    Data list[512];int length=0;
    for(int k=0;k<22;k++){
        U word=(sign&1?r.bits[i][k]:~r.bits[i][k])&(sign&2?r.bits[j][k]:~r.bits[j][k]);
        while(word){
            unsigned u=k*64+std::countr_zero(word);word&=word-1;
            if(u<r.points.size()){require(length<best);list[length++]=r.points[u];}
        }
    }
    require(length==best);
    for(int v=0;v<p;v++){
        int total=0;unsigned short c[p]{};
        for(int k=0;k<best;k++)total+=c[(list[k].y+v*list[k].b)%p]++<2;
        if(total<232)return 2;
    }
    return 0;
}
int main(int argc,char**argv){
    require(argc==2);load(argv[1]);constexpr int limit=48;
    int d0=0,d1=0,d2=0;
    #pragma omp parallel for reduction(+:d0,d1,d2) schedule(dynamic)
    for(int i=1;i<n;i++)for(int j=0;j<i;j++){
        int d=obstruction(i,j,0,limit); if(!d)d=obstruction(i,j,limit,2*limit);
        d0+=d==0;d1+=d==1;d2+=d==2;
    }
    require(d0==0&&d1==1920&&d2==1965216);
    std::cout<<d0<<" "<<d1<<" "<<d2<<std::endl;
}
