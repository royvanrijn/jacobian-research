// Input is the output of verify_erdos404_terminal_lattice.py.
// Given certified lower diagonal entries and approximations to the unit
// lower triangular factor, exclude every nonzero vector below the cutoff.
#include <cstdint>
#include <cstdlib>
#include <iostream>
using I = int64_t;
constexpr int n=79;
constexpr I U=I(1)<<32;
constexpr I G=I(1)<<23;
struct Search {
    I diag[n], mu[n][n], z[n]={};
    uint64_t nodes=0;
    void visit(int i,I remaining,I size) {
        ++nodes;
        // This check also bounds every term of the next dot product.
        if(size>10000000) std::abort();
        if(i<0) {
            if(size) std::abort();
            return;
        }
        I c=0;
        for(int k=i+1;k<n;++k) c-=mu[i][k]*z[k];
        I f=c/U-(c%U<0);
        // Before the first nonzero coefficient we may choose its sign.
        for(int sign: {1,-1}) {
            if(!size && sign==-1) continue;
            I v=!size ? 0 : f+(sign==1);
            for(;;v+=sign) {
                I distance=std::abs(v*U-c);
                // Subtract one unit of center error per unit of coefficient.
                I low=distance>size ? (distance-size)>>18 : 0;
                if(low>=(8<<14)) break;
                I pay=(diag[i]*low*low)>>28;
                if(pay>=remaining) break;
                z[i]=v;
                visit(i-1,remaining-pay,size+std::abs(v));
            }
        }
    }
};
int main(){
    static Search data[48];
    I radii[48];
    for(int id=0;id<48;++id){
        Search &s=data[id];
        I &r=radii[id];
        if(!(std::cin>>r) || r<1 || r>3*G) return 2;
        for(int i=0;i<n;++i){
            if(!(std::cin>>s.diag[i]) || s.diag[i]<G/16 || s.diag[i]>32*G) return 2;
            for(int j=0;j<i;++j){
                I v;
                if(!(std::cin>>v)||v < -U || v>U) return 2;
                s.mu[j][i]=v;
            }
        }
    }
    std::cin>>std::ws;
    if(!std::cin.eof()) return 2;
    uint64_t total=0;
    #pragma omp parallel for schedule(dynamic,1) reduction(+:total)
    for(int id=0;id<48;++id){
        data[id].visit(n-1,radii[id],0);
        total+=data[id].nodes;
    }
    std::cout<<"certified 48 blocks, nodes "<<total<<std::endl;
}
