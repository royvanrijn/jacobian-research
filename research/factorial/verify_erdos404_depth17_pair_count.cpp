// Count all root pairs preserving three further digits and check the
// size obstruction for the literal depth-seventeen lists at depth eighteen.
#include <cstdint>
#include <vector>
#include <iostream>
#include <cstdio>
#include <stdexcept>
#include <algorithm>
using W=uint64_t;
using U=uint32_t;
constexpr W p=257,k=p*p*p,m=k*k*p;
void require(bool ok){if(!ok)throw std::runtime_error("invalid input");}
int main(int argc,char** argv){
    require(argc==3);
    std::vector<W> counts(k),data(1u<<19);
    std::vector<unsigned char> slopes(data.size());
    W pairs=0;
    for(int j:{2,1}){
        auto f=std::fopen(argv[j],"rb");require(f);
        W n=j==2?668550612ull:4141390730ull;
        while(n){
            W size=std::min(n,W(data.size()));
            require(std::fread(data.data(),8,size,f)==size);
            if(j==2)require(std::fread(slopes.data(),1,size,f)==size);
            for(W i=0;i<size;++i){
                W z=data[i];
                if(j==2){
                    require(slopes[i]+256*(z>>63)<p);
                    z&=(W(1)<<63)-1;
                }
                require(z<m);
                if(j==2)++counts[(m-z)%k];
                else pairs+=counts[z%k];
            }
            n-=size;
        }
        require(std::fgetc(f)==EOF&&!std::ferror(f));
        require(std::fclose(f)==0);
    }
    std::cout<<"pairs "<<pairs<<" versus "<<k*p*p<<std::endl;
    require(pairs<k*p*p);
}
