// Repack by matching guard and then by the next three digits.
#include <algorithm>
#include <array>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#include <omp.h>
namespace {
using U=uint32_t;
using W=uint64_t;
constexpr U p=257,k=p*p*p,block=1<<19,bits=12,nkeys=1<<bits,bins=(k+nkeys-1)/nkeys;
constexpr W m=W(k)*k*p;
void check(bool valid){if(!valid)throw std::runtime_error("invalid input or output");}
void repack(int j,const std::string& dir){
    W total=j==1?4141390730ull:668550612ull;
    std::vector<std::vector<W>> groups(bins);
    for(auto &g:groups)g.reserve(total/bins*105/100);
    auto f=std::fopen((dir+"/z"+std::to_string(j)).c_str(),"rb");check(f);
    std::vector<W> data(block);
    std::vector<unsigned char> extra(block);
    for(W i=0;i<total;i+=block){
        W n=std::min(total-i,W(block));
        check(std::fread(data.data(),8,n,f)==n);
        if(j==2)check(std::fread(extra.data(),1,n,f)==n);
        for(U t=0;t<n;t++){
            W z=data[t];
            U b=extra[t]+256*(z>>63);
            z&=(W(1)<<63)-1;
            check(z<m&&b<p&&(j==2||!b));
            U a=z%k,x=z/k%k,y=z/k/k;
            if(j==2&&a){a=k-a;++y;}
            groups[a>>bits].push_back((W(a&(nkeys-1))<<43)+(W(x)<<18)+(y<<9)+b);
        }
    }
    check(std::fgetc(f)==EOF&&!std::ferror(f));check(!std::fclose(f));
    std::cerr<<"bucketed layer "<<j<<" "<<omp_get_wtime()<<std::endl;
    std::vector<U> pos(k+1);
    #pragma omp parallel for schedule(dynamic)
    for(U i=0;i<bins;i++){
        auto &g=groups[i];
        std::array<U,nkeys+1> cursor{};
        for(W z:g)++cursor[(z>>43)+1];
        for(U h=1;h<=nkeys;h++)cursor[h]+=cursor[h-1];
        std::vector<W> tmp(g.size());
        for(W z:g)tmp[cursor[z>>43]++]=z&((W(1)<<43)-1);
        U first=0;
        for(U h=0;h<nkeys && i*nkeys+h<k;h++){
            U last=cursor[h];
            pos[i*nkeys+h+1]=last-first;
            std::sort(tmp.begin()+first,tmp.begin()+last);
            first=last;
        }
        if(first!=g.size())std::abort();
        g.swap(tmp);
    }
    for(U t=1;t<=k;t++)pos[t]+=pos[t-1];
    check(pos[k]==total);
    auto out=std::fopen((dir+"/packed"+std::to_string(j)).c_str(),"wb");check(out);
    check(std::fwrite(pos.data(),4,pos.size(),out)==pos.size());
    for(const auto& g:groups)check(std::fwrite(g.data(),8,g.size(),out)==g.size());
    check(!std::fclose(out));
    std::cerr<<"packed layer "<<j<<" "<<omp_get_wtime()<<std::endl;
}
}
int main(int argc,char**argv){
    check(argc==2);
    for(int j:{2,1})repack(j,argv[1]);
}
