// Verify the two four-digit sumsets and the 37-site terminal base.
#include "erdos404_cyclic_subset_bits.hpp"

#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#include <cuda_runtime.h>

namespace {
using U=std::uint32_t;
using W=erdos404::Word;
constexpr U p=257,m=p*p,words=(m+31)/32;
constexpr W order=W(m)*m;
void require(bool ok,const char* msg){if(!ok)throw std::runtime_error(msg);}
void check(cudaError_t x){require(x==cudaSuccess,cudaGetErrorString(x));}
struct Buffer {
    U* data;
    explicit Buffer(const std::vector<U>& v){
        check(cudaMalloc(&data,v.size()*sizeof(U)));
        check(cudaMemcpy(data,v.data(),v.size()*sizeof(U),cudaMemcpyHostToDevice));
    }
    Buffer(const Buffer&)=delete;
    ~Buffer(){cudaFree(data);}
};
// Fix one low label per block. Bucket the right-hand summands by their low
// digits, and compute the high sum with its actual wrap at the low cutoff.
__global__ void sumset(const U* left,U n,const U* starts,const U* right,U* counts){
    __shared__ U bits[words];
    U target=blockIdx.x;
    for(U i=threadIdx.x;i<words;i+=blockDim.x)bits[i]=0;
    __syncthreads();
    for(U i=threadIdx.x;i<n;i+=blockDim.x){
        U x=left[2*i],high=left[2*i+1]+(x>target);
        U key=target+(x>target?m:0)-x;
        U end=starts[key+1];
        for(U j=starts[key];j<end;++j){
            U z=high+right[j];
            if(z>=m)z-=m;
            atomicOr(bits+z/32,1u<<(z%32));
        }
    }
    __syncthreads();
    for(U i=threadIdx.x;i<words;i+=blockDim.x){
        U full=i==words-1?1u:~0u;
        U holes=full&~bits[i];
        if(holes)atomicAdd(counts+target,__popc(holes));
    }
}

std::vector<W> load(const std::string& path,U n){
    std::ifstream in(path,std::ios::binary);
    std::vector<W> values(n);
    require(bool(in.read(reinterpret_cast<char*>(values.data()),n*sizeof(W))) && in.peek()==EOF,
            "wrong length");
    for(W x:values)require(x<order,"invalid residue");
    return values;
}
void verify(const std::vector<W>& a,const std::vector<W>& b){
    std::vector<U> left,starts(m+1),right(b.size()),zeros(m),counts(m);
    for(W x:a){left.push_back(x%m);left.push_back(x/m);}
    for(W x:b)++starts[x%m+1];
    for(U i=0;i<m;++i)starts[i+1]+=starts[i];
    auto pos=starts;
    for(W x:b)right[pos[x%m]++]=x/m;
    Buffer l(left),s(starts),r(right),out(zeros);
    sumset<<<m,512>>>(l.data,a.size(),s.data,r.data,out.data);
    check(cudaGetLastError());
    check(cudaMemcpy(counts.data(),out.data,m*sizeof(U),cudaMemcpyDeviceToHost));
    W missing=0;
    for(U count:counts)missing+=count;
    std::cout<<a.size()<<" x "<<b.size()<<" target count "<<order<<" missing "<<missing<<std::endl;
    require(!missing,"incomplete projection");
}
}
int main(int argc,char** argv)try{
    static_assert(std::endian::native==std::endian::little && m%32==1);
    require(argc==2,"expected directory of verified point files");
    std::string prefix=std::string(argv[1])+"/points";
    verify(load(prefix+"8",400000),load(prefix+"7",400000));
    verify(load(prefix+"4",140000),load(prefix+"1",950000));
    std::vector<W> weights{1};
    for(W j=1;j<37;++j)weights.push_back(order-weights.back()*(p-j)%order);
    auto count=erdos404::first_complete(weights,order);
    std::cout<<"terminal prefix "<<count<<std::endl;
    require(count==37,"terminal prefix");
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
