// The fifth digit of sums on layers 3 and 4 must vary above every
// four-digit request. Different colours of that digit suffice.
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
using W=std::uint64_t;
constexpr U p=257,m=p*p,words=(m+5)/6;
constexpr W order=W(m)*m*p;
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
            U z=high+right[j],a=z%m,colour=(z/m)%p%5;
            atomicOr(bits+a/6,1u<<(5*(a%6)+colour));
        }
    }
    __syncthreads();
    for(U i=threadIdx.x;i<m;i+=blockDim.x){
        U colours=(bits[i/6]>>(5*(i%6)))&31;
        if(__popc(colours)<2)atomicAdd(counts+target,1u);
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
    std::cout<<a.size()<<" x "<<b.size()<<" target count "<<order/p
             <<" fewer than two colours "<<missing<<std::endl;
    require(!missing,"missing alternative carry");
}
}
int main(int argc,char** argv)try{
    static_assert(std::endian::native==std::endian::little);
    require(argc==2,"expected directory of verified point files");
    std::string prefix=std::string(argv[1])+"/extra";
    verify(load(prefix+"3",1100000),load(prefix+"4",140000));
}catch(const std::exception& e){std::cerr<<e.what()<<std::endl;return 1;}
