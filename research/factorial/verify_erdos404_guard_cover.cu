// Verify each of the 257 slices of the five-digit payment separately.
#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#include <cuda_runtime.h>

using U=uint32_t;
using W=uint64_t;
constexpr U p=257;
constexpr W m=W(p)*p*p*p;
constexpr U words=(m+31)/32;
void require(bool ok,const char* msg){if(!ok)throw std::runtime_error(msg);}
void check(cudaError_t x){require(x==cudaSuccess,cudaGetErrorString(x));}

template<class T> struct Buffer{
    T *a;
    explicit Buffer(size_t size){check(cudaMalloc(&a,size*sizeof(T)));}
    explicit Buffer(const std::vector<T>& data):Buffer(data.size()){
        check(cudaMemcpy(a,data.data(),data.size()*sizeof(T),cudaMemcpyHostToDevice));
    }
    Buffer(const Buffer&)=delete;
    ~Buffer(){cudaFree(a);}
};

// One warp per left summand. The right entries are grouped by their low digit.
__global__ void mark(const W* left,U n,const U* starts,const W* right,U d,U* bits){
    U i=(blockIdx.x*blockDim.x+threadIdx.x)/32;
    if(i>=n)return;
    W x=left[i];
    U low=x%p, key=d+(low>d?p:0)-low;
    W high=x/p+(low>d);
    for(U j=starts[key]+threadIdx.x%32;j<starts[key+1];j+=32){
        W z=high+right[j];
        if(z>=m)z-=m;
        atomicOr(bits+(z>>5),1u<<(z&31));
    }
}

// Pull back a consecutive word under translation modulo m. The final
// partial word has one valid bit because p^4 is 1 modulo 32.
__device__ U rotated(const U* bits,W x){
    U i=x>>5, b=x&31;
    U z=bits[i]>>b;
    if(b&&i+1<words)z|=bits[i+1]<<(32-b);
    if(x+32>m)z|=bits[0]<<U(m-x);
    return z;
}
__global__ void cover(const U* bits,const W* shifts,U n,W* errors){
    U i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=words)return;
    W start=W(32)*i;
    U missing=i==words-1?1u:~0u;
    for(U k=0;k<n&&missing;k++){
        W x=start+(start<shifts[k]?m:0)-shifts[k];
        missing&=~rotated(bits,x);
    }
    if(missing)atomicAdd(reinterpret_cast<unsigned long long*>(errors),
                         static_cast<unsigned long long>(__popc(missing)));
}

std::vector<W> load(const std::string& path,U n,W bound){
    std::ifstream in(path,std::ios::binary);
    std::vector<W> data(n);
    require(bool(in.read(reinterpret_cast<char*>(data.data()),n*sizeof(W)))&&in.peek()==EOF,"length");
    for(W x:data)require(x<bound,"range");
    return data;
}

void verify(const std::string& dir,U j,U n,U k){
    auto a=load(dir+std::to_string(j),n,p*m),b=load(dir+std::to_string(j+1),k,p*m);
    auto h=load(dir+std::to_string(j+3),160,m);
    std::vector<W> right(k);
    std::vector<U> starts(p+1);
    for(W y:b)++starts[y%p+1];
    for(U i=0;i<p;i++)starts[i+1]+=starts[i];
    auto pos=starts;
    for(W y:b)right[pos[y%p]++]=y/p;
    Buffer<W> l(a),r(right),shifts(h),errors(1);
    Buffer<U> s(starts),bits(words);
    check(cudaMemset(errors.a,0,sizeof(W)));
    for(U d=0;d<p;++d){
        check(cudaMemset(bits.a,0,words*sizeof(U)));
        mark<<<(n+7)/8,256>>>(l.a,n,s.a,r.a,d,bits.a);
        check(cudaGetLastError());
        cover<<<(words+255)/256,256>>>(bits.a,shifts.a,h.size(),errors.a);
        check(cudaGetLastError());
        if(d%32==0||d==p-1){
            W total=0;
            check(cudaMemcpy(&total,errors.a,sizeof(W),cudaMemcpyDeviceToHost));
            std::cout<<"layers "<<j<<" to "<<j+3<<" through "<<d
                     <<" requests "<<m*(d+1)<<" missed "<<total<<std::endl;
            require(total==0,"missing shifts");
        }
    }
}

int main(int argc,char** argv)try{
    static_assert(std::endian::native==std::endian::little&&m%32==1);
    require(argc==2,"pass directory of decoded masks");
    std::string dir=std::string(argv[1])+"/test";
    verify(dir,3,2008871,145355);
    verify(dir,7,2011362,145352);
}catch(const std::exception& e){std::cerr<<e.what()<<std::endl;return 1;}
