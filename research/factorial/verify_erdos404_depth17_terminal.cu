// Verify intervals of the p^3 rows in the depth-17 join. The two
// backends use the same zero-initialized bitmap of affine points.
#include <cuda_runtime.h>
#include <algorithm>
#include <bit>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <stdexcept>
#include <vector>
#include <omp.h>
namespace {
using U=uint32_t;
using W=uint64_t;
constexpr U p=257,k=p*p*p,r=p*p,words=(r+31)/32;
void check(bool ok){if(!ok)throw std::runtime_error("check failed");}
void gpu(cudaError_t v){if(v!=cudaSuccess)throw std::runtime_error(cudaGetErrorString(v));}
template<typename T> T *allocate(W n){
    T *a=nullptr;gpu(cudaMalloc(&a,n*sizeof(T)));return a;
}
struct Catalogue{
    std::vector<U> pos;
    std::vector<W> val;
    Catalogue(std::string dir,int layer):pos(k+1){
        FILE *f=std::fopen((dir+"/packed"+std::to_string(layer)).c_str(),"rb");check(f);
        check(std::fread(pos.data(),4,k+1,f)==k+1);
        check(pos[0]==0&&std::is_sorted(pos.begin(),pos.end()));
        check(pos[k]==(layer==1?4141390730ull:668550612ull));
        val.resize(pos[k]);
        check(std::fread(val.data(),8,val.size(),f)==val.size());
        check(std::fgetc(f)==EOF&&!std::ferror(f));check(!std::fclose(f));
        #pragma omp parallel for
        for(U a=0;a<k;a++){
            W prev=0;
            for(U j=pos[a];j<pos[a+1];j++){
                W z=val[j];
                if(z<prev||(z>>18)>=k||((z>>9)&511)>p||((z&511)>=(layer==1?1:p)))std::abort();
                prev=z;
            }
        }
        std::cerr<<"ready "<<layer<<" "<<omp_get_wtime()<<std::endl;
    }
};
__host__ __device__ U point(W x,W y,U carry){
    U z=((x>>9)&511)+((y>>9)&511)+carry;
    return (y&511)*p+z%p;
}
void host_join(const Catalogue& a,const Catalogue& b,U start,U rows,U *bits){
    #pragma omp parallel for schedule(dynamic,256)
    for(U c=0;c<k;++c){
        auto left=a.val.data()+a.pos[c],right=a.val.data()+a.pos[c+1];
        for(U j=b.pos[c];j<b.pos[c+1];j++){
            W y=b.val[j];U t=y>>18;
            for(U carry=0;carry<=1;carry++){
                U base=start+k*carry;
                if(base+rows<=t||base>=t+k)continue;
                W low=W(base>t?base-t:0)<<18;
                W high=W(base+rows-t)<<18;
                auto it=std::lower_bound(left,right,low);
                for(;it!=right&&*it<high;++it){
                    U row=(*it>>18)+t-base;
                    U pt=point(*it,y,carry);
                    __atomic_fetch_or(bits+W(row)*words+pt/32,1u<<(pt%32),__ATOMIC_RELAXED);
                }
            }
        }
    }
}
__global__ void join(const U* pa,const U* pb,const W* A,const W* B,
                     U start,U rows,U* bits){
    U c=blockIdx.x;
    U l=pa[c]-pa[0],r=pa[c+1]-pa[0];
    U j0=pb[c]-pb[0],j1=pb[c+1]-pb[0];
    for(U i=l+threadIdx.x;i<r;i+=blockDim.x){
        W x=A[i];
        for(U j=j0;j<j1;j++){
            W y=B[j];
            U row=(x>>18)+(y>>18);
            U carry=row>=k;row-=carry*k;
            if(row-start<rows){
                U pt=point(x,y,carry);
                atomicOr(bits+W(row-start)*words+pt/32,1u<<(pt%32));
            }
        }
    }
}
constexpr U threads=288,limit=9350;
__global__ void cover(const U* bits,U start,U *holes){
    __shared__ U points[limit],seen[9][threads],n;
    U v=threadIdx.x;
    if(!v)n=0;
    for(U j=0;j<9;++j)seen[j][v]=0;
    __syncthreads();
    const U* row=bits+W(blockIdx.x)*words;
    for(U j=v;j<words;j+=threads){
        U value=row[j];
        if(value){
            U at=atomicAdd(&n,__popc(value));
            while(value && at<limit){
                U pt=32*j+__ffs(value)-1;
                points[at++]=pt/p*512+pt%p;
                value&=value-1;
            }
        }
    }
    __syncthreads();
    if(v>=p)return;
    U missing=p;
    for(U j=0;j<n && j<limit && missing;++j){
        U t=points[j],z=((t&511)+v*(t>>9))%p;
        U bit=1u<<(z%32),w=seen[z/32][v];
        missing-=!(w&bit);
        seen[z/32][v]=w|bit;
    }
    // A row larger than the shared cache must also pass the same test.
    if(n>limit&&missing){
        for(U j=0;j<words && missing;++j){
            U w=row[j];
            while(w){
                U pt=32*j+__ffs(w)-1;
                U z=(pt%p+v*(pt/p))%p;
                U bit=1u<<(z%32),s=seen[z/32][v];
                missing-=!(s&bit);seen[z/32][v]=s|bit;
                w&=w-1;
            }
        }
    }
    if(missing){
        U h=atomicOr(holes,1u);
        if(!h)printf("row %u parameter %u missing %u\n",start+blockIdx.x,v,missing);
    }
}
template<class T> void send(T *dst, const T* src, W n){
    gpu(cudaMemcpy(dst,src,n*sizeof(T),cudaMemcpyHostToDevice));
}
}
int main(int argc,char**argv){
    static_assert(std::endian::native==std::endian::little);
    check(argc==6);
    U first=std::stoul(argv[2]),last=std::stoul(argv[3]),tile=std::stoul(argv[4]);
    U device=std::stoul(argv[5]); // maximum number of rows resident on device
    check(first<last&&last<=k&&tile&&tile<=k&&device&&device<=tile);
    Catalogue b(argv[1],2),a(argv[1],1);
    U* bits=allocate<U>(W(device)*words);
    U* flag=allocate<U>(1);
    constexpr U chunk=1u<<17;
    U *pa=nullptr,*pb=nullptr;
    W *A=nullptr,*B=nullptr;
    std::vector<U> host;
    if(device==tile){
        pa=allocate<U>(chunk+1);pb=allocate<U>(chunk+1);
        A=allocate<W>(1u<<26);B=allocate<W>(1u<<24);
    }else host.resize(W(tile)*words);
    for(U start=first;start<last;start+=tile){
        U rows=std::min(last-start,tile);
        if(device==tile){
            gpu(cudaMemset(bits,0,W(rows)*words*4));
            for(U c=0;c<k;c+=chunk){
                U n=std::min(k-c,chunk);
                U na=a.pos[c+n]-a.pos[c],nb=b.pos[c+n]-b.pos[c];
                check(na<=(1u<<26)&&nb<=(1u<<24));
                send(pa,&a.pos[c],n+1);send(pb,&b.pos[c],n+1);
                send(A,a.val.data()+a.pos[c],na);send(B,b.val.data()+b.pos[c],nb);
                join<<<n,256>>>(pa,pb,A,B,start,rows,bits);
                gpu(cudaGetLastError());
            }
        }else{
            std::fill_n(host.begin(),W(rows)*words,0u);
            host_join(a,b,start,rows,host.data());
        }
        gpu(cudaMemset(flag,0,4));
        for(U off=0;off<rows;off+=device){
            U len=std::min(device,rows-off);
            if(device!=tile)send(bits,host.data()+W(off)*words,W(len)*words);
            cover<<<len,threads>>>(bits,start+off,flag);
            gpu(cudaGetLastError());
        }
        U holes;
        gpu(cudaMemcpy(&holes,flag,4,cudaMemcpyDeviceToHost));
        std::cerr<<"["<<start<<","<<start+rows<<") hole flag "<<holes<<" "<<omp_get_wtime()<<std::endl;
        check(!holes);
    }
    std::cout<<"checked "<<W(last-first)*r<<" affine outputs"<<std::endl;
}
