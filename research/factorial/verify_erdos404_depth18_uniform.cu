// Check all projected terminal digits at depth 18. No arguments runs
// synthetic controls. For the proof use 0 16974593 3395000 in the directory
// containing index, 1-0 and 1-1. See ERDOS_404_DEPTH18_UNIFORM.md.
#include <cuda_runtime.h>
#include <cstdint>
#include <cstdio>
#include <algorithm>
#include <vector>
#include <stdexcept>
#include <iostream>
#include <omp.h>
#include <sys/mman.h>
#include <bit>
#include <array>
#include <string>
namespace {
using U=uint32_t;
using W=uint64_t;
constexpr W p=257,k=p*p*p*p;
constexpr U d=p*p*p,words=(p*p+31)/32;
void check(bool ok){if(!ok)throw std::runtime_error("check failed");}
void gpu(cudaError_t v){if(v!=cudaSuccess)throw std::runtime_error(cudaGetErrorString(v));}
template<typename T> T *allocate(W n){
    T *a=nullptr;gpu(cudaMalloc(&a,n*sizeof(T)));return a;
}
constexpr U width=1100000, chunk=4096, group=2048, cap=131072;
struct Limb {W lo,hi;};
struct Item {U a,b;};
__global__ void join(const W* rank,const U* high,const unsigned char* slope,
                     const Limb* a,const Limb* b,const Item* seg,
                     U start,U rows,U* counts,U* packets) {
    auto x=seg[blockIdx.x], e=seg[blockIdx.x+1];
    // Each block handles one pair of complementary lists.
    for(U i=x.a+threadIdx.x/32;i<e.a;i+=blockDim.x/32){
        Limb c=a[i];
        for(U j=x.b+threadIdx.x%32;j<e.b;j+=32){
            Limb t=b[j];
            W s=c.lo+t.lo;
            // The four-digit match contributes ceil(s/k) in the upper limb.
            W key=s>k?2*k-s:(s?k-s:0);
            W packed=rank[key/32];
            U tag=1u<<(key%32);
            if(!(U(packed)&tag))continue;
            U pos=U(packed>>32)+__popc(U(packed)&(tag-1));
            W h=c.hi+t.hi+high[pos]+(s>0)+(s>k);
            if(h>=k)h-=k;
            if(h>=k)h-=k;
            U row=h%d;
            if(row-start<rows){
                U pt=h/d+257u*slope[pos];
                U q=(row-start)/group;
                U at=atomicAdd(counts+q,1u);
                if(at<cap)packets[W(q)*cap+at]=((row-start)%group)*words*32+pt;
            }
        }
    }
}
constexpr U threads=288,limit=9350;
__global__ void cover(const U* bits,U start,U *holes,U *totals,U *counts){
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
    if(!v)totals[blockIdx.x]=n;
    if(v<p){
        U count=0;
        for(U j=v;j<p*p;j+=p)count+=(row[j/32]>>(j%32))&1u;
        counts[W(blockIdx.x)*p+v]=count;
    }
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
        for(U i=0;i<p;i++)if(!(seen[i/32][v]&(1u<<(i%32)))){
            U at=atomicAdd(holes,1u);
            if(at<1000000){
                holes[2*at+1]=start+blockIdx.x;
                holes[2*at+2]=v*257+i;
            }
        }
    }
}
template<class T> void send(T *dst, const T* src, W n){
    gpu(cudaMemcpy(dst,src,n*sizeof(T),cudaMemcpyHostToDevice));
}
template<class T> void get(T *dst, const T* src, W n){
    gpu(cudaMemcpy(dst,src,n*sizeof(T),cudaMemcpyDeviceToHost));
}
struct Index {
    W* rank;
    U* high;
    unsigned char* slope;
    Index(){
        FILE *f=fopen("index","rb");check(f);
        W n=0,r=(k+31)/32;
        check(fread(&n,8,1,f)==1&&n<1ull<<32);
        std::vector<W> v(r);
        check(fread(v.data(),8,r,f)==r);
        W pos=0;
        for(W w:v){check((w>>32)==pos);pos+=std::popcount(U(w));}
        check(pos==n);
        rank=allocate<W>(r);send(rank,v.data(),r);
        high=allocate<U>(n);slope=allocate<unsigned char>(n);
        constexpr W size=1<<23;
        std::vector<unsigned char> data(5*size);
        std::vector<U> h(size);
        std::vector<unsigned char> t(size);
        for(W first=0;first<n;first+=size){
            W len=std::min(n-first,size);
            check(fread(data.data(),5,len,f)==len);
            for(W j=0;j<len;j++){
                auto a=data.data()+5*j;
                h[j]=U(a[0])+(U(a[1])<<8)+(U(a[2])<<16)+(U(a[3])<<24);
                t[j]=a[4];
            }
            send(high+first,h.data(),len);send(slope+first,t.data(),len);
        }
        check(fgetc(f)==EOF&&!ferror(f)&&!fclose(f));
        std::cerr<<"index "<<n<<" "<<omp_get_wtime()<<std::endl;
    }
};
struct Input {
    struct Raw{U tag,low,top;};
    FILE *f; W n;
    std::vector<U> offsets;
    std::vector<Raw> records;
    std::vector<Limb> data;
    Limb *device;
    bool reverse;
    Input(int t):reverse(t){
        f=fopen(t?"1-1":"1-0","rb");check(f);
        check(!fseek(f,0,SEEK_END)); long len=ftell(f);
        check(len>0&&len%12==0);n=len/12;
        check(n<=1200000000);rewind(f);
        offsets.resize(width+2);
        records.resize(1<<20);
        for(W start=0;start<n;){
            W z=std::min<W>(records.size(),n-start);
            check(fread(records.data(),12,z,f)==z);
            for(W i=0;i<z;i++){
                U x=records[i].tag&0x7fffffffu;
                check(x<=width);offsets[1+(reverse?width-x:x)]++;
            }
            start+=z;
        }
        for(U i=0;i<=width;i++)offsets[i+1]+=offsets[i];
        check(offsets.back()==n);
        W maxlen=0;
        for(U i=0;i<=width;i+=chunk)
            maxlen=std::max<W>(maxlen,offsets[std::min(width+1,i+chunk)]-offsets[i]);
        records.resize(maxlen);data.resize(maxlen);device=allocate<Limb>(maxlen);
        std::cerr<<"half "<<t<<" "<<n<<" "<<maxlen<<" "<<omp_get_wtime()<<std::endl;
    }
    void load(U i,U end){
        U len=offsets[end]-offsets[i];
        W pos=reverse?n-offsets[end]:offsets[i];
        check(!fseek(f,pos*12,SEEK_SET));
        check(fread(records.data(),12,len,f)==len);
        // Equal pairs of low key and payload are adjacent in the sorted file.
        W count=0;
        for(U j=i;j<end;j++){
            local[j-i]=count;
            Raw prev{};
            for(U t=offsets[j]-offsets[i];t<offsets[j+1]-offsets[i];t++){
                Raw a=records[reverse?len-1-t:t];
                check((a.tag&0x7fffffffu)==(reverse?width-j:j));
                if(count>local[j-i]&&prev.low==a.low&&prev.top==a.top&&prev.tag==a.tag)continue;
                prev=a;
                using D=unsigned __int128;
                D value=a.low+(D(a.top)<<32)+(D(a.tag>>31)<<64);
                check(value<D(k)*k);
                data[count++]={W(value%k),W(value/k)};
            }
        }
        local[end-i]=count;
        send(device,data.data(),count);
    }
    U local[chunk+1];
};
struct Bitmap {
    U* bits;
    W len;
    Bitmap(U n):len(W(n)*words*4){
        bits=(U*)mmap(nullptr,len,PROT_READ|PROT_WRITE,MAP_PRIVATE|MAP_ANONYMOUS,-1,0);
        check(bits!=MAP_FAILED);
        madvise(bits,len,MADV_HUGEPAGE);
    }
    ~Bitmap(){munmap(bits,len);}
    W verify(U start,U n){
        constexpr U tile=180000;
        U* input=allocate<U>(W(tile)*words);
        U* holes=allocate<U>(2000001);
        U* sizes=allocate<U>(tile);
        U* populations=allocate<U>(tile*p);
        W sum=0;
        U small=p,large=0;
        std::vector<U> host(tile*p);
        W total=0,bad=0;
        U least=p*p;
        std::vector<U> counts(tile),miss(2000001);
        for(U first=0;first<n;first+=tile){
            U m=std::min(tile,n-first);
            send(input,bits+W(first)*words,W(m)*words);
            gpu(cudaMemset(holes,0,4));
            cover<<<m,threads>>>(input,start+first,holes,sizes,populations);
            gpu(cudaGetLastError());
            get(counts.data(),sizes,m);
            get(host.data(),populations,m*p);
            for(U j=0;j<m*p;j++){
                small=std::min(small,host[j]);
                large=std::max(large,host[j]);
                sum+=host[j];
            }
            for(U j=0;j<m;j++){least=std::min(least,counts[j]);total+=counts[j];}
            get(miss.data(),holes,1);
            check(miss[0]<=1000000);
            if(miss[0]){
                get(miss.data(),holes,1+2*miss[0]);
                for(U j=0;j<miss[0];j++)
                    std::cout<<"hole "<<miss[2*j+1]<<" "<<miss[2*j+2]/p<<" "<<miss[2*j+2]%p<<"\n";
            }
            bad+=miss[0];
        }
        check(sum==total);
        gpu(cudaFree(populations));
        std::cout<<"slopes "<<small<<" "<<large<<std::endl;
        std::cout<<"rows "<<start<<" "<<start+n<<" points "<<total<<" min "<<least<<" missing "<<bad<<std::endl;
        gpu(cudaFree(input));gpu(cudaFree(holes));gpu(cudaFree(sizes));
        return bad;
    }
};
struct Queue {
    U* counts;
    U* output;
    std::vector<U> sizes;
    U* data;
    U bins;
    Queue(U n):bins((n+group-1)/group){
        sizes.resize(bins);
        counts=allocate<U>(bins);
        output=allocate<U>(W(bins)*cap);
        gpu(cudaMallocHost(&data,W(bins)*cap*4));
    }
    ~Queue(){cudaFreeHost(data);cudaFree(output);cudaFree(counts);}
    W append(U* dest){
        W added=0;
        #pragma omp parallel for reduction(+:added) schedule(static)
        for(U q=0;q<bins;q++){
            U* target=dest+W(q)*group*words;
            const U* list=data+W(q)*cap;
            U n=sizes[q];check(n<=cap);
            added+=n;
            for(U i=0;i<n;i++){
                if(i+48<n)__builtin_prefetch(target+list[i+48]/32,1,1);
                U y=list[i];
                target[y/32]|=1u<<(y%32);
            }
        }
        return added;
    }
    void gather(){
        get(sizes.data(),counts,bins);
        get(data,output,W(bins)*cap);
    }
};
void run(const Index &z,Input& a,Input& b,U start,U n){
    const U stop=width+1;
    Bitmap bitmap(n);
    W roots=0,hits=0,largest=0;
    Item* s=allocate<Item>(chunk+1);
    Item pairs[chunk+1];
    {
        Queue q(n);
        for(U first=0;first<stop;first+=chunk){
            U end=std::min(first+chunk,stop);
            a.load(first,end);b.load(first,end);
            W before=roots;
            for(U i=0;i<=end-first;i++){
                pairs[i]={a.local[i],b.local[i]};
                if(i)roots+=W(a.local[i]-a.local[i-1])*(b.local[i]-b.local[i-1]);
            }
            // Even if all pairs went to one packet, the counter must fit.
            largest=std::max(largest,roots-before);
            check(largest<(1ull<<32));
            send(s,pairs,end-first+1);
            gpu(cudaMemset(q.counts,0,4*q.bins));
            join<<<end-first,256>>>(z.rank,z.high,z.slope,a.device,b.device,s,start,n,q.counts,q.output);
            gpu(cudaGetLastError());
            // CPU updates from the previous host buffer overlap only the
            // next device kernel. gather waits before reusing the host buffer.
            if(first)hits+=q.append(bitmap.bits);
            q.gather();
            if(first%(chunk*10)==0)
                std::cerr<<"next "<<end<<" "<<roots<<" "<<hits<<" "<<omp_get_wtime()<<std::endl;
        }
        hits+=q.append(bitmap.bits);
    }
    gpu(cudaFree(s));
    std::cout<<"roots "<<roots<<" hits "<<hits<<" max_batch "<<largest<<std::endl;
    check(bitmap.verify(start,n)==0);
}
// Scalar controls for key wrapping, low carries, affine projection,
// the boundary parameter zero and the shared-cache overflow path.
void controls(){
    using D=unsigned __int128;
    std::vector<Limb> hand={{0,0},{1,k-1},{k-1,0},{k-31,k-1},{31,31},
        {k-32,256},{32,d-1},{k-(1ull<<32),k/2},{1ull<<32,k-1}};
    std::vector<W> keys;
    for(auto l:hand)for(auto r:hand){
        W key=(2*k-l.lo-r.lo)%k;
        if(key%5!=4)keys.push_back(key);
    }
    std::sort(keys.begin(),keys.end());
    keys.erase(std::unique(keys.begin(),keys.end()),keys.end());
    W *ranks=allocate<W>((k+31)/32);
    gpu(cudaMemset(ranks,0,8*((k+31)/32)));
    std::vector<U> h;
    std::vector<unsigned char> t;
    for(U i=0;i<keys.size();){
        W j=keys[i]/32;
        W word=W(i)<<32;
        while(i<keys.size()&&keys[i]/32==j){
            word|=1ull<<(keys[i]%32);
            h.push_back(i%2?0xffffffffu:U(10000007*i));
            t.push_back(U(255-i));
            i++;
        }
        send(ranks+j,&word,1);
    }
    auto hi=allocate<U>(keys.size());
    auto slope=allocate<unsigned char>(keys.size());
    auto a=allocate<Limb>(hand.size());
    auto seg=allocate<Item>(2);
    Item both[2]={{0,0},{U(hand.size()),U(hand.size())}};
    send(hi,h.data(),h.size());send(slope,t.data(),t.size());
    send(a,hand.data(),hand.size());send(seg,both,2);
    auto cnt=allocate<U>(1),out=allocate<U>(cap);
    std::vector<W> expected;
    for(Limb l:hand)for(Limb r:hand){
        D total=(D(l.hi)+r.hi)*k+l.lo+r.lo;
        W low=(k-total%k)%k;
        auto found=std::find(keys.begin(),keys.end(),low);
        if(found==keys.end())continue;
        U i=found-keys.begin();
        total+=low+D(k)*h[i];
        check(total%k==0);
        W value=total/k%k;
        expected.push_back((value%d)*words*32+value/d+p*t[i]);
    }
    std::sort(expected.begin(),expected.end());
    std::vector<W> observed;
    W last=d;
    for(W item:expected){
        U row=item/(words*32);
        if(row==last)continue;
        last=row;
        gpu(cudaMemset(cnt,0,4));
        join<<<1,256>>>(ranks,hi,slope,a,a,seg,row,1,cnt,out);
        gpu(cudaGetLastError());
        U n;get(&n,cnt,1);check(n<=cap);
        std::vector<U> packet(n);
        get(packet.data(),out,n);
        for(U x:packet)observed.push_back(W(row)*words*32+x);
    }
    std::sort(observed.begin(),observed.end());
    check(observed==expected);
    std::cout<<"scalar join "<<observed.size()<<std::endl;
    gpu(cudaFree(ranks));gpu(cudaFree(hi));gpu(cudaFree(slope));
    gpu(cudaFree(a));gpu(cudaFree(seg));gpu(cudaFree(cnt));gpu(cudaFree(out));
    Bitmap cases(5);
    // One point per pair of slope and constant. Omit a line in
    // each of three rows and force testing past the shared cache.
    for(U j=0;j<5;j++)for(U s=0;s<(j==0?1u:(j==1?2u:256u));s++)for(U y=0;y<p;y++){
        if((j==1&&y==256)||(j==2&&(y+s*37)%p==123)||(j==3&&(y+s*256)%p==0))continue;
        U pt=y+s*p;
        cases.bits[W(j)*words+pt/32]|=1u<<(pt%32);
    }
    check(cases.verify(0,5)==3);
}
}
int main(int argc,char**argv){
    if(argc==1){controls();return 0;}
    check(argc==4);
    U begin=std::stoul(argv[1]),last=std::stoul(argv[2]),rows=std::stoul(argv[3]);
    check(begin<last&&last<=d&&rows&&rows<=d);
    Index z;Input a(0),b(1);
    for(U i=begin;i<last;i+=rows)run(z,a,b,i,std::min(rows,last-i));
}
