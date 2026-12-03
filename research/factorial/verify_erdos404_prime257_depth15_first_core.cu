#include <algorithm>
#include <bit>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

#include <cuda/atomic>
#include <cuda_runtime.h>
#include <cub/block/block_reduce.cuh>
#include <cub/device/device_radix_sort.cuh>
#include <cub/block/block_reduce.cuh>
#include <omp.h>

namespace {
using Word=unsigned long long;
constexpr Word p=257, projection=p*p*p, order=projection*p;
constexpr Word data_mask=(Word{1}<<33)-1, words=(order+63)/64;
constexpr unsigned mask_bits=24, mask_size=1U<<mask_bits, mask_words=mask_size/64;
constexpr Word tail=(Word{1}<<(order%64))-1;
constexpr unsigned bins=(projection+4095)/4096;
constexpr unsigned chunk_size=1U<<26;

void check(cudaError_t result) {
    if (result!=cudaSuccess) throw std::runtime_error(cudaGetErrorString(result));
}
template<class T> struct Device {
    T* pointer{};
    explicit Device(std::size_t n) { check(cudaMalloc(&pointer,n*sizeof(T))); }
    ~Device() {cudaFree(pointer);}
    Device(const Device&)=delete;
    Device& operator=(const Device&)=delete;
};

struct Buckets {
    std::vector<std::uint32_t> offsets;
    std::vector<Word> values;
};

std::vector<Word> read(const char* path) {
    std::ifstream input(path,std::ios::binary|std::ios::ate);
    if (!input) throw std::runtime_error("missing input");
    const auto length=input.tellg();
    if (length<=0 || length%sizeof(Word)) throw std::runtime_error("invalid input size");
    std::vector<Word> content(length/sizeof(Word));
    input.seekg(0);
    input.read(reinterpret_cast<char*>(content.data()),length);
    if (!input || input.peek()!=std::char_traits<char>::eof()) throw std::runtime_error("invalid input");
    return content;
}

Buckets bucket(const char* path) {
    auto content=read(path);
    if (content.size()>std::numeric_limits<std::uint32_t>::max())
        throw std::invalid_argument("middle offsets exceed fixed width");
    std::vector<std::uint32_t> counts(projection+1), starts(bins+1);
    for (Word key:content) {
        const Word label=key>>33;
        if (label>=projection || (key&data_mask)>=order)
            throw std::runtime_error("invalid middle point");
        ++counts[label+1];
        ++starts[label/4096+1];
    }
    for (std::size_t i=1;i<counts.size();++i) counts[i]+=counts[i-1];
    for (std::size_t i=1;i<starts.size();++i) starts[i]+=starts[i-1];
    auto move=starts;
    std::vector<Word> sorted(content.size());
    for (Word key:content) sorted[move[key>>(33+12)]++]=key;
    std::vector<Word> values(content.size());
    content.clear();
    content.shrink_to_fit();
#pragma omp parallel for schedule(static) num_threads(8)
    for (unsigned b=0;b<bins;++b) {
        const Word low=Word(b)*4096;
        const Word high=std::min<Word>(low+4096,projection);
        std::vector<std::uint32_t> next(counts.begin()+low,counts.begin()+high);
        for (std::uint32_t j=starts[b];j<starts[b+1];++j) {
            const Word key=sorted[j];
            values[next[(key>>33)-low]++]=key&data_mask;
        }
    }
    return {std::move(counts),std::move(values)};
}

__global__ void join(const Word* early,unsigned count,const std::uint32_t* offsets,const Word* middle,
    Word* support,const Word* missing,bool restrict_to_holes,unsigned* broken) {
    const unsigned i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i>=count) return;
    const Word key=early[i];
    const Word label=key>>33, upper=key&data_mask;
    if (label>=projection || upper>=order) {
        atomicExch(broken,1);
        return;
    }
    const auto end=offsets[label+1];
    for (auto k=offsets[label];k<end;++k) {
        Word x=upper+middle[k];
        if (x>=order) x-=order;
        const unsigned low=x&(mask_size-1);
        if (restrict_to_holes && ((missing[low>>6]>>(low&63))&1)==0) continue;
        const Word bit=Word{1}<<(x&63);
        cuda::atomic_ref<Word,cuda::thread_scope_device> item(support[x>>6]);
        if ((item.load(cuda::memory_order_relaxed)&bit)==0)
            item.fetch_or(bit,cuda::memory_order_relaxed);
    }
}

__global__ void holes(const Word* support, Word* missing,Word* counts,bool project) {
    const Word i=Word(blockIdx.x)*blockDim.x+threadIdx.x;
    Word h=0;
    if (i<words) {
        Word bits=~support[i];
        if (i==words-1) bits &= tail;
        h=__popcll(bits);
        while (project && bits) {
            const Word x=64*i+__ffsll(bits)-1;
            bits&=bits-1;
            const unsigned low=x&(mask_size-1);
            atomicOr(missing+(low>>6),Word{1}<<(low&63));
        }
    }
    using Reduce=cub::BlockReduce<Word,256>;
    __shared__ typename Reduce::TempStorage scratch;
    const Word total=Reduce(scratch).Sum(h);
    if (!threadIdx.x) counts[blockIdx.x]=total;
}
}

int main(int argc,char** argv) {
    static_assert(std::endian::native==std::endian::little);
    try {
        if (argc!=4) throw std::invalid_argument("expected middle stream, early stream, output bitmap");
        const auto middle=bucket(argv[1]);
        std::cerr << "Middle grouped " << middle.values.size() << " exact records\n";
        std::ifstream input(argv[2],std::ios::binary);
        if (!input) throw std::invalid_argument("missing early records");
        Device<Word> d_middle(middle.values.size()), d_support(words);
        Device<std::uint32_t> d_offsets(middle.offsets.size());
        check(cudaMemcpy(d_middle.pointer,middle.values.data(),middle.values.size()*sizeof(Word),cudaMemcpyHostToDevice));
        check(cudaMemcpy(d_offsets.pointer,middle.offsets.data(),middle.offsets.size()*sizeof(std::uint32_t),cudaMemcpyHostToDevice));
        check(cudaMemset(d_support.pointer,0,words*sizeof(Word)));
        Device<Word> d_orig(chunk_size),d_sorted(chunk_size),d_missing(mask_words),d_counts((words+255)/256);
        Device<unsigned> broken(1);
        check(cudaMemset(broken.pointer,0,sizeof(unsigned)));
        std::size_t bytes=0;
        check(cub::DeviceRadixSort::SortKeys(nullptr,bytes,d_orig.pointer,d_sorted.pointer,chunk_size,33,58));
        Device<unsigned char> d_temp(bytes);
        std::vector<Word> batch(chunk_size), counts((words+255)/256);
        Word seen=0,num_holes=order;
        const auto start=std::chrono::steady_clock::now();
        for (;;) {
            input.read(reinterpret_cast<char*>(batch.data()),batch.size()*sizeof(Word));
            if (input.gcount()%sizeof(Word)) throw std::runtime_error("partial final early record");
            const auto num=input.gcount()/sizeof(Word);
            if (!num) {
                if (input.bad()) throw std::runtime_error("early stream read failed");
                break;
            }
            seen+=num;
            check(cudaMemcpy(d_orig.pointer,batch.data(),num*sizeof(Word),cudaMemcpyHostToDevice));
            check(cub::DeviceRadixSort::SortKeys(d_temp.pointer,bytes,d_orig.pointer,d_sorted.pointer,unsigned(num),33,58));
            // The low-bit filter can only discard already present residues.
            // It is rebuilt from the complete bitmap after each batch.
            join<<<(num+255)/256,256>>>(d_sorted.pointer,unsigned(num),d_offsets.pointer,d_middle.pointer,
                d_support.pointer,d_missing.pointer,num_holes<mask_size/2,broken.pointer);
            check(cudaGetLastError());
            const bool projected=num_holes<mask_size/2;
            if (projected) check(cudaMemset(d_missing.pointer,0,mask_words*sizeof(Word)));
            holes<<<(words+255)/256,256>>>(d_support.pointer,d_missing.pointer,d_counts.pointer,projected);
            check(cudaGetLastError());
            check(cudaMemcpy(counts.data(),d_counts.pointer,counts.size()*sizeof(Word),cudaMemcpyDeviceToHost));
            num_holes=0;
            for (Word count:counts) num_holes+=count;
            const auto elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
            std::cerr << seen << " early records, " << num_holes << " holes, " << std::fixed
                      << std::setprecision(1) << elapsed << " seconds\n";
            if (!num_holes) break;
            if (!projected && num_holes<mask_size/2) {
                check(cudaMemset(d_missing.pointer,0,mask_words*sizeof(Word)));
                holes<<<(words+255)/256,256>>>(d_support.pointer,d_missing.pointer,d_counts.pointer,true);
                check(cudaGetLastError());
            }
        }
        unsigned malformed=0;
        check(cudaMemcpy(&malformed,broken.pointer,sizeof(unsigned),cudaMemcpyDeviceToHost));
        if (malformed) throw std::runtime_error("malformed early entry");
        std::vector<Word> support(words);
        check(cudaMemcpy(support.data(),d_support.pointer,words*sizeof(Word),cudaMemcpyDeviceToHost));
        Word host_holes=0;
        for (Word i=0;i<words;++i) {
            const Word mask=(i==words-1)?tail:~Word{0};
            host_holes+=std::popcount((~support[i])&mask);
        }
        if (num_holes!=host_holes) throw std::runtime_error("host and device disagree");
        std::ofstream out(argv[3],std::ios::binary);
        out.write(reinterpret_cast<const char*>(support.data()),words*sizeof(Word));
        if (!out) throw std::runtime_error("could not write bitmap");
        return num_holes!=0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 2;
    }
}
