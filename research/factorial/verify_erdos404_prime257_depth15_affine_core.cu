#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include <cuda/atomic>
#include <cuda_runtime.h>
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
constexpr unsigned chunk_size=1U<<25;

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

using Record = std::array<std::uint32_t,3>;
static_assert(sizeof(Record)==12);
constexpr Word square=p*p;
constexpr unsigned max_parameters=12;

Word high(const Record& item) { return item[1] | (Word(item[2]&1)<<32); }
unsigned slope(const Record& item) { return item[2]>>1; }

std::vector<Record> read(const char* path) {
    std::ifstream input(path,std::ios::binary|std::ios::ate);
    if (!input) throw std::runtime_error("missing input");
    const auto length=input.tellg();
    if (length<=0 || length%sizeof(Record)) throw std::runtime_error("invalid input size");
    std::vector<Record> content(length/sizeof(Record));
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
    for (const auto& item:content) {
        const Word label=item[0];
        if (label>=projection || high(item)>=order || slope(item)>=p)
            throw std::runtime_error("invalid middle point");
        ++counts[label+1];
        ++starts[label/4096+1];
    }
    for (std::size_t i=1;i<counts.size();++i) counts[i]+=counts[i-1];
    for (std::size_t i=1;i<starts.size();++i) starts[i]+=starts[i-1];
    auto move=starts;
    std::vector<Record> sorted(content.size());
    for (const auto& item:content) sorted[move[item[0]>>12]++]=item;
    content.clear();
    content.shrink_to_fit();
    std::vector<Word> values(sorted.size());
#pragma omp parallel for schedule(static) num_threads(8)
    for (unsigned b=0;b<bins;++b) {
        const Word low=Word(b)*4096;
        const Word limit=std::min<Word>(low+4096,projection);
        std::vector<std::uint32_t> next(counts.begin()+low,counts.begin()+limit);
        for (std::uint32_t j=starts[b];j<starts[b+1];++j) {
            const auto& item=sorted[j];
            values[next[item[0]-low]++]=high(item)|(Word(slope(item))<<33);
        }
    }
    return {std::move(counts),std::move(values)};
}

__global__ void join(
    const Word* early,const unsigned* slopes,unsigned count,const std::uint32_t* offsets,const Word* middle,
    Word* support,const Word* missing,unsigned first_parameter,unsigned parameters,unsigned active,unsigned projected,
    Word* affine,Word* affine_count,Word affine_cap,unsigned* broken) {
    const unsigned i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i>=count) return;
    const Word key=early[i];
    const Word label=key>>33, upper=key&data_mask;
    const unsigned e=slopes[i];
    if (label>=projection || upper>=order || e>=square) {
        atomicExch(broken,1);
        return;
    }
    const auto end=offsets[label+1];
    for (auto k=offsets[label];k<end;++k) {
        const Word item=middle[k];
        Word constant=upper+(item&data_mask);
        if (constant>=order) constant-=order;
        Word beta=e+p*(item>>33);
        if (beta>=square) beta-=square;
        if (affine && constant%p==0) {
            // Join at zero modulo p^4, then write the same row geometry as at depth fourteen.
            const Word x=constant/p;
            const Word rank=(x/p)*square+beta;
            const Word spot=atomicAdd(affine_count,Word{1});
            if (spot<affine_cap) affine[spot]=(rank<<9)|(x%p);
        }
        if (!active) continue;
        const Word step=square*beta;
        Word x=(constant+step*first_parameter)%order;
        for (unsigned a=0;a<parameters;++a) {
            const unsigned bitflag=1U<<a;
            const unsigned low=x&(mask_size-1);
            if ((active&bitflag) && (!(projected&bitflag)
                   || ((missing[Word(a)*mask_words+(low>>6)]>>(low&63))&1))) {
                const Word bit=Word{1}<<(x&63);
                cuda::atomic_ref<Word,cuda::thread_scope_device> item(support[Word(a)*words+(x>>6)]);
                if ((item.load(cuda::memory_order_relaxed)&bit)==0)
                    item.fetch_or(bit,cuda::memory_order_relaxed);
            }
            x+=step;
            if (x>=order) x-=order;
        }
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
        if (argc!=7) throw std::invalid_argument("expected middle, early, output prefix, first parameter, count, and p^4 row directory or '-'");
        const auto first=std::stoul(argv[4]), parameters=std::stoul(argv[5]);
        const bool emit=std::string(argv[6])!="-";
        if (parameters>max_parameters || first+parameters>square || (!parameters && !emit))
            throw std::invalid_argument("invalid parameter batch");
        std::vector<std::ofstream> row_output;
        if (emit) {
            row_output.resize(p);
            for (unsigned j=0;j<p;++j) {
                row_output[j].open(std::string(argv[6])+"/row_"+std::to_string(j)+".bin",std::ios::binary);
                if (!row_output[j]) throw std::runtime_error("missing p^4 row directory");
            }
        }
        auto middle=bucket(argv[1]);
        std::cerr << "Middle grouped " << middle.values.size() << " exact affine records\n";
        std::ifstream input(argv[2],std::ios::binary);
        if (!input) throw std::invalid_argument("missing early records");
        const auto allocated=std::max<unsigned long>(parameters,1);
        Device<Word> d_middle(middle.values.size()), d_support(words*allocated);
        Device<std::uint32_t> d_offsets(middle.offsets.size());
        check(cudaMemcpy(d_middle.pointer,middle.values.data(),middle.values.size()*sizeof(Word),cudaMemcpyHostToDevice));
        check(cudaMemcpy(d_offsets.pointer,middle.offsets.data(),middle.offsets.size()*sizeof(std::uint32_t),cudaMemcpyHostToDevice));
        middle.values.clear();
        middle.values.shrink_to_fit();
        check(cudaMemset(d_support.pointer,0,words*allocated*sizeof(Word)));
        Device<Word> d_orig(chunk_size),d_sorted(chunk_size),d_missing(mask_words*allocated),d_counts((words+255)/256);
        Device<unsigned> broken(1),d_orig_slopes(chunk_size),d_sorted_slopes(chunk_size);
        Device<Word> affine_count(1);
        constexpr unsigned affine_cap=1U<<25;
        Device<Word> affine(emit?affine_cap:1);
        check(cudaMemset(broken.pointer,0,sizeof(unsigned)));
        std::size_t bytes=0;
        check(cub::DeviceRadixSort::SortPairs(nullptr,bytes,d_orig.pointer,d_sorted.pointer,
              d_orig_slopes.pointer,d_sorted_slopes.pointer,chunk_size,33,58));
        Device<unsigned char> d_temp(bytes);
        std::vector<Record> records(chunk_size);
        std::vector<Word> batch(chunk_size),counts((words+255)/256),affine_buffer;
        std::vector<unsigned> slopes(chunk_size);
        std::vector<std::vector<Word>> rows;
        if (emit) rows.resize(p);
        Word seen=0,total_pairs=0;
        std::vector<Word> num_holes(parameters,order),first_full(parameters,0);
        unsigned active=(1U<<parameters)-1, projected=0;
        const auto start=std::chrono::steady_clock::now();
        for (;;) {
            input.read(reinterpret_cast<char*>(records.data()),records.size()*sizeof(Record));
            if (input.gcount()%sizeof(Record)) throw std::runtime_error("partial final early record");
            const auto num=input.gcount()/sizeof(Record);
            if (!num) {
                if (input.bad()) throw std::runtime_error("early stream read failed");
                break;
            }
            seen+=num;
            unsigned malformed_record=0;
#pragma omp parallel for reduction(|:malformed_record) schedule(static) num_threads(8)
            for (std::int64_t j=0;j<num;++j) {
                const auto& record=records[j];
                const Word value=high(record);
                slopes[j]=slope(record);
                if (record[0]>=projection || value>=order || slopes[j]>=square)
                    malformed_record=1;
                batch[j]=(Word(record[0])<<33)|value;
            }
            if (malformed_record) throw std::runtime_error("Malformed early affine point");
            check(cudaMemcpy(d_orig.pointer,batch.data(),num*sizeof(Word),cudaMemcpyHostToDevice));
            check(cudaMemcpy(d_orig_slopes.pointer,slopes.data(),num*sizeof(unsigned),cudaMemcpyHostToDevice));
            check(cub::DeviceRadixSort::SortPairs(d_temp.pointer,bytes,d_orig.pointer,d_sorted.pointer,
                d_orig_slopes.pointer,d_sorted_slopes.pointer,unsigned(num),33,58));
            if (emit) check(cudaMemset(affine_count.pointer,0,sizeof(Word)));
            join<<<(num+255)/256,256>>>(d_sorted.pointer,d_sorted_slopes.pointer,unsigned(num),
                d_offsets.pointer,d_middle.pointer,d_support.pointer,d_missing.pointer,first,parameters,active,projected,
                emit?affine.pointer:nullptr,affine_count.pointer,affine_cap,broken.pointer);
            check(cudaGetLastError());
            if (emit) {
                Word size=0;
                check(cudaMemcpy(&size,affine_count.pointer,sizeof(Word),cudaMemcpyDeviceToHost));
                if (size>affine_cap) throw std::runtime_error("affine point cap reached");
                total_pairs+=size;
                affine_buffer.resize(size);
                check(cudaMemcpy(affine_buffer.data(),affine.pointer,size*sizeof(Word),cudaMemcpyDeviceToHost));
                for (Word key:affine_buffer) {
                    const unsigned row=key&511;
                    if (row>=p || (key>>9)>=order) throw std::runtime_error("invalid emitted affine point");
                    rows[row].push_back(key>>9);
                }
                for (unsigned j=0;j<p;++j) {
                    row_output[j].write(reinterpret_cast<const char*>(rows[j].data()),rows[j].size()*sizeof(Word));
                    if (!row_output[j]) throw std::runtime_error("failed to write p^4 row");
                    rows[j].clear();
                }
            }
            for (unsigned a=0;a<parameters;++a) {
                const auto bit=1U<<a;
                if (!(active&bit)) continue;
                Word* this_support=d_support.pointer+Word(a)*words;
                Word* this_missing=d_missing.pointer+Word(a)*mask_words;
                const bool filtered=(projected&bit)!=0;
                if (filtered) check(cudaMemset(this_missing,0,mask_words*sizeof(Word)));
                holes<<<(words+255)/256,256>>>(this_support,this_missing,d_counts.pointer,filtered);
                check(cudaGetLastError());
                check(cudaMemcpy(counts.data(),d_counts.pointer,counts.size()*sizeof(Word),cudaMemcpyDeviceToHost));
                num_holes[a]=0;
                for (Word n:counts) num_holes[a]+=n;
                if (!num_holes[a]) {
                    first_full[a]=seen;
                    active &=~bit;
                } else if (!filtered && num_holes[a]<mask_size/2) {
                    projected |= bit;
                    check(cudaMemset(this_missing,0,mask_words*sizeof(Word)));
                    holes<<<(words+255)/256,256>>>(this_support,this_missing,d_counts.pointer,true);
                    check(cudaGetLastError());
                }
            }
            const auto elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
            std::cerr << seen << " early, fixed-u holes";
            for (auto n:num_holes) std::cerr << " " << n;
            if (emit) std::cerr << ", affine points " << total_pairs;
            std::cerr << ", " << std::fixed << std::setprecision(1) << elapsed << " seconds\n";
            if (!active && !emit) break;
        }
        unsigned malformed=0;
        check(cudaMemcpy(&malformed,broken.pointer,sizeof(unsigned),cudaMemcpyDeviceToHost));
        if (malformed) throw std::runtime_error("malformed early entry");
        std::vector<Word> support(words);
        for (unsigned a=0;a<parameters;++a) {
            check(cudaMemcpy(support.data(),d_support.pointer+Word(a)*words,words*sizeof(Word),cudaMemcpyDeviceToHost));
            Word host_holes=0;
            for (Word i=0;i<words;++i) {
                const Word mask=(i==words-1)?tail:~Word{0};
                host_holes+=std::popcount((~support[i])&mask);
            }
            std::cerr << "u=" << first+a << ", host holes " << host_holes
                      << ", first complete chunk at " << first_full[a] << " early records\n";
            if (num_holes[a]!=host_holes) throw std::runtime_error("host and device disagree");
            std::ofstream out(std::string(argv[3])+std::to_string(first+a)+".bin",std::ios::binary);
            out.write(reinterpret_cast<const char*>(support.data()),words*sizeof(Word));
            if (!out) throw std::runtime_error("could not write bitmap");
        }
        return active!=0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 2;
    }
}
