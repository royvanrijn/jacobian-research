#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

#include <cuda_runtime.h>

// Check the fourth projected digit for all v=N/257^15-1 modulo 257.
namespace {
using Word = unsigned long long;
constexpr unsigned p = 257;
constexpr unsigned low_order = p*p*p;
constexpr Word order = Word{low_order}*p;
constexpr unsigned row_words = 5;
constexpr unsigned tile_size = 1U<<16;
constexpr unsigned full_mask = 1;
constexpr Word all = ~Word{0};
constexpr unsigned report_limit = 65536;

void cuda_check(cudaError_t result) {
    if (result != cudaSuccess)
        throw std::runtime_error(cudaGetErrorString(result));
}

template<class T>
struct Device {
    T* pointer{};
    explicit Device(std::size_t count) { cuda_check(cudaMalloc(&pointer,count*sizeof(T))); }
    ~Device() { cudaFree(pointer); }
    Device(const Device&) = delete;
    Device& operator=(const Device&) = delete;
    void copy_from(const std::vector<T>& values) {
        cuda_check(cudaMemcpy(pointer,values.data(),values.size()*sizeof(T),cudaMemcpyHostToDevice));
    }
};

struct Point {
    unsigned low, high, slope;
    auto fields() const { return std::tie(low, high, slope); }
};

std::vector<Point> read_points(const std::string& path, bool early) {
    std::ifstream input(path,std::ios::binary);
    if (!input) throw std::runtime_error("Missing palette point file");
    std::vector<Point> points;
    std::array<Word,2> item;
    while (input.read(reinterpret_cast<char*>(item.data()),sizeof(item))) {
        if (item[0]>=order*low_order || item[1]>=p || (!early && item[1]))
            throw std::runtime_error("Invalid palette point");
        const auto value=item[0]%order;
        points.push_back({unsigned(value%low_order),unsigned(value/low_order),unsigned(item[1])});
    }
    if (input.gcount() || input.bad() || points.empty())
        throw std::runtime_error("Incomplete palette point file");
    std::sort(points.begin(),points.end(),[](Point a, Point b){return a.fields()<b.fields();});
    points.erase(std::unique(points.begin(),points.end(),[](Point a, Point b){
        return a.fields()==b.fields();
    }),points.end());
    return points;
}

__host__ __device__ Word read_word(const Word* row, int i) {
    return 0<=i && i<int(row_words) ? row[i] : Word{0};
}

__host__ __device__ Word rotated_word(const Word* row, int i, unsigned shift) {
    if (!shift) return row[i];
    const unsigned left_bits=shift%64;
    const int left_pos=i-int(shift/64);
    Word value=read_word(row,left_pos)<<left_bits;
    if (left_bits) value|=read_word(row,left_pos-1)>>(64-left_bits);
    const unsigned right=p-shift, right_bits=right%64;
    const int right_pos=i+int(right/64);
    value|=read_word(row,right_pos)>>right_bits;
    if (right_bits) value|=read_word(row,right_pos+1)<<(64-right_bits);
    return i==int(row_words)-1 ? value&full_mask : value;
}

void check_rotations() {
    for (unsigned source=0;source<p;++source) {
        Word row[row_words]{};
        row[source/64]=Word{1}<<(source%64);
        for (unsigned shift=0;shift<p;++shift) {
            const unsigned output=(source+shift)%p;
            for (unsigned i=0;i<row_words;++i) {
                const Word expected=i==output/64 ? Word{1}<<(output%64) : 0;
                if (rotated_word(row,int(i),shift)!=expected)
                    throw std::runtime_error("Cyclic rotation failed basis test");
            }
        }
    }
}

__device__ void scatter_interval(const Point& a, const Point* late,
    unsigned from, unsigned to, unsigned first, unsigned slopes, Word* rows) {
    for (unsigned k=from+threadIdx.x;k<to;k+=blockDim.x) {
        const Point b=late[k];
        unsigned q=a.low+b.low;
        const unsigned carry=(q>=low_order);
        q-=carry*low_order;
        unsigned top=a.high+b.high+carry;
        if (top>=p) top-=p;
        const auto row=(std::size_t(q-first)*slopes+a.slope)*row_words;
        atomicOr(rows+row+top/64,Word{1}<<(top%64));
    }
}

__global__ void build_tile(const Point* early, const Point* late,
    const unsigned* offsets, unsigned first, unsigned length, unsigned slopes, Word* rows) {
    const Point a=early[blockIdx.x];
    const unsigned lo=(first+low_order-a.low)%low_order;
    const unsigned hi=lo+length;
    if (hi<=low_order) {
        scatter_interval(a,late,offsets[lo],offsets[hi],first,slopes,rows);
    } else {
        scatter_interval(a,late,offsets[lo],offsets[low_order],first,slopes,rows);
        scatter_interval(a,late,0,offsets[hi-low_order],first,slopes,rows);
    }
}

struct Hole {
    unsigned q, parameter, top;
};

__device__ void check_parameter(const Word* row, unsigned q, unsigned parameter,
    const unsigned* slopes, unsigned count, Word* total, Hole* holes) {
    Word hit[row_words]{};
    for (unsigned b=0;b<count;++b) {
        const unsigned delta=(parameter*slopes[b])%p;
#pragma unroll
        for (unsigned i=0;i<row_words;++i)
            hit[i]|=rotated_word(row+b*row_words,int(i),delta);
        if ((hit[0]&hit[1]&hit[2]&hit[3])==all && hit[4]==full_mask) return;
    }
    for (unsigned i=0;i<row_words;++i) {
        Word missing=~hit[i];
        if (i==row_words-1) missing&=full_mask;
        while (missing) {
            const unsigned bit=__ffsll(missing)-1;
            const Word index=atomicAdd(total,1ULL);
            if (index<report_limit) holes[index]={q,parameter,i*64+bit};
            missing&=missing-1;
        }
    }
}

__global__ void check_tile(const Word* rows, unsigned first, const unsigned* slopes,
    unsigned count, Word* total, Hole* holes) {
    __shared__ Word row[p*row_words];
    for (unsigned i=threadIdx.x;i<count*row_words;i+=blockDim.x)
        row[i]=rows[std::size_t(blockIdx.x)*count*row_words+i];
    __syncthreads();
    for (unsigned v=threadIdx.x;v<p;v+=blockDim.x)
        check_parameter(row,first+blockIdx.x,v,slopes,count,total,holes);
}

Word cpu_holes(const std::vector<Point>& early,const std::vector<Point>& late,
    const std::vector<unsigned>& offsets,const std::vector<unsigned>& slopes,unsigned q) {
    bool found[p][p]{};
    for (const Point& a:early) {
        const auto b_low=(q+low_order-a.low)%low_order;
        const unsigned carry=(a.low+b_low>=low_order);
        for (auto k=offsets[b_low];k<offsets[b_low+1];++k) {
            const unsigned slope=slopes[a.slope];
            const unsigned top=(a.high+late[k].high+carry)%p;
            for (unsigned v=0;v<p;++v) found[v][(top+v*slope)%p]=true;
        }
    }
    Word count=0;
    for (const auto& row:found)
        count+=std::count(std::begin(row),std::end(row),false);
    return count;
}
}

int main(int argc,char** argv) {
    static_assert(std::endian::native==std::endian::little);
    try {
        if (argc!=5 && argc!=6)
            throw std::invalid_argument("Expected early, late, first row, exclusive end, optional slope limit");
        const unsigned first=std::stoul(argv[3]), stop=std::stoul(argv[4]);
        const unsigned count=argc==6 ? std::stoul(argv[5]) : p;
        if (first>=stop || stop>low_order || !count || count>p)
            throw std::invalid_argument("Unsupported row span or slope limit");
        check_rotations();

        auto early=read_points(argv[1],true);
        const auto late=read_points(argv[2],false);
        std::array<unsigned,p> sizes{};
        for (const Point& x:early) ++sizes[x.slope];
        std::vector<unsigned> slopes(p);
        for (unsigned i=0;i<p;++i) slopes[i]=i;
        std::sort(slopes.begin(),slopes.end(),[&](unsigned a,unsigned b){
            return sizes[a]!=sizes[b] ? sizes[a]>sizes[b] : a<b;
        });
        std::array<unsigned,p> ranks{};
        for (unsigned i=0;i<p;++i) ranks[slopes[i]]=i;
        std::erase_if(early,[&](Point a){return ranks[a.slope]>=count;});
        for (Point& a:early) a.slope=ranks[a.slope];

        std::vector<unsigned> offsets(low_order+1);
        for (const Point& x:late) ++offsets[x.low+1];
        for (unsigned j=1;j<=low_order;++j) offsets[j]+=offsets[j-1];
        Device<Point> d_early(early.size()), d_late(late.size());
        Device<unsigned> d_offsets(offsets.size()),d_slopes(count);
        Device<Word> d_rows(std::size_t(tile_size)*count*row_words),d_total(1);
        Device<Hole> d_holes(report_limit);
        d_early.copy_from(early);
        d_late.copy_from(late);
        d_offsets.copy_from(offsets);
        slopes.resize(count);
        d_slopes.copy_from(slopes);

        std::cout << early.size() << " early projected points and " << late.size()
                  << " late projected points over " << count << " slopes" << std::endl;
        const auto start=std::chrono::steady_clock::now();
        Word total=0;
        for (unsigned q=first;q<stop;) {
            const unsigned length=std::min(tile_size,stop-q);
            cuda_check(cudaMemset(d_rows.pointer,0,std::size_t(length)*count*row_words*sizeof(Word)));
            cuda_check(cudaMemset(d_total.pointer,0,sizeof(Word)));
            build_tile<<<unsigned(early.size()),64>>>(d_early.pointer,d_late.pointer,
                d_offsets.pointer,q,length,count,d_rows.pointer);
            cuda_check(cudaGetLastError());
            check_tile<<<length,256>>>(d_rows.pointer,q,d_slopes.pointer,count,d_total.pointer,d_holes.pointer);
            cuda_check(cudaGetLastError());
            Word holes=0;
            cuda_check(cudaMemcpy(&holes,d_total.pointer,sizeof(Word),cudaMemcpyDeviceToHost));
            if (length==1 && holes!=cpu_holes(early,late,offsets,slopes,q))
                throw std::runtime_error("Device and direct CPU disagree");
            if (holes && holes<=report_limit) {
                std::vector<Hole> records(holes);
                cuda_check(cudaMemcpy(records.data(),d_holes.pointer,holes*sizeof(Hole),cudaMemcpyDeviceToHost));
                for (const auto& entry:records)
                    std::cout << "hole " << entry.q << ' ' << entry.parameter << ' ' << entry.top << '\n';
            }
            total+=holes;
            q+=length;
            const auto time=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
            std::cout << q << '/' << stop << " projected rows, " << total << " holes, "
                      << time << " seconds" << std::endl;
        }
        return total!=0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 2;
    }
}
