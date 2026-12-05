#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include <cuda/atomic>
#include <cuda_runtime.h>

namespace {
using Word = unsigned long long;
constexpr Word p = 257;
constexpr Word order = p*p*p*p;
constexpr std::uint32_t tile_size = 1U << 28;
constexpr unsigned tile_count = (order + tile_size - 1) / tile_size;
constexpr unsigned bitmap_words = (order + 63) / 64;
constexpr unsigned scan_blocks = 512;

void check(cudaError_t result) {
    if (result != cudaSuccess) throw std::runtime_error(cudaGetErrorString(result));
}

template<class T> struct Device {
    T* data{};
    explicit Device(std::size_t n) { check(cudaMalloc(&data, n*sizeof(T))); }
    ~Device() { cudaFree(data); }
    Device(const Device&) = delete;
    Device& operator=(const Device&) = delete;
    void put(const std::vector<T>& values) {
        check(cudaMemcpy(data, values.data(), values.size()*sizeof(T), cudaMemcpyHostToDevice));
    }
};

struct Point {
    std::uint32_t lo, hi, bits;
    __host__ __device__ Word low() const { return Word(lo) | (Word(bits&1)<<32); }
    __host__ __device__ Word high() const { return Word(hi) | (Word(bits>>1)<<32); }
};
static_assert(sizeof(Point)==12);

Point encode(Word lo, Word hi) {
    return {std::uint32_t(lo), std::uint32_t(hi),
            std::uint32_t((lo>>32) | ((hi>>32)<<1))};
}

std::vector<Point> read_points(const std::filesystem::path& path) {
    std::ifstream input(path, std::ios::binary|std::ios::ate);
    if (!input) throw std::runtime_error("Missing input " + path.string());
    const auto length = input.tellg();
    if (length <= 0 || length % sizeof(Point))
        throw std::runtime_error("Invalid point file length " + path.string());
    std::vector<Point> points(length/sizeof(Point));
    input.seekg(0);
    if (!input.read(reinterpret_cast<char*>(points.data()), length))
        throw std::runtime_error("Short read " + path.string());
    for (Point point : points) {
        if (point.bits > 3 || point.low() >= order || point.high() >= order)
            throw std::runtime_error("Out-of-range point " + path.string());
    }
    return points;
}


Point evaluate_middle_pair(Point zero, Point one, Word parameter) {
    constexpr Word step=p*p*p;
    if (zero.bits>3 || one.bits>3 || zero.low()!=one.low()
        || zero.low()>=order || zero.high()>=order || one.high()>=order)
        throw std::runtime_error("Stable middle point has invalid low data");
    const Word delta=(one.high()+order-zero.high())%order;
    if (delta%step) throw std::runtime_error("Middle slope is not a last digit");
    return encode(zero.low(),(zero.high()+parameter*delta)%order);
}

void self_test_middle_interpolation() {
    constexpr Word step=p*p*p;
    const auto point=evaluate_middle_pair(encode(19,order-step),encode(19,0),4);
    if (point.low()!=19 || point.high()!=3*step)
        throw std::runtime_error("Affine middle interpolation self-test failed");
}

std::vector<Point> read_middle_pair(const std::filesystem::path& zero,
                                  const std::filesystem::path& one, Word parameter) {
    std::ifstream input_zero(zero,std::ios::binary);
    std::ifstream input_one(one,std::ios::binary);
    if (!input_zero || !input_one) throw std::runtime_error("Missing stable middle input");
    constexpr unsigned batch=1U<<20;
    std::vector<Point> a(batch),b(batch),middle;
    middle.reserve(550'000'000);
    while(true) {
        input_zero.read(reinterpret_cast<char*>(a.data()),batch*sizeof(Point));
        input_one.read(reinterpret_cast<char*>(b.data()),batch*sizeof(Point));
        std::streamsize n=input_zero.gcount();
        if (n!=input_one.gcount() || n%sizeof(Point))
            throw std::runtime_error("Unmatched stable middle streams");
        for (std::size_t j=0;j<static_cast<std::size_t>(n)/sizeof(Point);++j)
            middle.push_back(evaluate_middle_pair(a[j],b[j],parameter));
        if (input_zero.eof() && input_one.eof()) break;
        if (!input_zero || !input_one) throw std::runtime_error("Stable middle read failed");
    }
    if(middle.empty())throw std::runtime_error("Empty stable middle input");
    return middle;
}

void sort_middle(std::vector<Point>& points) {
    std::array<std::size_t,tile_count+1> starts{};
    for (Point point : points) ++starts[point.low()/tile_size+1];
    for (unsigned i=1; i<=tile_count; ++i) starts[i] += starts[i-1];
    auto cursors = starts;
    for (unsigned tile=0; tile<tile_count; ++tile) {
        while (cursors[tile]<starts[tile+1]) {
            auto& current=points[cursors[tile]];
            const unsigned destination=current.low()/tile_size;
            if (destination==tile) {
                ++cursors[tile];
            } else {
                std::swap(current, points[cursors[destination]++]);
            }
        }
    }
    #pragma omp parallel for schedule(dynamic)
    for (unsigned i=0; i<tile_count; ++i) {
        std::sort(points.begin()+starts[i], points.begin()+starts[i+1],
            [](Point a, Point b){ return a.low()<b.low(); });
    }
}

struct Range {
    Point shift;
    unsigned start, count;
};
std::vector<Range> queries_for_tile(const std::vector<Point>& middle,
    const std::vector<Point>& shifts, Word left, Word right) {
    std::vector<Range> queries;
    auto bound=[&](Word low){
        return unsigned(std::lower_bound(middle.begin(),middle.end(),low,
            [](Point point, Word value){ return point.low()<value; })-middle.begin());
    };
    for (Point shift : shifts) {
        // The interval is reversed under e.low = -m.low-shift.low mod order.
        const Word start=(2*order-shift.low()-(right-1))%order;
        const Word end=start+right-left;
        const unsigned first=bound(start), last=bound(std::min(end,order));
        if (first<last) queries.push_back({shift,first,last-first});
        if (end>order) {
            const unsigned count=bound(end-order);
            if (count) queries.push_back({shift,0,count});
        }
    }
    return queries;
}

struct Early {
    std::vector<unsigned> offsets;
    std::vector<Word> high;
};

Early pack_early(const std::vector<Point>& points, Word left, Word right) {
    if (points.size()>UINT32_MAX) throw std::runtime_error("Early shard exceeds index range");
    Early out{std::vector<unsigned>(right-left+1),std::vector<Word>(points.size())};
    for (Point point : points) {
        const Word low=point.low();
        if (low<left || low>=right) throw std::runtime_error("Point in wrong early shard");
        ++out.offsets[low-left+1];
    }
    for (std::size_t i=1; i<out.offsets.size(); ++i) out.offsets[i]+=out.offsets[i-1];
    for (Point point : points) out.high[out.offsets[point.low()-left]++]=point.high();
    std::move_backward(out.offsets.begin(),out.offsets.end()-1,out.offsets.end());
    out.offsets[0]=0;
    return out;
}

constexpr Word parameter_order = p*p;
constexpr unsigned parameter_bits = std::bit_width(parameter_order-1);
constexpr Word parameter_mask = (Word{1}<<parameter_bits)-1;

Word interpolation_rank(Point point, Word left, Word right) {
    if (point.low()<left || point.low()>=right)
        throw std::runtime_error("Point in wrong interpolation shard");
    const Word stable = ((point.low()-left)<<parameter_bits) | (point.high()%parameter_order);
    return (stable<<parameter_bits) | (point.high()/parameter_order);
}

void sort_interpolation_ranks(std::vector<Word>& ranks) {
    // The final limb can vary with u. Sort on the stable 45-bit key above it.
    constexpr unsigned radix_bits=15;
    constexpr unsigned radix=1U<<radix_bits;
    std::vector<Word> next(ranks.size());
    std::vector<std::size_t> offsets(radix);
    for (unsigned shift=parameter_bits; shift<2*parameter_bits+28; shift+=radix_bits) {
        const auto digit=[&](Word rank) { return (rank>>shift)&(radix-1); };
        std::fill(offsets.begin(),offsets.end(),0);
        for (Word rank:ranks) ++offsets[digit(rank)];
        std::size_t total=0;
        for (std::size_t& offset:offsets) {
            const auto count=offset;
            offset=total;
            total+=count;
        }
        for (Word rank:ranks) next[offsets[digit(rank)]++]=rank;
        ranks.swap(next);
    }
}

std::vector<Word> read_interpolation_ranks(const std::filesystem::path& path, Word left, Word right) {
    std::vector<Word> ranks;
    {
        const auto points=read_points(path);
        ranks.reserve(points.size());
        for (Point point:points) ranks.push_back(interpolation_rank(point,left,right));
    }
    sort_interpolation_ranks(ranks);
    return ranks;
}

Early interpolate_early(const std::vector<Word>& one, const std::vector<Word>& two,
                        Word left, Word right, Word parameter) {
    if (one.size()!=two.size() || one.size()>UINT32_MAX)
        throw std::runtime_error("Interpolation shard sizes disagree or exceed the index range");
    Early out{std::vector<unsigned>(right-left+1),{}};
    out.high.reserve(one.size());
    const Word parameter_delta=(parameter+parameter_order-1)%parameter_order;
    for (std::size_t i=0; i<one.size();) {
        const Word key=one[i]>>parameter_bits;
        std::size_t end=i;
        for (; end<one.size() && one[end]>>parameter_bits==key; ++end) {
            if (two[end]>>parameter_bits!=key)
                throw std::runtime_error("The stable interpolation key multisets disagree");
        }
        if (end-i==1) {
            const Word initial=one[i]&parameter_mask;
            const Word slope=((two[i]&parameter_mask)+parameter_order-initial)%parameter_order;
            const Word promoted=(initial+parameter_delta*slope)%parameter_order;
            out.high.push_back((key&parameter_mask)+parameter_order*promoted);
            ++out.offsets[(key>>parameter_bits)+1];
        }
        i=end;
    }
    for (std::size_t i=1; i<out.offsets.size(); ++i) out.offsets[i]+=out.offsets[i-1];
    return out;
}

void self_test_interpolation() {
    // The first point wraps its varying limb between u=1 and u=2.
    // The two records at key (8, 0) are ambiguous and must be omitted.
    const std::vector<Point> one{encode(8,0),encode(7,order-1),encode(8,parameter_order)};
    const std::vector<Point> two{encode(8,0),encode(8,parameter_order),encode(7,parameter_order-1)};
    const auto ranks=[](const std::vector<Point>& points) {
        std::vector<Word> packed;
        for (Point point:points) packed.push_back(interpolation_rank(point,7,9));
        sort_interpolation_ranks(packed);
        return packed;
    };
    const auto initial=ranks(one), next=ranks(two);
    const auto zero=interpolate_early(initial,next,7,9,0);
    const auto three=interpolate_early(initial,next,7,9,3);
    if (zero.offsets!=std::vector<unsigned>{0,1,1} || three.offsets!=zero.offsets ||
        zero.high!=std::vector<Word>{order-parameter_order-1} ||
        three.high!=std::vector<Word>{2*parameter_order-1})
        throw std::runtime_error("Affine early interpolation self-test failed");
}

__global__ void join(const Point* middle, Range query, Word early_left,
    const unsigned* offsets, const Word* high_early, Word* bitmap) {
    const unsigned index=blockIdx.x*blockDim.x+threadIdx.x;
    if (index>=query.count) return;
    const Point m=middle[query.start+index];
    const Word lows=m.low()+query.shift.low();
    const unsigned carry=unsigned(lows!=0)+unsigned(lows>order);
    const Word reduced=lows>=order ? lows-order : lows;
    const Word early_low=(reduced ? order-reduced : 0)-early_left;
    const unsigned start=offsets[early_low], end=offsets[early_low+1];
    const Word rest=m.high()+query.shift.high()+carry;
    for (unsigned i=start; i<end; ++i) {
        Word high=high_early[i]+rest;
        if (high>=order) high-=order;
        if (high>=order) high-=order;
        const Word bit=Word{1}<<(high%64);
        cuda::atomic_ref<Word,cuda::thread_scope_device> word(bitmap[high/64]);
        if (!(word.load(cuda::memory_order_relaxed)&bit))
            word.fetch_or(bit,cuda::memory_order_relaxed);
    }
}
__global__ void count_bits(const Word* bitmap, unsigned* totals) {
    __shared__ unsigned sums[256];
    unsigned count=0;
    for (unsigned i=blockIdx.x*blockDim.x+threadIdx.x; i<bitmap_words;
         i+=gridDim.x*blockDim.x) count+=__popcll(bitmap[i]);
    sums[threadIdx.x]=count;
    __syncthreads();
    for (unsigned width=128; width; width/=2) {
        if (threadIdx.x<width) sums[threadIdx.x]+=sums[threadIdx.x+width];
        __syncthreads();
    }
    if (!threadIdx.x) totals[blockIdx.x]=sums[0];
}

Word coverage(const Device<Word>& bitmap, Device<unsigned>& counts) {
    count_bits<<<scan_blocks,256>>>(bitmap.data, counts.data);
    check(cudaGetLastError());
    std::array<unsigned,scan_blocks> partial;
    check(cudaMemcpy(partial.data(),counts.data,sizeof(partial),cudaMemcpyDeviceToHost));
    Word result=0;
    for (unsigned n : partial) result+=n;
    return result;
}

void run_queries(const std::vector<Range>& queries, const Device<Point>& middle, Word left,
    const Early& early, Device<Word>& bitmap) {
    if (early.high.empty()) return;
    Device<unsigned> offsets(early.offsets.size());
    Device<Word> high(early.high.size());
    offsets.put(early.offsets);
    high.put(early.high);
    for (Range query : queries) {
        join<<<(query.count-1)/256+1,256>>>(middle.data,query,left,offsets.data,high.data,bitmap.data);
    }
    check(cudaGetLastError());
    check(cudaDeviceSynchronize());
}

void self_test(Device<Word>& bitmap, Device<unsigned>& counts) {
    // Includes zero, both wrap cases, duplicated labels, and the 33rd bit.
    const std::vector<Point> early{encode(0,0),encode(0,order-6),encode(1,order-1),
          encode(order-1,order-1),encode(order-2,3)};
    std::vector<Point> middle{encode(0,0),encode(0,1),encode(1,order-3),
          encode(order-1,order-2),encode(order-3,order-1),encode(2,0),encode(4,8)};
    const std::vector<Point> shifts{encode(0,0),encode(1,order-2),
          encode(order-1,7),encode(order-2,order-1),encode(4,6)};
    sort_middle(middle);
    Device<Point> dev_middle(middle.size());
    dev_middle.put(middle);
    std::vector<Word> expected;
    for (Point e : early) for (Point m : middle) for (Point t : shifts) {
        const Word lo=e.low()+m.low()+t.low();
        if (!(lo%order)) expected.push_back((e.high()+m.high()+t.high()+lo/order)%order);
    }
    std::sort(expected.begin(),expected.end());
    expected.erase(std::unique(expected.begin(),expected.end()),expected.end());
    for (const auto& bounds : {std::pair<Word,Word>{0,5},{order-5,order}}) {
        const auto [left,right]=bounds;
        std::vector<Point> local;
        for (Point e : early) if (left<=e.low() && e.low()<right) local.push_back(e);
        run_queries(queries_for_tile(middle,shifts,left,right),dev_middle,left,
                    pack_early(local,left,right),bitmap);
    }
    if (coverage(bitmap,counts)!=expected.size())
        throw std::runtime_error("CUDA join self-test count differs from brute force");
    for (Word high : expected) {
        Word word;
        check(cudaMemcpy(&word,bitmap.data+high/64,sizeof(word),cudaMemcpyDeviceToHost));
        if (!(word&(Word{1}<<(high%64))))
            throw std::runtime_error("CUDA join self-test missed a brute force output");
    }
    check(cudaMemset(bitmap.data,0,bitmap_words*sizeof(Word)));
}
} // namespace

int main(int argc, char** argv) try {
    const bool affine_stream=argc==9 && std::string(argv[1])=="--affine";
    const bool interpolate=affine_stream || (argc==8 && std::string(argv[5])=="--interpolate");
    if (argc!=2 && argc!=5 && argc!=6 && !interpolate)
        throw std::runtime_error("usage: checker self-test | MIDDLE EARLY_DIR SHIFTS OUTPUT "
                                 "[MAX_TILES | --interpolate EARLY_U2_DIR PARAMETER] | "
                                 "--affine MIDDLE_U0 MIDDLE_U1 EARLY_U1_DIR EARLY_U2_DIR "
                                 "SHIFTS OUTPUT PARAMETER");
    self_test_interpolation();
    self_test_middle_interpolation();
    const auto parameter=interpolate ? std::stoul(argv[affine_stream?8:7]) : 0;
    if (parameter>=parameter_order) throw std::runtime_error("Invalid interpolation parameter");
    Device<Word> bitmap(bitmap_words);
    Device<unsigned> counts(scan_blocks);
    check(cudaMemset(bitmap.data,0,bitmap_words*sizeof(Word)));
    self_test(bitmap,counts);
    std::cout << "Exact join self-test passed\n" << std::flush;
    if (argc==2) {
        if (std::string(argv[1])!="self-test") throw std::runtime_error("unknown option");
        return 0;
    }
    const unsigned limit=argc==6 ? std::stoul(argv[5]) : tile_count;
    if (limit==0 || limit>tile_count) throw std::runtime_error("Invalid number of tiles");
    const auto begin=std::chrono::steady_clock::now();
    auto middle=affine_stream ? read_middle_pair(argv[2],argv[3],parameter)
                              : read_points(argv[1]);
    sort_middle(middle);
    auto shifts=read_points(argv[affine_stream?6:3]);
    if (middle.size() > UINT32_MAX) throw std::runtime_error("Middle list exceeds index range");
    std::array<std::vector<Range>,tile_count> queries;
    for (unsigned tile=0; tile<limit; ++tile) {
        const Word left=Word(tile)*tile_size, right=std::min(order,left+tile_size);
        queries[tile]=queries_for_tile(middle,shifts,left,right);
    }
    Device<Point> dev_middle(middle.size());
    dev_middle.put(middle);
    std::cout << middle.size() << " middle records, " << shifts.size() << " independent shifts\n";
    std::vector<Point>().swap(middle);
    Word found=0;
    for (unsigned tile=0; tile<limit && found<order; ++tile) {
        const auto name="tile_"+std::to_string(tile)+".bin";
        const auto path=std::filesystem::path(argv[affine_stream?4:2])/name;
        const Word left=Word(tile)*tile_size, right=std::min(order,left+tile_size);
        const auto early=interpolate
            ? interpolate_early(read_interpolation_ranks(path,left,right),
                read_interpolation_ranks(std::filesystem::path(argv[affine_stream?5:6])/name,left,right),
                left,right,parameter)
            : pack_early(read_points(path),left,right);
        run_queries(queries[tile],dev_middle,left,early,bitmap);
        found=coverage(bitmap,counts);
        const double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();
        std::cout << "Tile " << tile << ", " << early.high.size() << " early records, "
                  << order-found << " holes, " << seconds << " seconds\n" << std::flush;
    }
    std::vector<Word> host(bitmap_words);
    check(cudaMemcpy(host.data(),bitmap.data,host.size()*sizeof(Word),cudaMemcpyDeviceToHost));
    Word host_count=0;
    for (Word word : host) host_count+=std::popcount(word);
    if (host_count!=found) throw std::runtime_error("Host bitmap count differs from CUDA");
    if (affine_stream && found==order) {
        for (std::size_t j=0;j+1<host.size();++j)
            if (host[j]!=~Word{0}) throw std::runtime_error("A completed bitmap has an empty bit");
        const auto last_bits=order%64;
        if (host.back()!=(last_bits?(Word{1}<<last_bits)-1:~Word{0}))
            throw std::runtime_error("The final bitmap word is not exact");
    }
    std::ofstream output(argv[affine_stream?7:4],std::ios::binary);
    output.write(reinterpret_cast<const char*>(host.data()),host.size()*sizeof(Word));
    if (!output) throw std::runtime_error("Could not write result bitmap");
    return found==order ? 0 : 1;
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 2;
}
