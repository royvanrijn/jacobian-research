using UWord = unsigned long long;
constexpr unsigned p = 257;
constexpr unsigned row_bits = p*p*p;
constexpr unsigned word_count = (row_bits+63)/64;

// Set the cyclic support twice so a 64-bit slice can cross its last digit.
extern "C" __global__ void scatter(UWord* support,const uint2* points,unsigned size,unsigned u) {
    const unsigned i=threadIdx.x+blockIdx.x*blockDim.x;
    if (i>=size) return;
    const auto pt=points[i];
    unsigned x=pt.x+p*(UWord(u)*pt.y % (p*p));
    if (x>=row_bits) x-=row_bits;
    atomicOr(support+x/64,UWord{1}<<(x%64));
    x+=row_bits;
    atomicOr(support+x/64,UWord{1}<<(x%64));
}

// Each block handles one projected class and a range of words in that class.
// The rotations are the exact correction shifts for that class.
extern "C" __global__ void check(const UWord* support,const uint2* rotations,const unsigned* prefix,
                                  UWord* holes,unsigned parameter) {
    const unsigned row=blockIdx.y;
    const unsigned i=threadIdx.x+blockIdx.x*blockDim.x;
    if (i>=word_count) return;
    UWord found=i+1==word_count?~((UWord{1}<<(row_bits%64))-1):0;
    const unsigned end=prefix[row+1];
    for (unsigned j=prefix[row]; j<end && found!=~UWord{0}; ++j) {
        const auto rotation=rotations[j];
        const auto lo=support[i+rotation.x];
        const auto hi=support[i+rotation.x+1];
        found|=(lo>>rotation.y)|(rotation.y?hi<<(64-rotation.y):0);
    }
    if (found!=~UWord{0}) atomicAdd(holes+parameter,UWord(64-__popcll(found)));
}
