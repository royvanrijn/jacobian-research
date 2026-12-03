// Search physical 248-site masks with constant guard p^10 and slope guard p^3.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using u64 = std::uint64_t;
using u32 = std::uint32_t;
using wide = unsigned __int128;
using iwide = __int128;
namespace fs = std::filesystem;

constexpr u32 p = 257;
constexpr u32 width = 6*p;
constexpr u32 slope_order = p*p*p;
constexpr unsigned slope_bits = 25;
constexpr u32 slope_mask = (1U<<slope_bits)-1;
constexpr unsigned tiles = 64;
constexpr std::array<unsigned,9> anchors{4,9,43,115,143,165,199,211,234};

constexpr wide power(unsigned d) {
    wide out=1;
    while (d--) out *= p;
    return out;
}
constexpr iwide modulus=power(10);
constexpr iwide r1=modulus>>6;
constexpr iwide r2=modulus>>31;
constexpr iwide r3=3*(modulus>>56)/4;

struct Entry {
    u64 key_lo,key_hi,path;
    wide key() const { return (wide(key_hi)<<64)|key_lo; }
    iwide residue(iwide radius) const { return iwide(key()>>slope_bits)-radius; }
    u32 slope() const { return key_lo&slope_mask; }
    bool operator<(const Entry& right) const {
        return key_hi==right.key_hi ? key_lo<right.key_lo : key_hi<right.key_hi;
    }
};
static_assert(sizeof(Entry)==24);

Entry entry(iwide c,iwide radius,u32 b,u64 path) {
    const wide key=(wide(c+radius)<<slope_bits)|b;
    return {u64(key),u64(key>>64),path};
}

struct Weight { iwide constant; u32 slope; };

std::array<Weight,p> weights() {
    std::array<Weight,p> out{};
    out[0]={1,0};
    for (u32 j=1; j<p; ++j) {
        const iwide factor=j-iwide(width);
        iwide constant=(out[j-1].constant*factor)%modulus;
        iwide slope=(iwide(out[j-1].slope)*factor+out[j-1].constant)%slope_order;
        out[j]={constant<0?constant+modulus:constant,
                u32(slope<0?slope+slope_order:slope)};
    }
    return out;
}

struct Group {
    std::vector<Entry> list;
    iwide radius=0;
    unsigned first=0,count=0;
};

Group build_leaf(const std::vector<unsigned>& sites, const std::array<Weight,p>& values,
                 unsigned first,unsigned count) {
    Group out;
    out.radius=modulus/2;
    out.first=first;
    out.count=count;
    out.list.reserve(u64(1)<<count);
    iwide residue=0;
    u32 slope=0;
    for (u64 k=0, mask=0;k<(u64(1)<<count);++k) {
        if (k) {
            unsigned bit=std::countr_zero(k);
            u64 flag=u64(1)<<bit;
            const auto part=values[sites[first+bit]];
            if (mask&flag) {
                residue+=modulus-part.constant;
                slope+=slope_order-part.slope;
            } else {
                residue+=part.constant;
                slope+=part.slope;
            }
            if (residue>=modulus) residue-=modulus;
            if (slope>=slope_order) slope-=slope_order;
            mask^=flag;
        }
        iwide centered=residue>out.radius?residue-modulus:residue;
        out.list.push_back(entry(centered,out.radius,slope,mask));
    }
    std::sort(out.list.begin(),out.list.end());
    return out;
}

template<class Emit>
void merge(const Group& left,const Group& right,iwide radius,bool circular,Emit emit) {
    for (int wrap=circular?-1:0;wrap<=(circular?1:0);++wrap) {
        std::size_t j=right.list.size(),end=j;
        for (std::size_t i=0;i<left.list.size();++i) {
            const Entry& a=left.list[i];
            const iwide x=a.residue(left.radius)-wrap*modulus;
            while (j && x+right.list[j-1].residue(right.radius)>=-radius) --j;
            while (end && x+right.list[end-1].residue(right.radius)>radius) --end;
            for (std::size_t k=j;k<end;++k) {
                const Entry& b=right.list[k];
                u32 slope=a.slope()+b.slope();
                if (slope>=slope_order) slope-=slope_order;
                emit(x+b.residue(right.radius),slope,(u64(i)<<32)|k);
            }
        }
    }
}

Group parents(const Group& left,const Group& right,iwide radius,bool circular,std::size_t reserve) {
    Group out;
    out.radius=radius;
    out.list.reserve(reserve);
    merge(left,right,radius,circular,[&](iwide c,u32 b,u64 path) {
        out.list.push_back(entry(c,radius,b,path));
    });
    if (out.list.size()>=u64(1)<<32) throw std::runtime_error("parent index overflow");
    std::sort(out.list.begin(),out.list.end());
    return out;
}

fs::path file(const fs::path& directory,std::string name,unsigned id) {
    return directory/(name+std::to_string(id)+".bin");
}

template<class Record>
void write(std::ofstream& out,const std::vector<Record>& data) {
    if (!out.write(reinterpret_cast<const char*>(data.data()),data.size()*sizeof(Record)))
        throw std::runtime_error("write failed");
}

template<class Record>
std::vector<Record> read(const fs::path& source) {
    const u64 bytes=fs::file_size(source);
    if (bytes%sizeof(Record)) throw std::runtime_error("incomplete record");
    std::vector<Record> data(bytes/sizeof(Record));
    std::ifstream in(source,std::ios::binary);
    if (!in.read(reinterpret_cast<char*>(data.data()),bytes)) throw std::runtime_error("read failed");
    return data;
}

void first_trace(const Group& g,const fs::path& destination) {
    std::ofstream out(destination,std::ios::binary);
    std::vector<u64> buffer;
    buffer.reserve(1U<<16);
    for (const Entry& x:g.list) {
        buffer.push_back(x.path);
        if (buffer.size()==buffer.capacity()) { write(out,buffer);buffer.clear(); }
    }
    write(out,buffer);
}

struct Top {
    u64 key,path;
    bool operator<(const Top& rhs) const { return key<rhs.key; }
};
static_assert(sizeof(Top)==16);

constexpr u64 cardinality=2*u64(r3)+1;
unsigned tile_for(u64 centered) { return centered*tiles/cardinality; }

void build_top(const fs::path& path,unsigned side) {
    Group left{read<Entry>(file(path,"second_",2*side)),r2};
    Group right{read<Entry>(file(path,"second_",2*side+1)),r2};
    std::array<std::ofstream,tiles> outputs;
    std::array<std::vector<Top>,tiles> buffers;
    for (unsigned j=0;j<tiles;++j) {
        outputs[j].open(file(path,"top_",side*tiles+j),std::ios::binary);
        buffers[j].reserve(1U<<15);
    }
    u64 count=0;
    merge(left,right,r3,false,[&](iwide c,u32 b,u64 route) {
        const u64 center=side ? u64(r3-c) : u64(r3+c);
        const u32 slope=(side&&b)?slope_order-b:b;
        const unsigned tile=tile_for(center);
        buffers[tile].push_back({(center<<slope_bits)|slope,route});
        if (buffers[tile].size()==buffers[tile].capacity()) {
            write(outputs[tile],buffers[tile]);
            buffers[tile].clear();
        }
        ++count;
    });
    for (unsigned j=0;j<tiles;++j) write(outputs[j],buffers[j]);
    std::cerr << "Top " << side << ' ' << count << '\n';
}

using Mask=std::array<u64,5>;

class Trace {
public:
    Trace(const std::array<Group,16>& leaves,const std::vector<unsigned>& sites_,const fs::path& path)
        : groups(leaves),sites(sites_) {
        for (unsigned j=0;j<8;++j) first[j].open(file(path,"first_",j),std::ios::binary);
        for (unsigned j=0;j<4;++j) second[j].open(file(path,"second_",j),std::ios::binary);
    }
    void recover(unsigned side,u64 route,Mask& mask) {
        visit_second(2*side,route>>32,mask);
        visit_second(2*side+1,u32(route),mask);
    }
private:
    const std::array<Group,16>& groups;
    const std::vector<unsigned>& sites;
    std::array<std::ifstream,8> first;
    std::array<std::ifstream,4> second;

    static u64 get(std::ifstream& in,u64 offset) {
        u64 route;
        in.seekg(offset);
        if (!in.read(reinterpret_cast<char*>(&route),sizeof(route)))
            throw std::runtime_error("trace read failed");
        return route;
    }
    void visit_second(unsigned node,u64 index,Mask& mask) {
        u64 code=get(second.at(node),index*sizeof(Entry)+2*sizeof(u64));
        visit_first(2*node,code>>32,mask);
        visit_first(2*node+1,u32(code),mask);
    }
    void visit_first(unsigned node,u64 index,Mask& mask) {
        u64 code=get(first.at(node),index*sizeof(u64));
        visit_leaf(2*node,code>>32,mask);
        visit_leaf(2*node+1,u32(code),mask);
    }
    void visit_leaf(unsigned node,u64 index,Mask& mask) {
        const Group& group=groups.at(node);
        const u64 code=group.list.at(index).path;
        for (unsigned j=0;j<group.count;++j) if ((code>>j)&1) {
            const unsigned site=sites.at(group.first+j);
            const u64 bit=u64(1)<<(site%64);
            if (mask[site/64]&bit) throw std::runtime_error("overlapping mask");
            mask[site/64]|=bit;
        }
    }
};

u64 join_tile(const fs::path& path,unsigned tile,Trace& trace) {
    auto a=read<Top>(file(path,"top_",tile));
    auto b=read<Top>(file(path,"top_",tiles+tile));
    std::sort(a.begin(),a.end());
    std::sort(b.begin(),b.end());
    u64 count=0;
    for (std::size_t i=0,j=0;i<a.size()&&j<b.size();) {
        if (a[i].key<b[j].key) { ++i;continue; }
        if (a[i].key>b[j].key) { ++j;continue; }
        const auto key=a[i].key;
        const auto low_i=i,low_j=j;
        while (i<a.size()&&a[i].key==key) ++i;
        while (j<b.size()&&b[j].key==key) ++j;
        for (std::size_t x=low_i;x<i;++x) for (std::size_t y=low_j;y<j;++y) {
            Mask mask{};
            trace.recover(0,a[x].path,mask);
            trace.recover(1,b[y].path,mask);
            std::cout << std::hex << mask.back();
            for (auto k=mask.rbegin()+1;k!=mask.rend();++k)
                std::cout << std::setfill('0') << std::setw(16) << *k;
            std::cout << std::dec << '\n';
            ++count;
        }
    }
    return count;
}

int main(int argc,char** argv) {
    static_assert(std::endian::native == std::endian::little);
    if (argc!=2) throw std::invalid_argument("expected scratch trace directory");
    const fs::path directory=argv[1];
    const auto values=weights();
    std::vector<unsigned> sites;
    for (unsigned j=0;j<p;++j)
        if (std::find(anchors.begin(),anchors.end(),j)==anchors.end()) sites.push_back(j);
    if (sites.size()!=248) throw std::runtime_error("wrong site count");
    std::array<Group,16> leaves;
    for (unsigned j=0;j<16;++j)
        leaves[j]=build_leaf(sites,values,31*(j/2)+15*(j%2),15+(j%2));
    for (unsigned j=0;j<4;++j) {
        {
            std::array<Group,2> pair;
            for (unsigned k=0;k<2;++k) {
                const unsigned id=2*j+k;
                pair[k]=parents(leaves[2*id],leaves[2*id+1],r1,true,69'000'000);
                first_trace(pair[k],file(directory,"first_",id));
                std::cerr << "First " << id << ' ' << pair[k].list.size() << '\n';
            }
            auto second=parents(pair[0],pair[1],r2,false,138'000'000);
            std::ofstream out(file(directory,"second_",j),std::ios::binary);
            write(out,second.list);
            std::cerr << "Second " << j << ' ' << second.list.size() << '\n';
        }
        if (j%2) build_top(directory,j/2);
    }
    Trace trace(leaves,sites,directory);
    u64 total=0;
    for (unsigned j=0;j<tiles;++j) {
        auto count=join_tile(directory,j,trace);
        total+=count;
        std::cerr << "Tile " << j << ' ' << count << '\n';
    }
    std::cerr << "Auxiliary masks " << total << '\n';
}
