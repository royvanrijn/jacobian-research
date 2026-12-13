#include <algorithm>
#include <array>
#include <bitset>
#include <cstdint>
#include <cstdlib>
#include <utility>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

// The only input is the physical pair list, one mask per layer in hex.
// All arithmetic uses the trailing 3p normalization, with N=p^16*u.
namespace {
constexpr int p=257, order=p*p, core=3312, extended=4064;
constexpr std::array<int,9> anchor{4,9,43,115,143,165,199,211,234};
using Sites=std::bitset<2*p>;
using Digits=std::array<int,18>;
struct Mask { Sites bits; int a,b; };
struct Switch { Sites changed; int z,slope; };

void require(bool ok) {
    if (!ok) throw std::runtime_error("invalid depth-16 menu certificate");
}

Digits advance(Digits x,int factor,Digits add={}) {
    int carry=0;
    for (int j=0;j<18;++j) {
        const int n=x[j]*factor+carry+add[j];
        x[j]=(n%p+p)%p;
        carry=(n-x[j])/p;
    }
    return x;
}

Sites parse(const std::string& hex,int layer) {
    require(hex.size()<=65 && !hex.empty());
    Sites result;
    int pos=0;
    for(auto i=hex.rbegin();i!=hex.rend();++i) {
        auto n=std::string("0123456789abcdef").find(*i);
        require(n<16);
        for(int b=0;b<4;++b,++pos) if((n>>b)&1) {
            require(pos<p);
            result.set(layer*p+pos);
        }
    }
    return result;
}

std::vector<Mask> load() {
    Sites allowed;
    for(int layer=0;layer<=1;++layer) {
        int count=0;
        for(int j=0;j<p;++j) {
            if(std::find(anchor.begin(),anchor.end(),j)!=anchor.end()) continue;
            if(!layer || count<240) allowed.set(layer*p+j);
            ++count;
        }
    }
    std::array<Digits,2*p> weights{};
    std::array<int,2*p> derivatives{};
    weights[0][0]=1;
    for(int j=1;j<2*p;++j) {
        const int f=j-3*p;
        const auto& w=weights[j-1];
        weights[j]=advance(w,f);
        derivatives[j]=((derivatives[j-1]*f+w[0]+p*w[1])%order+order)%order;
    }
    std::vector<Mask> masks;
    std::string a,b;
    while(std::cin>>a) {
        require(bool(std::cin>>b));
        const auto sites=parse(a,0)|parse(b,1);
        require((sites&~allowed).none());
        Digits sum{};
        int slope=0;
        for(int j=0;j<2*p;++j) if(sites[j]) {
            sum=advance(sum,1,weights[j]);
            slope=(slope+derivatives[j])%order;
        }
        for(int j=0;j<16;++j) require(sum[j]==0);
        masks.push_back({sites,sum[16]+p*sum[17],slope});
    }
    require(std::cin.eof() && masks.size()==extended);
    for (std::size_t i=0;i<masks.size();++i)
        for (std::size_t j=0;j<i;++j) require(masks[i].bits!=masks[j].bits);
    return masks;
}

// Each histogram stores the zero count and one count per pair of opposite
// differences. A nonzero bin counts unordered pairs in its sign class,
// hence is also the ordered count for either one of the two differences.
constexpr int signs=(p-1)/2, scale=1000000, infinity=257*scale;
struct Histogram {
    std::array<int,signs+1> c{};
    void add(const Histogram& h) {
        for(int i=0;i<=signs;++i) c[i]+=h.c[i];
    }
    // Even the greedy pool has D <= 60*p^2. The scaled numerator
    // is the only expression here that needs more than 64 bits.
    int cost() const {
        long long D=c[0], e=D*D;
        for(int j=1;j<=signs;++j) {
            D+=2*c[j];
            e+=2LL*c[j]*c[j];
        }
        if(!D) return infinity;
        auto num=static_cast<__int128>(scale)*(p*e-D*D);
        return int((num+D*D-1)/(D*D));
    }
};

struct Statistics {
    int minrows=p, minsigns=signs, single=0, failed=0, blind=0, mixed=0, best=0;
    void include(const Statistics& other) {
        minrows=std::min(minrows,other.minrows);
        minsigns=std::min(minsigns,other.minsigns);
        single=std::max(single,other.single);
        failed+=other.failed;
        blind=std::max(blind,other.blind);
        mixed=std::max(mixed,other.mixed);
        best=std::max(best,other.best);
    }
    void report(int size) const {
        std::cout<<size<<" min #rows>=17 "<<minrows<<" min best signs "<<minsigns
                 <<" max best cost "<<single<<" failed (rounded) "<<failed
                 <<" max blind "<<blind<<" mixed17 "<<mixed
                 <<" adaptive threshold "<<best<<'\n';
    }
};

using Rows=std::array<std::vector<Mask>,p>;
Statistics scan(const Rows& rows) {
    Statistics stats;
    std::array<int,p> worst{};
    for(int k=0;k<p;++k) {
        int count=0, maxsigns=0, single=infinity;
        std::array<Histogram,p+1> sizes{};
        int maxn=0;
        for(int x=0;x<p;++x) {
            std::bitset<p> seen;
            std::array<int,p> values;
            int n=0;
            Histogram row;
            for(const auto& m:rows[x]) {
                int v=(m.a+k*m.b)%p;
                if(seen[v]) continue;
                seen.set(v);
                for(int j=0;j<n;++j) {
                    int d=std::abs(v-values[j]);
                    ++row.c[std::min(d,p-d)];
                }
                values[n++]=v;
            }
            row.c[0]=n;
            int occupied=0;
            for(int j=1;j<=signs;++j) occupied+=row.c[j]>0;
            maxsigns=std::max(maxsigns,occupied);
            int price=n>=16?row.cost():infinity;
            worst[x]=std::max(worst[x],price);
            single=std::min(single,price);
            if(n>=17) ++count;
            if(n>=16) sizes[n].add(row);
            maxn=std::max(maxn,n);
        }
        stats.single=std::max(stats.single,single);
        stats.failed+=single>=scale;
        stats.minrows=std::min(stats.minrows,count);
        stats.minsigns=std::min(stats.minsigns,maxsigns);
        Histogram pool;
        int best=infinity;
        for(int n=maxn;n>=16;--n) {
            pool.add(sizes[n]);
            const int price=pool.cost();
            if(n==17) stats.mixed=std::max(stats.mixed,price);
            best=std::min(best,price);
        }
        if(count==0) stats.mixed=infinity;
        stats.best=std::max(stats.best,best);
    }
    stats.blind=*std::min_element(worst.begin(),worst.end());
    return stats;
}
using DigitSet=std::vector<int>;
using Menu=std::array<DigitSet,p>;
Menu menu(const Rows& rows,int k) {
    Menu result;
    for(int x=0;x<p;++x) {
        std::bitset<p> seen;
        for(auto& m:rows[x]) {
            int z=(m.a+k*m.b)%p;
            if(!seen[z]) result[x].push_back(z);
            seen[z]=1;
        }
    }
    std::stable_sort(result.begin(),result.end(),
                     [](auto& a,auto& b){return a.size()>b.size();});
    return result;
}

// A repeated histogram raises that row's weight. Every prefix is a legal law.
int greedy_cost(const Menu& sets) {
    std::array<Histogram,32> hist{};
    for(int i=0;i<32;++i) {
        const auto& a=sets[i];
        hist[i].c[0]=a.size();
        for(int x:a) for(int y:a) if(x<y)
            ++hist[i].c[std::min(y-x,p+x-y)];
    }
    Histogram pool;
    int least=infinity;
    for(int step=0;step<60;++step) {
        int best=infinity,at=0;
        for(int i=0;i<32;++i) {
            Histogram tmp=pool;
            tmp.add(hist[i]);
            int price=tmp.cost();
            if(price<best) { best=price; at=i; }
        }
        pool.add(hist[at]);
        least=std::min(least,best);
    }
    return least;
}

// For translates A_i+t_i, A_j+t_j the overlap at d=t_j-t_i counts x-y=d.
struct Edge {
    std::array<int,p> loss;
    int maximum;
    std::vector<std::pair<int,int>> low;
    void init(const DigitSet& a,const DigitSet& b) {
        loss.fill(0);
        for(int x:a) for(int y:b) ++loss[(x-y+p)%p];
        maximum=*std::max_element(loss.begin(),loss.end());
        for(int& z:loss) z=maximum-z;
        for(int r=0;r<5;++r) for(int d=0;d<p;++d)
            if(loss[d]==r) low.emplace_back(r,d);
    }
};

// The third displacement is the sum of the first two. Any omitted
// displacement already loses at least five, our cap for a triangle.
int deficit(const Edge& a,const Edge& b,const Edge& c) {
    int val=5;
    for(auto [u,i]:a.low) {
        if(u>=val) break;
        for(auto [v,j]:b.low) {
            if(u+v>=val) break;
            val=std::min(val,u+v+c.loss[(i+j)%p]);
        }
    }
    return val;
}

int translate_union(const Menu& sets) {
    constexpr int n=28;
    struct Triangle {int a,b,c;};
    std::vector<Triangle> triangles[6];
    Edge edge[n][n];
    int total=0, energy=0, bound=0;
    for(int i=0;i<n;++i) {
        total+=sets[i].size();
        energy+=sets[i].size();
        for(int j=0;j<i;++j) {
            edge[j][i].init(sets[j],sets[i]);
            energy+=2*edge[j][i].maximum;
        }
        for(int j=1;j<i;++j) for(int a=0;a<j;++a) {
            int d=deficit(edge[a][j],edge[j][i],edge[a][i]);
            if(d) triangles[d].push_back({a,j,i});
        }
        if(i<11) continue;
        // Deduct each pair's overlap loss at most once.
        int saved=0;
        bool used[n][n]{};
        for(int d=5;d>=1;--d) for(auto [a,b,c]:triangles[d]) {
            if(used[a][b]||used[a][c]||used[b][c]) continue;
            used[a][b]=used[a][c]=used[b][c]=true;
            saved+=d;
        }
        int e=energy-2*saved, q=e/total;
        int z=((2*q+1)*total-e+q*(q+1)-1)/(q*(q+1));
        bound=std::max(bound,z);
    }
    return bound;
}

constexpr int union_goal=77, pair_goal=p-union_goal+1;
struct Outcome {
    int cost, bound;
    std::array<DigitSet,4> largest;
};

void check_triples(const std::vector<Outcome>& results) {
    std::vector<std::array<DigitSet,4>> exceptions;
    int bound=p, highest=0;
    for(const auto& item:results) {
        highest=std::max(highest,item.cost);
        bound=std::min(bound,item.bound);
        if(1LL*item.cost*(p-union_goal)>=union_goal*scale)
            exceptions.push_back(item.largest);
    }
    std::cout<<"greedy maximum "<<highest<<" translate bound "<<bound
             <<" exceptional parameters "<<exceptions.size()<<std::endl;
    require(highest==472487 && bound==union_goal && exceptions.size()==560);
    // Compare each unordered pair including the diagonal, for every
    // relative multiplier. Swapping the pair just inverts that multiplier.
    int minimum=p, fallback=0;
    #pragma omp parallel for schedule(dynamic) reduction(min:minimum) reduction(+:fallback)
    for(int j=0;j<int(exceptions.size());++j) {
        for(int u=1;u<p;++u) {
            std::bitset<p> y;
            for(int b:exceptions[j][0]) y.set((u*b)%p);
            for(int i=0;i<=j;++i) {
                int best=0;
                for(const auto& row:exceptions[i]) {
                    std::bitset<p> sums;
                    for(int a:row) sums|=(y<<a)|(y>>(p-a));
                    best=std::max(best,int(sums.count()));
                    if(best>=pair_goal) break;
                    ++fallback;
                }
                minimum=std::min(minimum,best);
            }
        }
    }
    std::cout<<"minimum exceptional pair support "<<minimum<<" retries "<<fallback<<std::endl;
    require(minimum==pair_goal && fallback==8);
}

// A fixed successful pair of rows need not exist in the two-menu version.
void check_pair_limit(const Menu& sets) {
    int peak=0;
    for(const auto& a:sets) for(const auto& b:sets) {
        std::bitset<p> sums;
        for(int x:a) for(int y:b) sums.set((x+y)%p);
        peak=std::max(peak,int(sums.count()));
    }
    std::cout<<"two menus at u=0 maximum pair size "<<peak<<std::endl;
    require(peak==251);
}

// Specialize at zero modulo p^12 after stripping the layer-start
// valuation. The intervening factors lose at most two digits each.
using Wide=unsigned __int128;
constexpr Wide power(int n) { return n==0?1:power(n-1)*p; }
constexpr Wide precision=power(12);
Wide negative(Wide v,int d) {
    return (precision-v*d%precision)%precision;
}

void fresh_scan(const std::vector<Mask>& masks) {
    // At depth sixteen only the two layers before a p^2 jump are marked.
    std::array<int,4> end{};
    int t=15;
    for(int i=1,j=0;i<=23;++i) {
        t+=(t+16+3)/4;
        if(i==5 || i==11 || i==17 || i==23) end[j++]=t;
    }
    std::vector<int> batch(1,-1);
    for(int l=1,j=0;j<t;++l) {
        if(l>p && (l%p==1 || l%p==2)) {
            batch.push_back(-1);
        } else {
            ++j;
            batch.push_back(j<=15?-1:int(std::lower_bound(end.begin(),end.end(),j)-end.begin()));
        }
    }
    int last=int(batch.size())-1;
    require(last==5563 && last<p*p && masks[0].bits.none());
    // Byte tables give the sum of a binary word using at most 65 lookups.
    constexpr int bytes=(2*p+7)/8;
    std::vector<std::array<unsigned char,bytes>> words(masks.size());
    for(int i=1;i<extended;++i) for(int j=0;j<2*p;++j)
        if(masks[i].bits[j]) words[i][j/8]|=1u<<(j%8);
    std::array<int,4> placements{}, deepest{};
    std::array<std::vector<std::pair<int,std::uint64_t>>,4> keys;
    constexpr int nearest[4]={16,83,366,1445};
    constexpr int positions[4]={66,279,1066,4070};
    for(int b=0;b<4;++b) {
        require(std::find(batch.begin(),batch.end(),b)-batch.begin()==nearest[b]);
        keys[b].reserve(std::size_t(positions[b])*(extended-1));
    }
    int e=0;
    Wide unit=1;
    for(int l=last;l>=16;--l) {
        // Normalized by p^e times (N-p*last)!, without discarding the
        // unit multiplier from the preceding layers.
        std::array<Wide,8*bytes> weight{};
        weight[0]=unit;
        for(int j=1;j<p;++j) weight[j]=negative(weight[j-1],p*l-j);
        int b=batch[l];
        if(b>=0 && batch[l-1]==b) {
            ++placements[b];
            for(int j=p;j<2*p;++j) weight[j]=negative(weight[j-1],p*l-j);
            std::array<std::array<Wide,256>,bytes> table;
            for(int k=0;k<bytes;++k) {
                table[k][0]=0;
                for(int bit=0;bit<8;++bit) for(int x=0;x<(1<<bit);++x)
                    table[k][x+(1<<bit)]=table[k][x]+weight[8*k+bit];
            }
            for(int i=1;i<extended;++i) {
                Wide v=0;
                for(int k=0;k<bytes;++k) v+=table[k][words[i][k]];
                v%=precision;
                require(v!=0);
                int extra=0;
                while(v%p==0) { v/=p; ++extra; }
                deepest[b]=std::max(deepest[b],extra);
                require(extra<=5);
                // Keep the valuation plus seven more digits. A coarse
                // collision must have an identical key.
                std::uint64_t digits=v%power(7);
                keys[b].emplace_back(e+extra,digits);
            }
        }
        int d=l-1;
        ++e;
        if(d%p==0) {++e; d/=p;}
        unit=negative(weight[p-1],d);
    }
    for(int b=0;b<4;++b) {
        auto& list=keys[b];
        std::sort(list.begin(),list.end());
        auto repeats=list.size()-(std::unique(list.begin(),list.end())-list.begin());
        std::cout<<"fresh "<<b+1<<" placements "<<placements[b]<<" keys "<<list.size()
                 <<" maximum extra valuation "<<deepest[b]<<" repeats "<<repeats<<std::endl;
        require(repeats==0 && placements[b]==positions[b] && deepest[b]==(b==3?4:3));
    }
}

// Meet in the middle on 44 nonanchor sites of the closest layer of a batch.
// For the first 12 digits the factorial values are independent of u.
std::vector<Wide> guard_catalogue(int layer) {
    std::array<Wide,44> w{};
    Wide weight=1;
    for(int j=0,i=0;i<44;++j) {
        if(j) weight=negative(weight,p*layer-j);
        if(std::find(anchor.begin(),anchor.end(),j)==anchor.end()) w[i++]=weight;
    }
    constexpr int half=1<<22;
    constexpr std::uint64_t mod=power(4);
    std::vector<std::uint64_t> index(half);
    auto subsum=[&](int bits,int offset) {
        Wide v=0;
        while(bits) {
            v+=w[offset+__builtin_ctz(bits)];
            bits&=bits-1;
        }
        return v;
    };
    for(int i=0;i<half;++i)
        index[i]=(std::uint64_t(subsum(i,0)%mod)<<22)|i;
    std::sort(index.begin(),index.end());
    std::vector<Wide> found;
    for(int i=0;i<half;++i) {
        const Wide right=subsum(i,22);
        std::uint64_t key=((mod-right%mod)%mod);
        auto it=std::lower_bound(index.begin(),index.end(),key<<22);
        for(;it!=index.end() && (*it>>22)==key;++it) {
            Wide v=(right+subsum(*it&(half-1),0))%precision;
            require(v%mod==0);
            found.push_back(v/mod);
        }
    }
    return found;
}

void direct_scan() {
    constexpr int expected[][6]={
        // layer, size, maximum row at 6, K at 6, maximum at 7, maximum at 8
        {16,4019,26,878440,3,2}, {83,4000,27,892922,2,2},
        {366,4107,27,838141,4,1}, {1445,4002,26,878149,3,1}
    };
    for(const auto& item:expected) {
        const int l=item[0];
        auto guard=guard_catalogue(l);
        require(int(guard.size())==item[1]);
        std::cout<<"layer "<<l<<" guard "<<guard.size();
        for(int j=0;j<=4;++j) {
            const std::uint64_t mod=power(j);
            std::vector<std::pair<std::uint64_t,int>> list;
            for(Wide v:guard) list.emplace_back(v%mod,v/mod%p);
            std::sort(list.begin(),list.end());
            auto last=std::unique(list.begin(),list.end());
            int maxn=0;
            Histogram pool;
            for(auto i=list.begin();i!=last;) {
                auto k=i;
                while(k!=last && k->first==i->first) {
                    for(auto a=i;a!=k;++a) {
                        int d=k->second-a->second;
                        ++pool.c[std::min(d,p-d)];
                    }
                    ++pool.c[0];
                    ++k;
                }
                maxn=std::max(maxn,int(k-i));
                i=k;
            }
            if(j==0) require(maxn==p && pool.cost()==0);
            if(j==1) require(maxn==item[2] && pool.cost()==item[3]);
            if(j==2 || j==3) require(maxn==item[j+2]);
            if(j==4) require(maxn==1 && pool.cost()==(p-1)*scale &&
                             std::size_t(last-list.begin())==guard.size());
            std::cout<<" | "<<5+j<<" "<<maxn<<" "<<pool.cost()<<" support "<<last-list.begin();
        }
        std::cout<<std::endl;
    }
}
}

int main() {
    const auto masks=load();
    int mindegree=p, minpairs=std::numeric_limits<int>::max(), minchanged=2*p, minfull=order;
    int disjoint=0, failed=0;
    Statistics original, enlarged;
    std::vector<Outcome> results(order);
    int peak=p, fixed=p, extended_peak=p, extended_fixed=p;
    #pragma omp parallel for schedule(dynamic) reduction(min:mindegree,minpairs,minchanged,minfull,peak,fixed,extended_peak,extended_fixed) reduction(|:disjoint,failed)
    for(int h=0;h<p;++h) {
        // At u=h+p*k each row's common low digit is independent of k.
        std::array<std::vector<Mask>,p> rows;
        std::array<std::vector<Mask>,p> extra;
        for(int i=0;i<extended;++i) {
            const auto& m=masks[i];
            const int v=(m.a+h*m.b)%order;
            (i<core ? rows : extra)[v%p].push_back({m.bits,v/p,m.b%p});
        }
        std::vector<Switch> moves;
        for(const auto& row:rows) {
            for(std::size_t i=0;i<row.size();++i) for(std::size_t j=0;j<i;++j) {
                const int z=(row[i].a+p-row[j].a)%p, slope=(row[i].b+p-row[j].b)%p;
                if(z==0 && slope==0) continue;
                auto delta=row[i].bits^row[j].bits;
                minchanged=std::min(minchanged,int(delta.count()));
                moves.push_back({delta,z,slope});
            }
        }
        // Even candidates before testing k are required to intersect.
        // A shared site in the first 64 positions suffices. Otherwise
        // compare the entire symmetric differences, including the other layer.
        std::vector<std::uint64_t> low;
        for(auto& m:moves) {
            auto w=(m.changed&Sites(~std::uint64_t(0))).to_ullong();
            for(std::size_t j=0;j<low.size();++j)
                if(!(w&low[j]) && (moves[j].changed&m.changed).none()) disjoint=1;
            low.push_back(w);
        }
        // Old switch assertions use only the core. For row sizes also
        // test a choice of row depending just on h, before k is known.
        std::array<int,p> worst, extended_worst;
        worst.fill(p);
        extended_worst.fill(p);
        for(int k=0;k<p;++k) {
            int full=0, best=0, extended_best=0;
            for(int x=0;x<p;++x) {
                std::bitset<p> digits;
                for(const auto& m:rows[x]) digits.set((m.a+k*m.b)%p);
                const int size=digits.count();
                full+=size;
                mindegree=std::min(mindegree,size);
                best=std::max(best,size);
                worst[x]=std::min(worst[x],size);
                for(const auto& m:extra[x]) digits.set((m.a+k*m.b)%p);
                extended_best=std::max(extended_best,int(digits.count()));
                extended_worst[x]=std::min(extended_worst[x],int(digits.count()));
            }
            peak=std::min(peak,best);
            extended_peak=std::min(extended_peak,extended_best);
            minfull=std::min(minfull,full);
            std::array<int,129> counts{};
            std::array<Sites,129> shared;
            for(auto& s:shared) s.set();
            for(auto& m:moves) {
                const int z=(m.z+k*m.slope)%p;
                const int d=std::min(z,p-z);
                if(d) {
                    ++counts[d];
                    shared[d]&=m.changed;
                }
            }
            for(int i=1;i<=128;++i) {
                minpairs=std::min(minpairs,counts[i]);
                if(shared[i].any()) failed=1;
            }
        }
        auto first=scan(rows);
        for(int x=0;x<p;++x)
            rows[x].insert(rows[x].end(),extra[x].begin(),extra[x].end());
        auto both=scan(rows);
        for(int k=0;k<p;++k) {
            const auto digits=menu(rows,k);
            if(h==0 && k==0) check_pair_limit(digits);
            results[h+p*k]={greedy_cost(digits),translate_union(digits),{digits[0],digits[1],digits[2],digits[3]}};
        }
        #pragma omp critical
        {
            original.include(first);
            enlarged.include(both);
        }
        fixed=std::min(fixed,*std::max_element(worst.begin(),worst.end()));
        extended_fixed=std::min(extended_fixed,*std::max_element(extended_worst.begin(),extended_worst.end()));
    }
    std::cout<<"core "<<core<<" records "<<masks.size()<<" parameters "<<order
             <<" min row "<<mindegree<<" min support "<<minfull
             <<" min pairs per sign "<<minpairs<<" minimum changed "<<minchanged
             <<" disjoint "<<disjoint<<" one-deletion failure "<<failed<<'\n';
    std::cout<<"core min best row "<<peak<<" preselected "<<fixed
             <<" extended min best row "<<extended_peak<<" preselected "<<extended_fixed<<'\n';
    original.report(core);
    enlarged.report(extended);
    require(original.minrows==19 && original.minsigns==97 && original.single==1190952 &&
            original.failed==907 && original.blind==1600125 && original.mixed==754433 &&
            original.best==725812);
    require(enlarged.minrows==74 && enlarged.minsigns==114 && enlarged.single==796283 &&
            enlarged.failed==0 && enlarged.blind==979927 && enlarged.mixed==642174 &&
            enlarged.best==489027);
    check_triples(results);
    fresh_scan(masks);
    direct_scan();
    require(peak==19 && fixed==17 && extended_peak==24 && extended_fixed==24);
    require(!disjoint && !failed && mindegree==2 && minfull==3189);
    require(minpairs==99 && minchanged==187);
}
