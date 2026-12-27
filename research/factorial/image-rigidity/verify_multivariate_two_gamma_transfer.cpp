// Exact disk verification for two increasing shared unit gaps.
// See MULTIVARIATE_TWO_GAMMA_TRANSFER.md for the matrix and coverage proofs.
#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <cstdlib>
#include <vector>

namespace {
using I = std::int64_t;
using Wide = __int128;
using std::max;
using std::min;
constexpr int bits = 40;
constexpr I unit = I(1) << bits;
constexpr I limit = I(1) << 60;

// Use a floating estimate only as a candidate. The two integer
// comparisons determine the exact result.
I floor_root(Wide a) {
    double z = std::sqrt(static_cast<double>(a));
    if (!(z>=0 && z<0x1p62)) throw std::logic_error("root estimate");
    I m = static_cast<I>(z);
    while (Wide(m) * m > a) --m;
    while (Wide(m + 1) * (m + 1) <= a) ++m;
    return m;
}

struct Split {};
I checked(Wide a) {
    if (a <= -limit || a >= limit) throw Split{};
    return static_cast<I>(a);
}

// (x + i y)/unit is the centre, r/unit the Euclidean radius,
// and m/unit a lower bound for the centre modulus.
struct Ball {
    I x, y, r, m;
    Ball(I a = 0) : x(checked(Wide(a) * unit)), y(0), r(0), m(std::abs(x)) {}
    Ball(I a, I b, I c) : x(checked(a)), y(checked(b)), r(checked(c)),
                          m(floor_root(Wide(x)*x + Wide(y)*y)) {
        if (r < 0) throw std::logic_error("negative radius");
    }
    I outer() const { return m + 1 + r; }
    I inner() const { return m - r; }
};
Ball operator+(const Ball& a, const Ball& b) {
    return {a.x+b.x, a.y+b.y, a.r+b.r};
}
Ball operator-(const Ball& a, const Ball& b) {
    return {a.x-b.x, a.y-b.y, a.r+b.r};
}
Ball operator*(const Ball& a, const Ball& b) {
    Wide x = Wide(a.x)*b.x - Wide(a.y)*b.y;
    Wide y = Wide(a.x)*b.y + Wide(a.y)*b.x;
    Wide r = Wide(a.r)*b.outer() + Wide(b.r)*(a.m+1);
    // Floor each component. Two extra units cover the centre errors.
    return {checked(x >> bits), checked(y >> bits), checked(((r+unit-1) >> bits)+2)};
}
Ball interval(I l, I h) {
    if (l > h) throw std::logic_error("reversed endpoints");
    I c = (l+h) >> 1;
    return {c, 0, h-c};
}
Ball inverse(const Ball& a) {
    if (a.y || a.x <= a.r) throw std::logic_error("nonpositive reciprocal");
    constexpr Wide sq = Wide(unit) * unit;
    return interval(checked(sq/(a.x+a.r)), checked((sq+a.x-a.r-1)/(a.x-a.r)));
}
Ball hull(const Ball& a, const Ball& b) {
    I x = a.x-b.x, y = a.y-b.y;
    I d = floor_root(Wide(x)*x + Wide(y)*y);
    return {(a.x+b.x)>>1, (a.y+b.y)>>1, max(a.r,b.r)+(d>>1)+2};
}
struct Row { Ball p, q, r; };
struct Matrix { Row p, q, r; };
Row operator*(const Row& x, const Matrix& m) {
    return {x.p*m.p.p + x.q*m.q.p + x.r*m.r.p,
            x.p*m.p.q + x.q*m.q.q + x.r*m.r.q,
            x.p*m.p.r + x.q*m.q.r + x.r*m.r.r};
}
Matrix square(const Matrix& m) { return {m.p*m, m.q*m, m.r*m}; }
Row hull(const Row& a, const Row& b) {
    return {hull(a.p,b.p), hull(a.q,b.q), hull(a.r,b.r)};
}

struct Block {
    int H, L, U;
    I xmin, xmax, ymax;
    Block(int h, int l, int u) : H(h), L(l), U(u) {
        I S = H+L, C = I(H+1)*(L+1);
        I margin = (unit+S-2)/(S-1);
        xmin = I(H*L-H-L)*unit/C - margin;
        xmax = unit + margin;
        Wide rad = Wide(H)*(L+1)*(S+2)*unit*unit;
        ymax = (2*(floor_root(rad)+1)+C-1)/C + margin;
    }
};

// First row of the product. The factors act on columns, so we
// accumulate backwards, beginning with the simultaneous shifts.
Row product(const Block& p, Ball x, Ball e) {
    const int H = p.H;
    Ball t = interval(unit/(p.U+1), (unit+p.L)/(p.L+1));
    Ball X = (H+1)*x, a = H+1+2*e;
    Row v{1,0,0};
    for (int i=H-1; i>=1; --i) {
        Ball b = 1+e*(1+(1-H+i)*t);
        Ball d = inverse(a+(i-1)*e);
        Ball eta = (1+e)*d, rem = (H+i*e)*d;
        Ball b1 = inverse(b+e*t), b0 = inverse(b);
        Ball lam = X*inverse(a+i*e);
        Ball w = (v.p+v.q)*lam*b0;
        v = {v.p+w*eta+v.r*lam*b0*b1*t*(1+e), w*rem, v.p+v.r*lam*b1};
    }
    Ball ai = inverse(a);
    Ball eta = (1+e)*ai, rem = (H+e)*ai;
    Ball gam = X*t;
    auto matrix = [&](Ball b) {
        Ball l = inverse(b);
        Ball g = gam*l*inverse(b+e*t);
        return Matrix{{1,0,1},{0,1-a*t*l,1},{g*eta,g*rem,0}};
    };
    // These L-H+1 factors are always present. At offset i from
    // the end of the run the second shape index is j=K-H-i.
    unsigned m = p.L-H+1;
    unsigned block = std::bit_floor(max(1u,m/8));
    for (unsigned i=0; i<m;) {
        unsigned len = min(block, std::bit_floor(m-i));
        I last = 1-H-I(i);
        Ball b = 1+e*(1+interval((last-len+1)*unit,last*unit)*t);
        Matrix W = matrix(b);
        for (unsigned k=1; k<len; k*=2) W = square(W);
        v = v*W;
        i += len;
    }
    // K-L remaining factors. Taking a hull at each bit includes
    // all powers from zero through the sum of the processed bits.
    int width = p.U-p.L;
    if (width) {
        Matrix W = matrix(1+e*interval(2*unit,(width+1)*unit)*t);
        for (int d=1; d<=width; d*=2) {
            v = hull(v, v*W);
            if (2*d<=width) W = square(W);
        }
    }
    return v;
}

struct Edge { I x0, x1, y0, y1; };
bool separates(const Block& p, const Row& v) {
    return Wide(p.H+p.L)*v.p.inner() > 3*v.r.outer();
}
bool off_cut(const Ball& w) {
    return w.x>w.r || std::abs(w.y)>w.r;
}
bool accept(const Block& p, Edge edge, I lo, I hi) {
    try {
        Ball x = interval(edge.x0,edge.x1);
        Ball y = interval(edge.y0,edge.y1);
        Row v = product(p, {x.x,y.x,x.r+y.r}, interval(lo,hi));
        if (!separates(p,v)) return false;
        if (lo == 0) {
            Ball dir = 1+Ball(0, -7*p.H*(unit/256), 0)*y;
            for (int i=0; i<5; ++i) dir = dir*dir;
            if (!off_cut(v.p*dir)) return false;
        }
        return true;
    } catch (Split&) {
        return false;
    }
}
struct Stats { I count=0; int depth=0; };
bool cover(const Block& p, Edge E, I lo, I hi, Stats& stats, int depth=0) {
    if (accept(p,E,lo,hi)) {
        stats.count++;
        stats.depth = max(stats.depth,depth);
        return true;
    }
    if (depth>=32 || stats.count>50000) return false;
    if (E.x1-E.x0+E.y1-E.y0 < 2*(hi-lo)) {
        I m = (lo+hi)/2;
        return cover(p,E,lo,m,stats,depth+1) && cover(p,E,m,hi,stats,depth+1);
    }
    Edge a=E, b=E;
    a.x1=b.x0=(E.x0+E.x1)/2;
    a.y1=b.y0=(E.y0+E.y1)/2;
    return cover(p,a,lo,hi,stats,depth+1) && cover(p,b,lo,hi,stats,depth+1);
}
bool check(const Block& p, Stats& stats) {
    I l=p.xmin, r=p.xmax, y=p.ymax;
    constexpr I top=(unit+13)/14;
    return cover(p,{l,l,0,y},0,top,stats) && cover(p,{r,r,0,y},0,top,stats)
        && cover(p,{l,r,y,y},0,top,stats);
}

void self_test() {
    // At H=K=2 and e=0 the row equals (1+2x/3, 2x/3, 1+x).
    Ball x(0,3*unit/4,0);
    Row v = product(Block(2,2,2),x,0);
    auto contains = [](Ball a, I u, I v) {
        Wide d=Wide(a.x-u)*(a.x-u)+Wide(a.y-v)*(a.y-v);
        return d<=Wide(a.r)*a.r && a.r<unit/100000;
    };
    if (!contains(v.p,unit,unit/2) || !contains(v.q,0,unit/2)
        || !contains(v.r,unit,3*unit/4)
        || separates(Block(3,38,38),Row{0,0,1})
        || separates(Block(3,38,38),Row{1,1,14})
        || off_cut(Ball(-unit,unit/8,unit/4)))
        throw std::logic_error("self-test");
}

bool residual(int H, int K) {
    return H>=3 && H<=17 && K>=H && K<100000 && H+K>40 && 9*(H+K)>H*K;
}
std::vector<Block> partition() {
    std::vector<Block> blocks;
    I count=0;
    for (int h=3; h<=17; ++h) {
        for (int k=h; k<100000;) {
            if (!residual(h,k)) { ++k; continue; }
            int len=std::bit_floor(1u+unsigned(k/(9*h)));
            int u=min(99999,k+len-1);
            while (!residual(h,u)) --u;
            blocks.emplace_back(h,k,u);
            count+=u-k+1;
            k=u+1;
        }
    }
    if (count!=699843) throw std::logic_error("coverage");
    return blocks;
}

bool verify(const Block& p, Stats& total) {
    Stats s{};
    if (check(p,s)) {
        total.count+=s.count;
        total.depth=max(total.depth,s.depth);
        return true;
    }
    if (p.U==p.L) return false;
    int m=(p.L+p.U)/2;
    return verify(Block(p.H,p.L,m),total) && verify(Block(p.H,m+1,p.U),total);
}
} // namespace

int main() {
    self_test();
    const auto blocks=partition();
    std::vector<Stats> results(blocks.size());
    std::vector<int> success(blocks.size());
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
    for (int i=0; i<static_cast<int>(blocks.size()); ++i)
        success[i]=verify(blocks[i],results[i]);

    I pairs=0, boxes=0;
    int depth=0;
    for (std::size_t i=0; i<blocks.size(); ++i) {
        auto p=blocks[i];
        if (!success[i]) {
            std::cerr<<"Uncertified block "<<p.H<<' '<<p.L<<' '<<p.U<<'\n';
            return 1;
        }
        pairs+=p.U-p.L+1;
        boxes+=results[i].count;
        depth=max(depth,results[i].depth);
    }
    std::cout<<pairs<<" pairs, "<<blocks.size()<<" initial blocks, "
             <<boxes<<" boxes, maximum depth "<<depth<<'\n';
}
