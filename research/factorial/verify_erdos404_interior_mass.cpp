// Exact tests of endpoint transfer for literal factorial layers, plus exponent checks.
// g++ -O3 -std=c++17 verify_erdos404_interior_mass.cpp -o /tmp/interior404
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

using I = std::int64_t;
using Wide = __int128_t;
using Vec = std::vector<I>;

static void check(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

static void exponents() {
    constexpr I p=257, b=21*1000000+64, d=64*1000000;
    check(2*b<d && (d-3*b)*p*(p-1)>2*d*(2*p-1), "sliding margin");
    check(64*(d-b)<43*d && 2*128==p-1, "initial prices");
    // Intersect the slopes of (4), scaling by 255*128.
    constexpr I loss=2*128/(p-1);
    constexpr I intercept=128-loss, slope=256-loss;
    check(intercept*255==slope*127 && slope>128, "endpoint slopes");
    check(2*255-127==383 && 383*512<385*510, "binary exponent");
    check((128*255-127*(128-43))*384==257*128*255 &&
          257*64<43*384, "probability exponent");
    check(385-256==129 && 43-32==11, "prefix exponents");
    check(p*18<p*p && 24+(p+7)/8<p, "base and mask bound");
}

constexpr int p=17, p2=p*p, p3=p*p2, p4=p*p3, p5=p*p4;
static I power(I base, int e, I mod) {
    I out=1;
    while (e--) out=out*base%mod;
    return out;
}

// Choose the first binary mask at each (value mod p^2, derivative mod p) at 0.
static Vec representatives() {
    std::array<int, p> w{}, dw{};
    w[0]=1;
    for (int j=1; j<p; ++j) {
        w[j]=w[j-1]*j%p2;
        dw[j]=(w[j-1]+dw[j-1]*j)%p;
    }
    Vec masks(p3,-1);
    for (int m=0; m<(1<<p); ++m) {
        int a=0, b=0;
        for (int j=0; j<p; ++j) if (m>>j&1) {
            a+=w[j];
            b+=dw[j];
        }
        I& v=masks[a%p2+p2*(b%p)];
        if (v<0) v=m;
    }
    check(*std::min_element(masks.begin(),masks.end())>=0, "missing Taylor labels");
    return masks;
}

struct Layer {
    Vec values;
    I step;
    Layer(I n, I modulus, const Vec& masks) {
        I w=1;
        values.resize(p3);
        for (int j=0; j<p; ++j) {
            for (int i=0; i<p3; ++i)
                if (masks[i]>>j&1) values[i]=(values[i]+w)%modulus;
            w=w*(n+j+1)%modulus;
        }
        step=w;
        Vec hist(p2);
        for (I v: values) ++hist[v%p2];
        for (I count: hist) check(count==p, "uniform through two");
    }
};

static Vec differences(const Vec& values, int mod, I mult) {
    Vec hist(mod);
    for (I a: values) for (I b: values) ++hist[(a-b+mod)*mult%mod];
    return hist;
}

static I suffix_pairs(const Layer& first, const Vec& tail) {
    check(first.step%p==0 && first.step%p2!=0, "first jump");
    I unit=first.step/p;
    I inverse=power(unit,p4-p3-1,p4);
    check(unit*inverse%p4==1,"unit inverse");
    Wide total=0;
    for (I a: first.values) for (I b: first.values)
        if ((b-a)%p==0) total+=tail[((b-a+p5)/p)*inverse%p4];
    // Subtract the uniform count p^18/p^5, since C_4 is one.
    total-=I(p5)*p5*p3;
    check(total>=0 && total<(Wide(1)<<62), "primitive square numerator");
    return I(total);
}

// Three layers before Y. Last jump uses three digits even at v_p(Y)=4.
// Denominators of Z_3(last), Z_4(last two), Z_5(all) are p^3,p^8,p^13.
static void trial(const Vec& masks, int depth) {
    I y=depth==3 ? p3 : p4;
    Layer last(y-p,p3,masks), middle(y-2*p,p4,masks);
    check(last.step==0 && middle.step%p==0 && middle.step%p2!=0,"jump profile");
    Vec d=differences(last.values,p3,1), e=differences(middle.values,p4,1);
    I z3=d[0]-p3;
    check(z3>0 && z3<=(p-1)*p3, "nontrivial terminal cost");
    // Difference histogram of middle+step*last in middle units.
    Vec tail(p4);
    for (I v=0; v<p3; ++v) {
        I shift=middle.step*v%p4;
        for (I i=0; i<p4-shift; ++i) tail[i+shift]+=e[i]*d[v];
        for (I i=p4-shift; i<p4; ++i) tail[i+shift-p4]+=e[i]*d[v];
    }
    I z4=tail[0]-I(p4)*p4;
    check(z4>0 && z4<=z3*p5, "middle cost");
    Wide sum=0;
    int count=depth==3 ? p : 1;
    for (int v=0; v<count; ++v) {
        I n=y+v*p4;
        Layer first(n-3*p,p5,masks);
        I z5=suffix_pairs(first,tail);
        check(z5<=Wide(z4)*p5,"pointwise contraction");
        sum+=z5;
    }
    check(sum>0 && sum<=Wide(z4)*p5,"top digit contraction");
    std::cout << "depth=" << depth << " tested starts=" << count
              << " Z3 numerator=" << z3 << " Z4 numerator=" << z4
              << " sum Z5 numerator=" << I(sum) << '\n';
}

int main() {
    exponents();
    auto masks=representatives();
    trial(masks,3);
    trial(masks,4);
}
