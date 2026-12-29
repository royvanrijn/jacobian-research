// Scalar moments of T_2 on symmetric odd Manin tensors.
// Input and output use standard residues in [0,p).  See the Python driver.
#include <algorithm>
#include <cstdint>
#include <vector>

using u32 = std::uint32_t;
using u64 = std::uint64_t;
using Vec = std::vector<u32>;

struct Field {
    u32 p;
    u32 add(u32 a, u32 b) const { return a+b < p ? a+b : a+b-p; }
    u32 sub(u32 a, u32 b) const { return a < b ? a+p-b : a-b; }
    u32 mul(u32 a, u32 b) const { return u64(a)*b % p; }
    u32 power(u32 a, u32 n) const {
        u32 b = 1;
        for (; n; n >>= 1, a=mul(a,a)) if (n&1) b=mul(b,a);
        return b;
    }
    // With h=floor(b*2^32/p), the estimated quotient is at most one low.
    u32 high(u32 b) const { return (u64(b)<<32)/p; }
    u32 times(u32 a, u32 b, u32 h) const {
        u32 r = a*b-u32((u64(a)*h)>>32)*p;
        return r < p ? r : r-p;
    }
};

struct Transform : Field {
    int k;
    Vec w,h;
    Transform(u32 p, int k, u32 root): Field{p},k(k),w(k),h(k) {
        for (int l=1; l<k; l*=2) {
            u32 step=power(root,k/(2*l)), z=1;
            for (int j=0; j<l; j++, z=mul(z,step)) {
                w[l+j]=z;
                h[l+j]=high(z);
            }
        }
    }
    // Decimation in frequency, with output frequencies in bit-reversed order.
    void forward(Vec& a) const {
        for (int l=k/2; l; l/=2)
            for (int i=0; i<k; i+=2*l)
                for (int j=0; j<l; ++j) {
                    u32 x=a[i+j], y=a[i+j+l];
                    a[i+j]=add(x,y);
                    a[i+j+l]=times(sub(x,y),w[l+j],h[l+j]);
                }
    }
    // Same root with butterflies in reverse order. Reversing the nonzero
    // output indices switches the exponent sign. Kernel absorbs the 1/k.
    void backward(Vec& a) const {
        for (int l=1; l<k; l*=2)
            for (int i=0; i<k; i+=2*l)
                for (int j=0; j<l; ++j) {
                    u32 x=a[i+j], y=times(a[i+j+l],w[l+j],h[l+j]);
                    a[i+j]=add(x,y);
                    a[i+j+l]=sub(x,y);
                }
        std::reverse(a.begin()+1,a.end());
    }
};

extern "C" int moments(int k, u32 p, u32 root, const u32* seed, u32* result) {
    if (k<16 || k>(1<<22) || (k&(k-1)) || p<=u32(k) || p>=(1u<<30)) return 1;
    Transform t(p,k,root);
    if (t.power(root,k/2)!=p-1) return 2;
    const int L=k/2-1;
    Vec a(k), kernel(k), kh(k), fact(k,1), inv(k,1), two(k,1);
    for (int i=1;i<k;i++) {
        fact[i]=t.mul(fact[i-1],i);
        two[i]=t.add(two[i-1],two[i-1]);
    }
    inv[k-1]=t.power(fact[k-1],p-2);
    for (int i=k-1;i>0;i--) inv[i-1]=t.mul(inv[i],i);
    Vec f(seed,seed+L), diag(L), scale(L), divisor(L);
    Vec dh(L), sh(L), ih(L);
    const u32 normalize=t.power(k,p-2);
    for (int i=0;i<L;i++) {
        int j=2*i+1;
        kernel[i]=t.mul(inv[2*i],normalize);
        diag[i]=t.add(two[j],two[k-2-j]);
        scale[i]=t.mul(two[j],fact[k-2-j]);
        divisor[i]=inv[j];
        dh[i]=t.high(diag[i]); sh[i]=t.high(scale[i]); ih[i]=t.high(divisor[i]);
        if (f[i]>=p || f[i]!=f[L-1-i]) return 3;
    }
    t.forward(kernel);
    for (int i=0;i<k;i++) kh[i]=t.high(kernel[i]);
    for (int m=0;m<2*(k/12);m++) {
        result[m]=f[L/2];
        if (m+1==2*(k/12)) break;
        for (int i=0;i<L;i++) a[i]=t.times(f[i],scale[i],sh[i]);
        std::fill(a.begin()+L,a.end(),0);
        t.forward(a);
        for (int i=0;i<k;i++) a[i]=t.times(a[i],kernel[i],kh[i]);
        t.backward(a);
        for (int i=0;i<=L/2;i++) {
            int b=L-1-i;
            u32 r=t.add(t.times(a[b],divisor[i],ih[i]),t.times(a[i],divisor[b],ih[b]));
            f[b]=f[i]=t.add(t.times(f[i],diag[i],dh[i]),r);
        }
    }
    return 0;
}
