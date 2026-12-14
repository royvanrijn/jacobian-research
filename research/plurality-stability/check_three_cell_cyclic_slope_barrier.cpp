// Directed integral test for the cyclic slope barrier.
// g++ -O3 -std=c++17 -ffp-contract=off -fno-fast-math
#include <algorithm>
#include <cassert>
#include <cfloat>
#include <cmath>
#include <cstdio>
#include <limits>
#include <vector>
#if defined(NDEBUG) || defined(__FAST_MATH__)
#error Require assertions and ordinary binary64 operations
#endif
static_assert(FLT_EVAL_METHOD == 0 && std::numeric_limits<double>::is_iec559
              && std::numeric_limits<double>::digits == 53);
using std::max;
using std::min;

// Each elementary endpoint operation below has magnitude below 1e4.
// This padding also covers conversion of a literal or panel endpoint.
constexpr double pad=4.e-12;
struct B {
    double l,h;
    B(double x): B(x,x) {}
    B(double a,double b): l(a-pad),h(b+pad) {
        assert(l>=-9999 && h<=9999 && l<=h);
    }
};
B operator+(B a,B b) { return {a.l+b.l,a.h+b.h}; }
B operator-(B a,B b) { return {a.l-b.h,a.h-b.l}; }
B operator*(B a,B b) {
    double p=a.l*b.l, q=a.l*b.h, r=a.h*b.l, s=a.h*b.h;
    return {min(min(p,q),min(r,s)),max(max(p,q),max(r,s))};
}
B absb(B a) { return {max(0.,max(a.l,-a.h)),max(a.h,-a.l)}; }
B pos(B a) { return {max(0.,a.l),max(0.,a.h)}; }

// exp(-x) to absolute error below 1e-10 for 0 <= x <= 256.
// Degree 16 at x/256, then eight squarings.
double em(double x) {
    assert(x>=0 && x<=256);
    double a=x/256, u=1;
    for(int i=16;i>0;--i) u=1-(u*a)/i;
    for(int i=0;i<8;i++) u=u*u;
    return u;
}
B decay(B a) {
    assert(a.l > -1.e-7);
    return {em(max(0.,a.h))-1.e-10,em(max(0.,a.l))+1.e-10};
}
B sq(B a) { B b=absb(a); return b*b; }
B root(B a) { return {std::sqrt(max(0.,a.l)),std::sqrt(max(0.,a.h))}; }
const B k(.866025403784439), M(.12), t(.28);
B w(B x) { return 1-.30*decay(.75*x); }
B F(B x) { return x-.40*(1-decay(.75*x)); }
struct Panel { B s,ws,fs,mu; };
std::vector<Panel> levels[5];
long long count[5]={}, total=0;
double margin=100;
bool test(B x,B r,int n) {
    int m=700<<n;
    B step(14./m);
    if(levels[n].empty()) for(int i=0;i<m;i++) {
        B s(14.*i/m,14.*(i+1)/m);
        levels[n].push_back({s,w(s),F(s),i<m/7?decay(.5*s*s+.35*s):B(0)});
    }
    const auto &pan=levels[n];
    B z=r*x, wx=w(x), fx=F(x), g=r*fx;
    B q=B(x.l<.4?.70:1.)*decay(.5*z*z);
    B first=0, suffix=0, val=0;
    for(auto &p:pan) first=first+step*p.s*decay(.5*(sq(p.s)+p.s*z+sq(z)));
    first=first+B(0,1.e-10);
    B b=1.5*r*first;
    for(int i=m-1;i>=0;i--) {
        auto &p=pan[i];
        B s=p.s, fs=p.fs, ws=p.ws, u=q*p.mu;
        B d=absb(fs-fx)+(1-r)*fx;
        B lo=decay(.5*sq(root(sq(s-z)+sq(M*d))+M*t));
        B hi=decay(.5*sq(pos(absb(s-z)-M*t)));
        B V2=sq(s)+s*z+sq(z);
        B H2=sq(t+root(sq(fs)+sq(g)+fs*g));
        B P=t*root(V2)+k*(z*fs+s*g);
        B A=decay(.5*V2);
        B al=decay(.5*V2+M*P+.5*M*M*H2);
        B ah=B(1.10517018598809)*decay(.1+.5*V2-M*P);
        B C=.75*z*suffix;
        B row=B(2*lo.l+al.l,2*hi.h+ah.h)*(wx-ws)
               -1.5*z*A*fs-2*k*M*(ah*wx*ws+.5*(A*H2+P*(ah*P)))
               +ws*(3*u-2*pos(u+(s.l<x.h?b:B(0))-2*lo)-4*pos(u-C-.5*al));
        val=val+step*row;
        suffix=suffix+step*A;
    }
    total+=m;
    B res=val+b*fx-1.5*t*first-1.e-9;
    if(res.l>6.e-5) {
        count[n]++;
        margin=min(margin,res.l);
        return true;
    }
    return false;
}
void cover(int i,int j,int n) {
    assert(n<=4);
    int l=50<<n, m=100<<n;
    B x(double(i)/l,double(i+1)/l),r(double(j)/m,double(j+1)/m);
    if(test(x,r,n)) return;
    if(n==4) std::fprintf(stderr,"unresolved x=%f r=%f\n",x.l,r.l);
    for(int a:{0,1}) for(int b:{0,1}) cover(2*i+a,2*j+b,n+1);
}
int main() {
    for(int i=0;i<300;i++) for(int j=93;j<100;j++) cover(i,j,0);
    for(auto c:count) std::printf("%lld ",c);
    std::printf("\n%lld panels, lower margin %.9g\n",total,margin);
}
