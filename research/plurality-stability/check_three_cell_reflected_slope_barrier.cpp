// Directed integral test for the reflected slope barrier.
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
    B(double x): l(x-pad),h(x+pad) {}
    B(double a,double b): l(a-pad),h(b+pad) {}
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
B phi(B v) {
    B a=absb(v);
    return B(.398942280401433)*decay(.5*a*a);
}
const B k(.577350269189626), M(.26), t(.18);
B w(B x) { return 1-.35*decay(.83*x); }
B F(B x) { return x-B(.421686746987952)*(1-decay(.83*x)); }

struct Panel { B s,ws,fs; };
std::vector<Panel> levels[3];
long long count[3]={}, total=0;
double margin=100;
bool test(B x,B r,int n) {
    int m=700<<n;
    B step(14./m);
    if(levels[n].empty()) for(int i=0;i<m;i++) {
        B s(14.*i/m,14.*(i+1)/m);
        levels[n].push_back({s,w(s),F(s)});
    }
    const auto &pan=levels[n];
    B z=r*x, pz=phi(z), wx=w(x), fx=F(x), a=r*fx+t;
    B tail(0,1.e-10);
    B ir=0, val=0;
    for(auto &p:pan) ir=ir+phi(p.s+z)*phi(k*(p.s-z));
    B J=1.5*pz*phi(k*z)-z*(step*ir+tail);
    B obs=r*J;
    for(auto &p:pan) {
        B s=p.s, u=k*(s-z), pr=phi(s+z);
        B d=absb(p.fs-fx)+(1-r)*fx+t;
        B vertical=phi(u+B(-1,1)*M*d);
        B K=(2*phi(s-z)-pr)*vertical;
        B row=K*(wx-p.ws)+2*wx*pr*vertical
              -2*k*pr*absb(u)*phi(u)*p.fs-.4*M*k*pr*d*d;
        if(s.l<x.h) row=row-2*p.ws*pos(obs-K);
        val=val+row;
    }
    total+=m;
    B res=step*val+obs*fx-absb(J)*t-.121*M*pz*a*a-tail;
    if(res.l>0) {
        count[n]++;
        margin=min(margin,res.l);
        return true;
    }
    return false;
}
void cover(int i,int j,int n) {
    assert(n<=2);
    int l=50<<n, m=100<<n;
    B x(double(i)/l,double(i+1)/l),r(double(j)/m,double(j+1)/m);
    if(test(x,r,n)) return;
    if(n==2) std::fprintf(stderr,"unresolved x=%f r=%f\n",x.l,r.l);
    for(int a:{0,1}) for(int b:{0,1}) cover(2*i+a,2*j+b,n+1);
}
int main() {
    for(int i=0;i<300;i++) for(int j=93;j<100;j++) cover(i,j,0);
    for(auto c:count) std::printf("%lld ",c);
    std::printf("\n%lld panels, lower margin %.9g\n",total,margin);
}
