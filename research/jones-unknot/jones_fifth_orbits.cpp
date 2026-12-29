// Four-strand Jones specialization at t=-z, z=exp(2*pi*i/5).
// Build with -std=c++20 -O3 -fsanitize=undefined -fno-sanitize-recover=all.
// All order comparisons and orbit keys are exact. No floating-point arithmetic.
#include <algorithm>
#include <array>
#include <cassert>
#include <compare>
#include <cstdint>
#include <cstdio>
#include <deque>
#include <map>
#include <set>
#include <utility>
#include <vector>

#ifdef NDEBUG
#error Enable assertions
#endif

using namespace std;
using Z = int64_t;

struct R {  // coefficients on 1,z,z^2,z^3
    Z a=0, b=0, c=0, d=0;
    auto operator<=>(const R&) const = default;
    R operator+(R y) const { return {a+y.a,b+y.b,c+y.c,d+y.d}; }
    R operator-() const { return {-a,-b,-c,-d}; }
    R operator-(R y) const { return *this + (-y); }
    R operator*(R y) const {
        Z w = b*y.d+c*y.c+d*y.b;
        return {a*y.a+c*y.d+d*y.c-w,
                a*y.b+b*y.a+d*y.d-w,
                a*y.c+b*y.b+c*y.a-w,
                a*y.d+b*y.c+c*y.b+d*y.a-w};
    }
    R bar() const { return {a-b,-b,d-b,c-b}; }
    R shift() const { return {-d,a-d,b-d,c-d}; }
};
constexpr R one{1}, z{0,1}, t{0,-1};

// With phi=-(z^2+z^3), 2*(a+b*phi)=(2a+b)+b*sqrt(5).
int sign_real(R x) {
    assert(x.b==0 && x.c==x.d);
    Z u=2*x.a-x.c, v=-x.c;
    if (u==0 || v==0 || (u<0)==(v<0)) return (u+v>0)-(u+v<0);
    Z d=u*u-5*v*v;
    return (u>0?1:-1)*((d>0)-(d<0));
}

using Vec = array<R,3>;
struct Mat {
    array<Vec,3> m{};
    auto operator<=>(const Mat&) const = default;
    Vec operator*(const Vec& x) const {
        Vec y{};
        for(int i=0;i<3;i++) for(int j=0;j<3;j++)
            y[i]=y[i]+m[i][j]*x[j];
        return y;
    }
    Mat operator*(const Mat& x) const {
        Mat y{};
        for(int i=0;i<3;i++) for(int j=0;j<3;j++) for(int k=0;k<3;k++)
            y.m[i][j]=y.m[i][j]+m[i][k]*x.m[k][j];
        return y;
    }
};
const Mat I{{Vec{one,{},{}}, Vec{R{},one,{}}, Vec{R{},R{},one}}};
const Mat A{{Vec{z,one,{}},I.m[1],I.m[2]}};
const Mat B{{I.m[0],Vec{t,z,one},I.m[2]}};
const Mat C{{I.m[0],I.m[1],Vec{R{},t,z}}};
const Vec v{R{1,2,2,1},R{2,2,1,0},one};

struct Lift {
    Mat M, folded; // a,b section, with the two-dimensional block at top left
    int w;
    Lift operator*(const Lift& x) const {
        return {M*x.M,folded*x.folded,(w+x.w)%5};
    }
};
const Lift id{I,I,0}, last{C,A,1};
vector<Lift> G;

void stabilizer() {
    G.push_back(id);
    set<Mat> seen{I};
    for(size_t i=0;i<G.size();i++) for(Mat s : {A,B}) {
        Lift h=G[i]*Lift{s,s,1};
        if(seen.insert(h.M).second) G.push_back(h);
    }
    assert(G.size()==600);
    for(const Lift& h:G) assert(h.M*v==v);
}

// Normalize the third coordinate (nonzero) up to fifth roots.
Vec normalize(Vec a) {
    Vec best=a;
    for(int k=1;k<5;k++) {
        for(R& e:a) e=e.shift();
        if(a[2]<best[2]) best=a;
    }
    return best;
}
Vec canonical(Vec a) {
    a=normalize(a);
    Vec best=a;
    for(const Lift& g:G) best=min(best,g.M*a);
    return best;
}

R trace_product(const Mat& x,const Mat& y,int size) {
    R r{};
    for(int i=0;i<size;i++) for(int j=0;j<size;j++)
        r=r+x.m[i][j]*y.m[j][i];
    return r;
}

const R d2=t+one+t.bar(), d4=t*t+d2+t.bar()*t.bar();
const R rhs=t.bar()*t.bar()*(one+t.bar());
Z tests=0, imag_pass=0, hits=0;

// Modulo 1-z, (x,y,w) projects to (x-w,y). The determinant-one
// folded group maps bijectively to SL(2,5). Use this as a second check.
using Key = array<int,4>;
map<Key,R> fold_table;
int mod5(R a) { return ((a.a+a.b+a.c+a.d)%5+5)%5; }
Key quotient(const Mat& x) {
    return {mod5(x.m[0][0]-x.m[2][0]),mod5(x.m[0][1]-x.m[2][1]),
            mod5(x.m[1][0]),mod5(x.m[1][1])};
}
bool reverse_run=false;
void screen(const Lift& W) {
    for(const Lift& g:G) {
        R m=trace_product(W.M,g.M,3);
        int k=3*(W.w+g.w)%5; // unique scalar z^k putting determinant at 1
        for(int i=0;i<k;i++) m=m.shift();
        R part=d4+d2*m;
        tests++;
        // The determinant-one folded trace is real.
        R dif=part-part.bar();
        bool possible=dif==rhs+rhs || dif==-rhs-rhs;
        if(possible) imag_pass++;
        if(!possible && !reverse_run) continue;
        R n=trace_product(W.folded,g.folded,2);
        for(int i=0;i<(5-k)%5;i++) n=n.shift();
        assert(n==n.bar());
        if(reverse_run && possible)
            assert(n==fold_table.at(quotient(W.M*g.M)));
        if(part+n==rhs || part+n==-rhs) hits++;
    }
}
set<Vec> run(bool backwards) {
    reverse_run=backwards;
    tests=imag_pass=hits=0;
    Lift step=backwards ? last*last*last*last : last;
    // Positive controls for the trace and phase conventions.
    Mat u=A*B*C, f=A*B*A;
    const R control=d4+d2*trace_product(u,I,3)+trace_product(f,I,2);
    assert(control==t.bar()+t.bar()*t.bar());
    assert(control!=rhs && control!=-rhs);
    const R phi{0,0,-1,-1};
    assert(sign_real(phi-R{1})==1 && sign_real(phi-R{2})==-1 && sign_real(R{})==0);
    Mat center=u*u*u*u;
    assert(center*v==Vec({z.bar()*v[0],z.bar()*v[1],z.bar()}));
    assert(trace_product(f*f,f*f,2)==z+z);
    vector<Lift> moves;
    vector<Vec> points;
    set<Vec> directions;
    for(const Lift& g:G) {
        Lift h=g*step;
        Vec x=h.M*v;
        if(directions.insert(x).second) {
            points.push_back(x);
            moves.push_back(h);
        }
    }
    assert(moves.size()==120);

    constexpr Z bound=72;
    set<Vec> visited{canonical(v)};
    deque<Lift> todo{id};
    Z growing=0;
    while(!todo.empty()) {
        Lift W=todo.front();
        todo.pop_front();
        screen(W);
        R alpha=(W.M*v)[2], old=alpha*alpha.bar();
        for(size_t j=0;j<moves.size();j++) {
            Vec x=W.M*points[j];
            R r=x[2]*x[2].bar();
            if(sign_real(r-R{bound*bound})>0 || sign_real(r-old)<=0) continue;
            growing++;
            if(visited.insert(canonical(x)).second) todo.push_back(W*moves[j]);
        }
    }
    printf("%s: ", backwards?"C^-1":"C");
    printf("height <= %ld, growing edges %ld, double cosets %zu\n",bound,growing,visited.size());
    printf("determinant-one tests %ld, imaginary matches %ld, unit matches %ld\n",
           tests,imag_pass,hits);
    assert(tests==600*Z(visited.size()) && hits==0);
    assert(visited.size()==45545 && imag_pass==129536 && growing==316862);
    return visited;
}

int main() {
    stabilizer();
    for(const Lift& g:G) if(g.w==0) {
        R n=trace_product(g.M,I,2);
        assert(n==n.bar());
        assert(fold_table.emplace(quotient(g.M),n).second);
    }
    assert(fold_table.size()==120);
    const auto forward=run(false);
    const auto reverse=run(true);
    assert(forward==reverse);
}
