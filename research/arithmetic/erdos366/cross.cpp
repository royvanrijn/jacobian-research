#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>
#include <omp.h>

// Finite verification for the even-power case of Erdos #366.
// All numerical bounds are integers. No probabilistic primality test.
using U=__uint128_t;
using L=uint64_t;
const U CUBE_CAP=U(30)*1000000000000000000ULL;
const U ROOT_CAP=U(51)*1000000000000000000ULL;
const U SIDE_CAP=ROOT_CAP+1;
constexpr unsigned B=1200;
constexpr unsigned DMAX=2*B*B;
constexpr unsigned SIEVE=4000000;
static_assert(U(SIEVE)*SIEVE*SIEVE>SIDE_CAP && SIEVE>DMAX);
static_assert(U(10000)*10000*10000*10000*10000>SIDE_CAP);
std::vector<unsigned> primes;
std::vector<bool> squarefree(SIEVE+1,true);
struct Test{unsigned p,pp;};
std::vector<Test> filters;
void prepare(){
 std::vector<bool> prime(SIEVE+1,true);
 for(L p=2;p<=SIEVE;p++)if(prime[p]){
    primes.push_back(p);
    for(L j=p*p;j<=SIEVE;j+=p)prime[j]=false;
    for(L j=p*p;j<=SIEVE;j+=p*p)squarefree[j]=false;
    if(p>2&&p<=10000) filters.push_back({unsigned(p),unsigned(p*p)});
 }
}
std::string dec(U v){std::string s;do{s=char('0'+v%10)+s;v/=10;}while(v);return s;}
inline bool squareOrCube(U a){
 L l=0,h=L(1)<<33;
 while(l+1<h){L m=(l+h)/2;if(U(m)*m<=a)l=m;else h=m;}
 if(U(l)*l==a)return true;
 l=0;h=1<<22;
 while(l+1<h){L m=(l+h)/2;if(U(m)*m*m<=a)l=m;else h=m;}
 return U(l)*l*l==a;
}
// If the odd part is powerful, then every remaining factor after
// removing primes through 10000 is either a square or a cube:
// multiplicities can sum to at most four, since 10000^5 > 51*10^18+1.
bool oddPowerful(U a){
 assert(a>0 && a<=SIDE_CAP);
 while(!(a&1))a/=2;
 for(auto [p,pp]:filters) {
    if(a==1)return true;
    if((a>>64)==0 && L(a)%p!=0)continue;
    if(a%p==0){
      if(a%pp)return false;
      a/=pp;while(a%p==0)a/=p;
    }
 }
 return squareOrCube(a);
}
// x^2+1 can exceed 128 bits. Reduce x first.
bool zPass(U x){
 for(auto [p,pp]:filters){
   L u=x%pp,z=u*u+1;
   if(z%p==0 && z%pp!=0)return false;
 }
 return true;
}
void hit(const char *kind,U a){
 #pragma omp critical
 std::cout<<"SURVIVOR "<<kind<<" "<<dec(a)<<std::endl;
}
L cube_count=0, cube_hits=0;
void cube_visit(U n,size_t start){
 if(n>1){
   cube_count++;
   if(oddPowerful(n-1)&&oddPowerful(n+1)){
     cube_hits++;hit("cube-full center",n);
   }
 }
 U rest=CUBE_CAP/n;
 for(size_t j=start;j<primes.size();++j){
    U p=primes[j];
    if(p*p*p>rest)break;
    U m=n*p*p*p;
    do{cube_visit(m,j+1);m*=p;}while(m<=CUBE_CAP);
 }
}
// Enumerate convergents of sqrt(D). For squarefree D>1,
// x^2-Du^2=1 implies |x/u-sqrt(D)| < 1/(2u^2).
// The norm of the convergent at index i is (-1)^(i+1) d_{i+1}.
// Check the norm via this exact recurrence to avoid squaring x.
void pell(){
 L visits=0,solutions=0, pairs=0,hits=0;
 #pragma omp parallel for reduction(+:visits,solutions,pairs,hits) schedule(dynamic,256)
 for(unsigned D=2;D<=DMAX;D++){
   if(!squarefree[D]) continue;
   visits++;
   L a0=1;
   a0=L(std::sqrt(double(D)));
   assert(a0*a0<D && D<(a0+1)*(a0+1));
   L a=a0,m=0,d=1;
   U xm=0,x=1,um=1,u=0;
   for(unsigned i=0;;i++){
     U X=x*a+xm,Y=u*a+um;
     if(X>ROOT_CAP)break;
     xm=x;x=X;um=u;u=Y;
     m=d*a-m;
     L num=D-m*m;
     assert(num%d==0);
     d=num/d; a=(a0+m)/d;
     if((i&1)&&d==1){
       assert(X*X==D*Y*Y+1); // mod 2^128
       assert((X%1000000007)*(X%1000000007)%1000000007==(D*(Y%1000000007)*(Y%1000000007)+1)%1000000007);
       solutions++;
       // Every odd prime of D must divide Y for x^2-1 to be powerful.
       if(Y%(D/(1+(D%2==0)))!=0)continue;
       if(oddPowerful(X-1)&&oddPowerful(X+1)){
         pairs++;if(zPass(X)){hits++;hit("Pell fourth power base",X);}
       }
     }
   }
 }
 std::cout<<"small kernels: D "<<visits<<" solutions "<<solutions<<" powerful pairs of odd parts "<<pairs<<" survivors "<<hits<<std::endl;
}
void large(){
 L kernels=0,count=0,passed=0,pairs=0,hits=0;
 #pragma omp parallel for reduction(+:kernels,count,passed,pairs,hits) schedule(dynamic,4)
 for(unsigned b=B+1;b<=SIEVE;b+=2){
    U b3=U(b)*b*b;
    if(b3>SIDE_CAP||!squarefree[b])continue;
    kernels++;
    for(U coeff=b3;coeff<=SIDE_CAP;coeff*=2){
       for(L a=1;;a+=2){
         U h=coeff*a*a;
         if(h>SIDE_CAP)break;
         // h is one of x-1,x+1. Both signs are necessary.
         for(int s:{-1,1}){
             U X=(s<0?h-1:h+1),w=(s<0?h-2:h+2);
             if(X>ROOT_CAP)continue;
             count++;
             bool ok=true;
             for(size_t j=0;j<40;j++){
                auto [p,pp]=filters[j];
                L u=w%pp;
                if(u && u%p==0){ok=false;break;}
                L z=X%pp;
                L v=z*z+1;
                if(v%p==0 && v%pp!=0){ok=false;break;}
             }
             if(!ok)continue;
             passed++;
             if(oddPowerful(w)){
               pairs++;
               if(zPass(X)){hits++;hit("large kernel fourth power base",X);}
             }
         }
       }
    }
 }
 std::cout<<"large kernels: b "<<kernels<<" oriented cases "<<count<<" prefiltered "<<passed<<" powerful other parts "<<pairs<<" survivors "<<hits<<std::endl;
}
int main(){
 prepare();double a=omp_get_wtime();
 // Alternative complete cover 3a+4b+5c for exponents at least three.
 for (U v=1; v*v*v*v*v<=CUBE_CAP; ++v) {
   U v5=v*v*v*v*v;
   for (U w=1; w*w*w*w*v5<=CUBE_CAP; ++w){
     U base=v5*w*w*w*w;
     for (U a0=1; a0*a0*a0*base<=CUBE_CAP; ++a0){
       U n=a0*a0*a0*base;
       if (n==1)continue;
       cube_count++;
       if(oddPowerful(n+1)&&oddPowerful(n-1)){
           cube_hits++;hit("cube-full center",n);
       }
     }
   }
 }
 std::cout<<"cube-full centers > 1: "<<cube_count<<" survivors "<<cube_hits<<std::endl;
 std::cerr<<"elapsed "<<omp_get_wtime()-a<<std::endl;
 pell();
 std::cerr<<"elapsed "<<omp_get_wtime()-a<<std::endl;
 large();
 std::cerr<<"elapsed "<<omp_get_wtime()-a<<std::endl;
}
