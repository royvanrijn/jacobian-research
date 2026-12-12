"""Prime-neighbour certificate for the recurrence in elliptic_factorial_scales.md.
Use Python 3 and SymPy. All checks use exact integers. Keep assertions enabled."""
from math import isqrt, prod
from check_elliptic_recurrence import recurrence
import sympy as sp

def prime_by_division(n):
    return n>=2 and all(n%d for d in range(2,isqrt(n)+1))

def shift(a,h=1):
    return [0]*h+a

def combination(p,*terms):
    out=[0]*max(len(a) for c,a in terms)
    for c,a in terms:
        for i,v in enumerate(a): out[i]+=c*v
    return [v%p for v in out]

def row(k,p):
    def coordinate(b):
        A=[[1-b],[b]]
        for j in range(k-1):
            A.append(combination(p,(2,A[j+1]),(3,A[j]),(-6*(2*j+1),shift(A[j])),
                          (4*j,shift(A[j-1])),(-36*j*(j-1),shift(A[j-2],2))))
        return A[k]
    return coordinate(0),coordinate(1)

def trim(a):
    while a and a[-1]==0:a.pop()
    return a

def coprime(a,b,p):
    a=trim(a[:]);b=trim(b[:])
    while b:
        inv=pow(b[-1],-1,p)
        while len(a)>=len(b):
            c=a[-1]*inv%p
            h=len(a)-len(b)
            for i,v in enumerate(b):
                a[h+i]=(a[h+i]-c*v)%p
            trim(a)
        a,b=b,a
    return len(a)==1

def factor(j,p):
    return 2*j+7 if p%3==1 else j*(j+7)+27

def local_check(p,j):
    return p>=5 and p>j and factor(j,p)%p!=0 and coprime(*row(j,p),p)

def check_tops():
    # Directly compare characteristic-zero and mod-p directions.
    W=recurrence(110)
    for p in range(5,56):
        if not prime_by_division(p):continue
        for j in range(p):
            k=p+j
            m=k//2
            f,g=W[k]
            B=-2*g
            A=f+g
            if j%2 and p%3==2:
                B=B*sp.Poly(B.gens[0],B.gens[0])
            assert max(A.degree(),B.degree())==m
            if factor(j,p)%p==0:continue
            u,v=int(A.nth(m)),int(B.nth(m))
            assert u%p==v%p==0
            d=p//3+j//2+int(p%3==2 and j%2==1)
            assert all(int(A.nth(i))%p==int(B.nth(i))%p==0 for i in range(d+1,m+1))
            a,b=int(A.nth(d)),int(B.nth(d))
            assert (u//p*b-v//p*a)%p!=0,(p,j,u,v,a,b)
            assert coprime(*row(j,p),p)==(W[j][0].set_modulus(p).gcd(W[j][1].set_modulus(p)).degree()==0)
    print("Leading directions checked for primes through 53 and all offsets below the prime")

def initial(N):
    W=recurrence(N)
    res=[1,1]+[abs(int(f.resultant(g))) for f,g in W[2:]]
    assert all(res)
    return res

def fixed_offsets(R):
    # All primes violating the sufficient test for the first eleven offsets.
    # Factorization is verified by multiplication and trial division.
    exceptional=set()
    for j in range(11):
        n=R[j]*(2*j+7)*(j*(j+7)+27)
        fac=sp.factorint(n)
        assert prod(int(p)**e for p,e in fac.items())==n
        for p in map(int,fac):
            assert prime_by_division(p)
            if p>max(3,j) and (R[j]*factor(j,p))%p==0 and p+j>198:
                exceptional.add(p+j)
    print("Exceptions above 198 to the first prime test and replacement (p,j)")
    for k in sorted(exceptional):
        for j in range(1000):
            p=k-j
            if prime_by_division(p) and local_check(p,j):
                print(k, p, j)
                break
        else:raise AssertionError(k)

def interval(R,N=1000000):
    prime=bytearray([1])*(N+1)
    prime[0]=prime[1]=0
    for p in range(2,isqrt(N)+1):
        if prime[p]:
            prime[p*p::p]=bytes((N-p*p)//p+1)
    previous=[0]*(N+1)
    last=0
    for k in range(N+1):
        if prime[k]:last=k
        previous[k]=last
    maximum=0
    extra=0
    for k in range(199,N+1):
        p=previous[k]
        while p>k//2:
            j=k-p
            if j<len(R):
                ok=R[j]%p and factor(j,p)%p
            else:
                extra+=1
                ok=local_check(p,j)
            if ok:break
            p=previous[p-1]
        assert p>k//2,k
        maximum=max(maximum,k-p)
    print("Every k from 199 through",N,"passes. Maximum offset",maximum,"direct short modular tests",extra)

if __name__=="__main__":
    assert __debug__
    check_tops()
    R=initial(40)
    fixed_offsets(R)
    interval(R)
