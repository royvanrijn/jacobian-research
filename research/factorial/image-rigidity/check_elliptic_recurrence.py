"""Exact checks for the elliptic recurrence note. Run with Python 3 and SymPy.
The polynomial basis is W0,W1. Write Wk = fk W0 + gk W1.
Integer smoothness bounds are proved in the accompanying note."""
from math import gcd,isqrt,prod
import sympy as sp

S0=(2,3,5,7,11,13,17,19,23,29)
S=S0+(97,557)

def smooth(n,S):
    assert n>0
    for p in S:
        while n%p==0:n//=p
    return n==1

def fund(d):
    """First convergent giving Pell norm +1, using complete quotients."""
    r=isqrt(d)
    assert r*r<d
    m,c,a=0,1,r
    P,Q,p,q=1,0,a,1
    j=1
    while True:
        m=c*a-m
        assert (d-m*m)%c==0
        c=(d-m*m)//c
        # The norm of the current convergent is (-1)^j times this c.
        if c==1 and j%2==0:
            assert p*p-d*q*q==1
            return p,q
        a=(r+m)//c
        P,Q,p,q=p,q,a*p+P,a*q+Q
        j+=1

def smooth_pairs(S):
    T,U=set(),set()
    for mask in range(1,1<<len(S)):
        d=prod(p for j,p in enumerate(S) if mask>>j&1)
        a,b=fund(d)
        if not smooth(b,S):continue
        C=1
        for p in S:
            last,cur=0,1
            while cur%p: last,cur=cur,2*a*cur-last
            while cur%p==0:cur//=p;C*=p
        x,y=a,b
        n=1
        while y<=b*C*n:
            if smooth(y,S):
                if x%2==1:T.add((x+1)//2)
                U.add(x+1)
            n+=1
            x,y=a*x+d*b*y,b*x+a*y
    for group,dif in ((T,1),(U,2)):
        for top in group:
            assert smooth(top,S) and smooth(top-dif,S)
        assert sorted(k for k in group if k<=10000)==[k for k in range(1+dif,10001) if smooth(k,S) and smooth(k-dif,S)]
    return T,U

def recurrence(N,mod=None):
    t=sp.symbols('t')
    one=sp.Poly(1,t,modulus=mod) if mod else sp.Poly(1,t)
    x=sp.Poly(t,t,domain=one.domain)
    W=[(one,0*one),(0*one,one)]
    for k in range(N-1):
        W.append(tuple(2*W[k+1][i]+(3-6*(2*k+1)*x)*W[k][i]+(4*k*x*W[k-1][i] if k else 0)
                   -(36*k*(k-1)*x*x*W[k-2][i] if k>=2 else 0) for i in [0,1]))
    return W

def initial_risks():
    W=recurrence(9)
    R=[1,1]+[abs(int(f.resultant(g))) for f,g in W[2:]]
    print("Integer resultants, with 1 at the two basis rows",R)
    assert R[2:6]==[2,52,2**7*97,2**9*3*5*557]
    return R

def count_large(k,R):
    # At residual indices j<10 strip allowed primes, including the full resultant.
    contaminated=0
    for j in range(len(R)):
        y=k-j
        assert y>0
        allow=prod(S0)*R[j]
        while (g:=gcd(y,allow))>1:y//=g
        if y>1:contaminated+=1
    return contaminated

def modcheck(bound):
    prime=1000003
    assert sp.isprime(prime)
    W=recurrence(bound,prime)
    for k,(f,g) in enumerate(W):
        assert (f if k%2==0 else g).degree()==k//2
        assert f.gcd(g).degree()==0,k
    print("Coprime by full-degree reduction through",bound,"modulo",prime)

def dyadic_check(N=68):
    W=recurrence(N)
    w=sp.symbols('w')
    for n,(f,g) in enumerate(W):
        j=n//2
        primary=(f,g)[n%2]
        poly=sp.Poly(primary.as_expr().subs(primary.gens[0],(w+1)/2).expand(),w,domain='ZZ')
        assert poly.degree()==j and int(poly.LC())%2==1
        def weight(P):
            return min((abs(int(x))&-abs(int(x))).bit_length()*2-2+i[0] for i,x in P.terms() if x)
        assert weight(poly)==j
        if n%4<2:chosen=primary
        else:chosen=(g,f)[n%2]
        pp=sp.Poly(chosen.as_expr().subs(chosen.gens[0],(w+1)/2).expand(),w,domain='ZZ')
        a=int(pp.nth(0))
        v=(abs(a)&-abs(a)).bit_length()-1
        assert v==n//4+int(n%4>=2)
        assert weight(pp)==2*v
    print('Dyadic lower bounds checked through',N)

if __name__=='__main__':
    R=initial_risks()
    T,U=smooth_pairs(S)
    print("Difference 1 and 2, counts and maxima",len(T),max(T),len(U),max(U))
    assert (len(T),max(T),len(U),max(U))==(436,177182721,533,354365442)
    candidates={x+j for x in T|U for j in range(5)}
    print('Candidate superset size before screening',len(candidates))
    for j in range(6,11):
        candidates={k for k in candidates if k<10 or count_large(k,R[:j])<=3}
        print('After offsets 0 through',j-1,'remaining',len(candidates),'maximum',max(candidates))
    assert max(candidates)==198
    modcheck(max(candidates))
    dyadic_check()
