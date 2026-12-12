"""Exact signs for common critical values. Only rational operations are needed."""
from check_slope_separation import S, A, t, chi
from math import comb
for d in range(6,10):
    n=d-1
    v=S.Rational(n,d)
    f=chi(d,2).as_expr()
    q=t**n-v**n
    res=S.resultant(f,q,t)
    Z=S.Poly(res.subs(A,1+A),A)
    def signcheck(L):
        return all(c*L[0]>0 for c in L)
    def bern(a,b):
        # Polynomial transformed by A = (a+b*x)/(1+x), multiply by (1+x)^N.
        n=Z.degree()
        p=S.Poly(res.subs(A,a+(b-a)*A),A)
        return signcheck([sum(p.nth(i)*comb(n-i,j-i) for i in range(j+1)) for j in range(n+1)])
    intervals=[bern(S.Rational(10+i,10),S.Rational(11+i,10)) for i in range(10)]
    tail=signcheck(S.Poly(res.subs(A,2+A),A).all_coeffs())
    if not (all(intervals) and tail):
        raise ValueError(d)
    print(d,Z.degree(),sum(intervals),"finite intervals and the tail passed",flush=True)
