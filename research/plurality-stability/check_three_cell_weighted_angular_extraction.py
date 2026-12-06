'''Directed calibration of label-dependent first and second angular extraction.'''
from fractions import Fraction as Q
from itertools import product

from flint import arb, arb_mat, ctx

from check_three_cell_radial_angular_prices import enclose


RHO = Q(23, 25)
PATCHES = (
    (("47/56", "29/35"), (38, 5, 5)),
    (("45/56", "223/280"), (15, 24, 9)),
    (("223/280", "11/14"), (14, 24, 10)),
)


def extremum(kind, seq):
    values = tuple(seq)
    return kind(v.lower() for v in values).union(kind(v.upper() for v in values))


def maximum(*values):
    return extremum(max, values)


def minimum(*values):
    return extremum(min, values)


def kappa(x, y):
    if x in (0, 1) or y in (0, 1):
        return arb(4)
    c = arb(0) if x==Q(1,2) else abs(enclose(x).cos_pi())
    d = arb(0) if y==Q(1,2) else abs(enclose(y).cos_pi())

    def alpha(c):
        return 2*(1+c) if c.is_zero() else minimum(2*(1+c), (1-c*c)/c)

    v, w = alpha(c), alpha(d)
    if (x-Q(1,2))*(y-Q(1,2))>=0:
        s = maximum((1-c)/(2*(1+c)), c/(1+c))
        t = maximum((1-d)/(2*(1+d)), d/(1+d))
        k = maximum(v*d, w*c, (1-c*d)/(s+t-s*t))
        if not (c.is_zero() or d.is_zero()):
            k = minimum(k, maximum(d/c*(1-c*c), c/d*(1-d*d)))
    else:
        L, M = 2*(1+c), 2*(1+d)
        a = (1-(arb(3)/4).sqrt())/(1+(arb(3)/4).sqrt())
        b = (1-(arb(1)/2).sqrt())/(1+(arb(1)/2).sqrt())
        k = maximum(arb(16)*c*d/3,
                    maximum(L*d,M*c)*(1+a)+L*M*a,
                    8*c*d+maximum(v*d,w*c)*(1+b)+v*w*b,
                    2*(1+c*d))
    return minimum(k,arb(4))


def ratios(a, b):
    r = tuple(y/x for x,y in zip(a,b,strict=True))
    c = tuple((r[i]-r[(i+1)%3])*(r[i]-r[(i+2)%3]) for i in range(3))
    return r,c


def square_deficit(a, b, weight, *, old=False):
    r, c = ratios(a,b)
    N = sum(u*x*x for u,x in zip(c,a,strict=True))
    L = sum(q/w for q,w in zip(r,weight,strict=True))
    M = maximum(arb(0), *(u/(q*w) for u,q,w in zip(c,r,weight,strict=True)))
    return maximum(arb(0),N/(2*(L+M if old else maximum(L,M))))


def gram(a):
    s = tuple(x*x for x in a)
    return arb_mat(3,3,[s[i] if i==j else (s[3-i-j]-s[i]-s[j])/2
                       for i,j in product(range(3),repeat=2)])


def gram_deficit(a,b):
    v, w = arb(2).sqrt(), arb(6).sqrt()
    H = arb_mat([[1/v,1/w],[-1/v,1/w],[arb(0),-2/w]])
    A,B = (H.transpose()*gram(u)*H for u in (a,b))
    h = (A.det()*B.det()).sqrt()
    AB=A*B
    F=(AB[0,0]+AB[1,1]+2*h).sqrt()
    assert h>0 and F>0
    X=(B+h*A.inv())/F

    def cap_prices(C):
        Z=H*C*H.transpose()
        return tuple(maximum(arb(0),2*Z[i,i]+Z[(i+1)%3,(i+2)%3]) for i in range(3))
    return sum(a[i]*b[i]-(u*a[i]**2+v*b[i]**2)/2
               for i,(u,v) in enumerate(zip(cap_prices(X),cap_prices(X.inv()),strict=True)))


def interval_mass(edges, scale):
    def survival(e):
        if e==0:
            return arb(0)
        return (-enclose(e).log()/scale).gamma_upper(arb(3)/2,regularized=1)
    a,b=edges
    result=survival(a)-survival(b)
    assert result>0
    return result


def compare(first,second):
    E,p=first
    F,q=second
    e,f=enclose(RHO),enclose(1-RHO**2)
    a,b=tuple(tuple(enclose(x).sin_pi()/arb.pi() for x in z)for z in (p,q))
    K=(arb(4), *(kappa(x,y) for x,y in zip(p[1:],q[1:],strict=True)))
    assert all(0<=k.lower()<=k.upper()<=4 for k in K[1:])
    # All selected pairs use the fallback for label one. It gives exact K_max=4.
    apex=2*e*(enclose(E[0]).log()*enclose(F[0]).log()).sqrt()/f
    weights=tuple(((4-x)*apex/4).exp() for x in K)
    plain=(arb(1),)*3
    previous=maximum(square_deficit(a,b,plain,old=True),
                     square_deficit(b,a,plain,old=True),gram_deficit(a,b))
    improved=maximum(square_deficit(a,b,weights),square_deficit(b,a,weights))
    extra=improved-previous
    assert extra>0
    scale=f/(1+e)
    integral=e*arb.pi()*scale**3/(2*f*f)*interval_mass(E,scale)*interval_mass(F,scale)
    both_orders=2*extra*integral
    print("first and second widths",p,q,"normalized previous upper",float(previous.upper()),
          "new normalized lower",float(improved.lower()),"added loss lower",float(both_orders.lower()),flush=True)
    return both_orders


def main():
    ctx.prec=300
    patches=tuple((tuple(map(Q,ab)),tuple(Q(n,48)for n in p))for ab,p in PATCHES)
    assert all(1>a>b>0 and min(p)>0 and sum(p)==1 for (a,b),p in patches)
    assert all(max(a[1],b[1])>=min(a[0],b[0])
               for i,(a,_)in enumerate(patches)for b,_ in patches[i+1:])
    masses=tuple(a-b for (a,b),_ in patches)
    complement=tuple((Q(1,3)-sum(m*p[i]for m,(_,p)in zip(masses,patches,strict=True)))/(1-sum(masses))
                     for i in range(3))
    assert min(complement)>0 and sum(complement)==1
    extra=sum(compare(patches[0],other)for other in patches[1:])
    assert extra>enclose(Q("3.5e-7"))
    print("total directed additional loss", float(extra.lower()), flush=True)


if __name__=="__main__":
    main()
