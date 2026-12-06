"""Directed Schur guard for the saturated equal-pair first-mode gap."""
from fractions import Fraction as Q
from flint import arb,ctx

ctx.prec=120
PI=arb.pi()
LIMIT=Q(2,5)


def enc(q):
    return arb(q.numerator)/q.denominator


def angle(x):
    return PI*enc(x)/2


def hessian(a,b):
    ca,sa,cb,sb=a.cos(),a.sin(),b.cos(),b.sin()
    root=(1+8*sa**2).sqrt()
    r1=8*sa*ca/root
    r2=(8*(2*a).cos()-r1**2)/root
    cz=ca*cb
    d=2*(2*a).sin()*(2*b).sin()
    haa=cz*(root-1-r2)+2*sa*cb*r1-d
    hab=sa*sb*(1-root)+ca*sb*r1+2*(2*a).cos()*(2*b).cos()
    hbb=cz*(root-1)-d
    return (haa+2*hab+hbb)/4,(haa-2*hab+hbb)/4,(hbb-haa)/4


def verify(cap=LIMIT,constant=Q(3,4)):
    root=(Q(0),cap,Q(0),cap,0)
    todo=[root]
    leaves=0
    saturated=0
    depth=0
    max_sum=arb(-10)
    min_det=arb(10)
    while todo:
        xa,xb,ya,yb,level=todo.pop()
        x0,x1,y0,y1=map(angle,(xa,xb,ya,yb))
        if y1.tan() < 3*x0.tan():
            leaves+=1
            continue
        x,y=x0.union(x1),y0.union(y1)
        ss,dd,sd=hessian(x,y)
        det=(-ss)*(2*enc(constant)-dd)-sd**2
        if ss<0 and det>0:
            leaves+=1
            saturated+=1
            depth=max(depth,level)
            max_sum=max(max_sum,ss.upper())
            min_det=min(min_det,det.lower())
            continue
        assert level<18,(xa,xb,ya,yb,ss,dd,sd,det)
        if xb-xa>=yb-ya:
            mid=(xa+xb)/2
            todo.extend(((xa,mid,ya,yb,level+1),(mid,xb,ya,yb,level+1)))
        else:
            mid=(ya+yb)/2
            todo.extend(((xa,xb,ya,mid,level+1),(xa,xb,mid,yb,level+1)))
    cos0=(PI*enc(cap)).cos()
    cap_bound=(1+1/cos0-cos0)/2
    assert cap_bound<2 and constant<Q(2)
    print("cap",cap,"saturated coefficient",constant,"leaves",leaves,
          "saturated",saturated,"max depth",depth,"sum curvature upper",max_sum,
          "determinant reserve",min_det,"unsaturated coefficient",cap_bound,flush=True)
    return leaves,saturated


if __name__=="__main__":
    verify()
