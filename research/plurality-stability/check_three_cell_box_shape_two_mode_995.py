'''Directed full-profile weighted two-mode comparison on the .995 width fixture.'''
import argparse
import json
from fractions import Fraction as Q
from functools import cache

from flint import arb, ctx

from check_three_cell_signed_two_mode_no_go_995 import INPUT, gamma_half_tail
from check_three_cell_radial_angular_prices import enclose


def minimum(a,b):
    return min(a.lower(),b.lower()).union(min(a.upper(),b.upper()))


def maximum(a,b):
    return max(a.lower(),b.lower()).union(max(a.upper(),b.upper()))


@cache
def cosine(x):
    return arb(0) if x == Q(1,2) else enclose(x).cos_pi()


@cache
def ratio(p,q):
    # GAC29 and, away from zero cosines, GAC20's single-label variant.
    assert 0<p<=Q(1,2) and 0<q<=Q(1,2)
    c,d=cosine(p),cosine(q)
    def alpha(c):
        return 2*(1+c) if c.is_zero() else minimum(2*(1+c),(1-c*c)/c)
    s=maximum((1-c)/(2*(1+c)),c/(1+c))
    t=maximum((1-d)/(2*(1+d)),d/(1+d))
    K=maximum(maximum(alpha(c)*d,alpha(d)*c),(1-c*d)/(s+t-s*t))
    if not (c.is_zero() or d.is_zero()):
        K=minimum(K,maximum(d/c*(1-c*c),c/d*(1-d*d)))
    assert 0<=K.lower()<=K.upper()<=4
    return K.upper()


@cache
def shape(p,q,mode):
    if p==0 or q==0:
        return ()
    z0=-ratio(p,q)/4
    v=cosine(p+q)
    if mode=="two" or not v>z0:
        return (z0,)
    left=maximum(arb(-1),2*z0-v)
    # Midpoint Jensen bound for the uniform exponential average in (BS3).
    return tuple(left+(v-left)*enclose(Q(j,8))for j in (1,3,5,7))


def curvature(p,q,amin,amax,mode):
    coeff=shape(p,q,mode)
    if not coeff:
        return arb(0)
    # exp(a z) monotone in a for fixed sign of z. For an interval
    # crossing zero the product lower gives a conservative bound.
    return (sum(((amin if z>=0 else amax)*z).exp() for z in coeff)/len(coeff)).lower()


def setup(data,split,rho,d,radial_cut):
    edges=tuple(map(Q,data["survival"]))
    phases=tuple(map(Q,data["single_label_mass"]))
    assert all(0<=x<Q(9,25) for x in phases)
    assert sum((u-v)*x for u,v,x in zip(edges[:-1],edges[1:],phases,strict=True))==Q(1,3)
    x=[]; bins=[]; mass=[]
    for lo,hi,p in zip(edges[:-1],edges[1:],phases,strict=True):
        if hi<radial_cut:
            break
        for j in range(split):
            a=lo+(hi-lo)*Q(j,split)
            b=lo+(hi-lo)*Q(j+1,split)
            s=-enclose(a).log()
            t=-enclose(b).log()
            x.append(p)
            bins.append((s.sqrt(),t.sqrt()))
            mass.append((gamma_half_tail(s/d)-gamma_half_tail(t/d)).lower())
    factor=d*d.sqrt()*arb.pi().sqrt()/2
    assert min(mass)>0 and factor>0
    return x,bins,tuple(m*factor for m in mass)


def check(mode,data,split,radial_cut):
    rho=enclose(Q(data["rate"]))
    d=1-rho*rho
    x,bins,weight=setup(data,split,rho,d,radial_cut)
    beta=tuple((enclose(p)/2).cos_pi()/arb.pi() for p in x)
    sine=tuple((enclose(p)/2).sin_pi() for p in x)
    cosine=tuple((enclose(p)/2).cos_pi() for p in x)
    cap=tuple((enclose(p)).sin_pi()/arb.pi() for p in x)
    A=[arb(0) for _ in x]
    B=[arb(0) for _ in x]
    norm=arb(0)
    for i,xi in enumerate(x):
        for j in range(i,len(x)):
            xj=x[j]
            if xi==xj==0:
                # The actual core/ core loss is already nonnegative.
                continue
            a0=2*rho*bins[i][0]*bins[j][0]/d
            a1=2*rho*bins[i][1]*bins[j][1]/d
            factor=2*rho*weight[i]*weight[j]/(d*d)
            k1=factor*curvature(xi,xj,a0,a1,mode)
            k2=factor*curvature((1-xi)/2,(1-xj)/2,a0,a1,mode)
            norm+=(1 if i==j else 2)*(k1*cap[i]*cap[j]+2*k2*beta[i]*beta[j])
            scale=2*beta[i]*beta[j]
            a=(2*k1+k2)*scale
            b=k2*scale
            A[i]+=a*sine[j]
            B[i]+=b*cosine[j]
            if j!=i:
                A[j]+=a*sine[i]
                B[j]+=b*cosine[i]
    upper=arb(0)
    for i,p in enumerate(x):
        z=B[i]/cosine[i]
        upper+=z
        if p>0:
            upper+=maximum(arb(0),A[i]/sine[i]-z)*sine[i]**2
    loss=(norm-upper).lower()
    print(mode,"panels",len(x),"directed loss lower",float(loss),flush=True)
    return loss


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--split",type=int,default=3)
    parser.add_argument("--cut",default="0.5")
    parser.add_argument("--modes",nargs="+",choices=("two","two-tail"),default=["two-tail"])
    parser.add_argument("--reserve",default="2.70408e-5")
    args=parser.parse_args()
    ctx.prec=120
    data=json.loads(INPUT.read_text())
    for mode in args.modes:
        loss=check(mode,data,args.split,Q(args.cut))
        assert loss>enclose(Q(args.reserve))


if __name__=="__main__":
    main()
