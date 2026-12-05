"""Directed obstruction for local width and phase covariance at rate .95."""
from fractions import Fraction as Q
from pathlib import Path
import json

from flint import arb, arb_mat, ctx
from check_three_cell_aligned_pair_midpoint import cosine_weights
from check_three_cell_individual_phase_projection import probe_polynomial
from check_three_cell_phase_price_obstruction import gamma_survival
from check_three_cell_radial_angular_prices import enclose, moments
from check_three_cell_sharp_aligned_pair import WITNESSES

DATA=Path(__file__).with_name("three_cell_frechet_local_width_laws.json")
R=Q(19,20)
HEAD=300


def fixture():
    raw=json.loads(DATA.read_text())
    q,w=([Q(x) for x in raw[k]] for k in ("q","w"))
    assert len(q)==len(w)==48 and min(q)>0 and max(q)<1
    assert sum(q)==16 and sum(w)==0
    assert all(v*v <= p*(1-p) for p,v in zip(q,w,strict=True))
    return q,w


def individual_threshold(rate):
    x=enclose(rate)
    pi=arb.pi()
    q0=enclose(Q(4307,10000))
    q1=enclose(Q(4308,10000))
    cdf=lambda a:(1+(a/arb(2).sqrt()).erf())/2
    assert cdf(q0)<arb(2)/3<cdf(q1)
    n=4096
    step=x.asin()/n
    lo=step*sum((-q1*q1/(1+(j*step).sin())).exp() for j in range(n))/(2*pi)
    hi=step*sum((-q0*q0/(1+(j*step).sin())).exp() for j in range(1,n+1))/(2*pi)
    s=3*((-x).acos()**2-(x/2).acos()**2)/(4*pi*pi)
    return (s-2*hi).lower(),(s-2*lo).upper(),s


def gamma_masses(edges,scale):
    def survival(e):
        if e==0:
            return [arb(0)]*(HEAD+1)
        arg=-enclose(e).log()/scale
        return [(-arg).exp(),*gamma_survival(arg,HEAD)]
    vals=list(map(survival,edges))
    return arb_mat(HEAD+1,len(edges)-1,[a[n]-b[n] for n in range(HEAD+1)
                                       for a,b in zip(vals,vals[1:])])


def feature_tables(q,w,pure0,pure1):
    angle=[]
    reference=[]
    theta=[v*v/(p*(1-p)) for p,v in zip(q,w,strict=True)]
    dp=pure1-pure0
    for p,v,t in zip(q,w,theta,strict=True):
        center=pure0+dp*p
        width0=enclose(center)
        shift0=enclose(dp*v)
        row=[width0,shift0,arb(0)]
        truth=[width0]
        e=enclose(p)
        k=enclose(t)
        sig=enclose(t*(1-t)).sqrt()
        for m in range(1,HEAD+1):
            start=arb.sin_pi(enclose(m*pure0))
            stop=arb.sin_pi(enclose(m*pure1))
            mean_pure=(1-e)*start+e*stop
            s=arb.sin_pi(m*width0)
            h=s+k*(mean_pure-s)
            u=enclose(v)*(stop-start)
            g=sig*(mean_pure-s)
            row.extend((h,u,g))
            truth.append(s)
        angle.append(row)
        reference.append(truth)
    return arb_mat(angle),arb_mat(reference)


def energies(masses,weights,q,w,pure0,pure1):
    sr,x=feature_tables(q,w,pure0,pure1)
    altered=masses*sr
    original=masses*x
    fake,true=arb(0),arb(0)
    pi=arb.pi()
    for n in range(HEAD+1):
        for m,a in cosine_weights(n):
            factor=weights[n]*enclose(a)
            if m:
                factor/=(m*pi)**2
            fake+=factor*sum(altered[n,3*m+i]**2 for i in range(3))
            true+=factor*original[n,m]**2
    return fake-arb(1)/9,true-arb(1)/9


def integrate_probe(phi,q,edges):
    values=[]
    for a,b in zip(edges,edges[1:]):
        left=(-enclose(a).log()).sqrt()
        right=(-enclose(b).log()).sqrt() if b else None
        seq=moments(arb(1),left,right,phi.degree()+1)
        values.append(sum(c*w for c,w in zip(phi.coeffs(),seq[1:],strict=True)))
    return sum(enclose(z-Q(1,3))*g for z,g in zip(q,values,strict=True))


def main():
    ctx.prec=640
    q,w=fixture()
    r=enclose(R)
    d=1-r*r
    edges=[Q(i,48) for i in range(48,-1,-1)]
    masses=gamma_masses(edges,d)
    weights=[d,d*r*arb.pi()/2]
    for n in range(2,HEAD+1):
        weights.append(weights[n-2]*enclose(R*R*Q(n,n-1)))
    tail=(1+r)*r**(HEAD+1)
    a0,q0=energies(masses,weights,q,w,Q(1,2),Q(0))
    a1,q1=energies(masses,weights,q,w,Q(0),Q(1))
    dmin,dmax,whole=individual_threshold(R)
    assert dmin>enclose(Q("0.1656877")) and dmax<enclose(Q("0.1657156"))
    assert a0>enclose(Q("0.1727512")) and a1>enclose(Q("0.1660007"))
    assert a0>dmax and a1>dmax

    assert whole-2*a0-a1-tail>enclose(Q("0.00658"))
    assert q1+tail<enclose(Q("0.132195")) and q1+tail<dmin
    bank=json.loads(WITNESSES.read_text())
    e=next(x for x in bank["checks"] if Q(x["lower"])==Q(x["upper"])==R)
    phi,_=probe_polynomial(e)
    beta=integrate_probe(phi,q,edges)
    assert beta > enclose(Q(13139,100000))
    impurity=sum(p*(1-p)-u*u for p,u in zip(q,w))/len(q)
    other=sum(((1-p)/2)*(1-(1-p)/2)-u*u/4 for p,u in zip(q,w))/len(q)
    assert min(impurity,other)>Q(8,1000)
    assert 2*other+impurity>Q(26,1000)
    print("expected impurities",float(other),float(other),float(impurity))
    # Nonrealizability as a common assignment: the radial fake covariance
    # saturates Cauchy between two bins whose local interior mass differs.
    inf=[j for j in range(len(q)) if 0<w[j]**2<q[j]*(1-q[j])]
    assert any(q[i]!=q[j] and q[i]+q[j]!=1 and w[i]*w[j]>0
               for i in inf for j in inf)
    print("prototype probe",float(beta.lower()),float(beta.upper()))
    print("label threshold bounds",float(dmin),float(dmax))
    print("certified pseudo-label excess floors",float(a0.lower()),float(a0.lower()),float(a1.lower()))
    print("true spectator aligned excess upper",float((q1+tail).upper()))
    print("pseudo total falls below simplex",float((whole-2*a0-a1-tail).lower()))


if __name__=="__main__":
    main()
