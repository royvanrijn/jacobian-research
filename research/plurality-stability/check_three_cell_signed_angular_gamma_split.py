
"""Directed signed angular split in the finite gamma row."""

import argparse
import json
from fractions import Fraction as Q
from math import factorial
from pathlib import Path
from time import perf_counter

from flint import arb, arb_mat, ctx
from check_three_cell_radial_angular_prices import enclose, positive_pivots
from three_cell_radial_angular_rank_probe import make_rank_probe


SOURCE=Path(__file__).resolve().parent


def amplitude(rate,harmonic,order):
    """Return column masses and coefficients of the positive denominator."""
    d=1-rate**2
    ell=arb(harmonic)/2
    scale=2*enclose(d)/(harmonic*arb.pi())**2
    columns=[]
    ratio=[]
    for j in range((order-harmonic)//2+1):
        a=ell+j
        norm=(1+a).gamma()
        c=scale*enclose(rate**(harmonic+2*j))*norm**2/(factorial(j)*factorial(harmonic+j))
        columns.append(c)
        ratio.append(c/norm)
    return columns,ratio


def horner(coeff,x):
    val=arb(0)
    for a in reversed(coeff):
        val=val*x+a
    return val


def gamma_column(x,shape,n):
    """Upper incomplete gamma values for n successive shapes."""
    term=x**shape*(-x).exp()
    value=x.gamma_upper(shape)
    result=[]
    for j in range(n):
        result.append(value)
        value=value*(shape+j)+term
        term*=x
    return result


def finite_gram(rate,m,order):
    c,P=amplitude(rate,m,order)
    n=len(c)
    a=1+arb(m)/2
    width=Q(3,50)
    cutoff=Q(240)
    count=int(cutoff/width)
    assert count*width==cutoff
    nodes=2*n
    moments=[arb(0) for _ in range(nodes-1)]
    x=arb(0)
    old=gamma_column(x,a,nodes)
    m_old=1/horner(P,x)
    interval=enclose(width)
    for j in range(1,count+1):
        y=enclose(j*width)
        new=gamma_column(y,a,nodes)
        m_new=1/horner(P,y)
        integ=[l-r for l,r in zip(old,new,strict=True)]
        for k in range(nodes-1):
            right=(integ[k+1]-x*integ[k])/interval
            moments[k]+=m_old*(integ[k]-right)+m_new*right
        x,old,m_old=y,new,m_new
    factors=[x.sqrt()/(a+j).gamma() for j,x in enumerate(c)]
    matrix=arb_mat([[factors[i]*factors[j]*moments[i+j] for j in range(n)]
                    for i in range(n)])
    # Relative secant enclosure using 0<=P'/P<=r², 0<=P''/P<=r^4.
    epsilon=enclose(rate**4*width**2/4)*enclose(rate**2*width).exp()
    # On the unbounded interval the positive reciprocal is <= 1/P(cutoff).
    trace_tail=(m_old*sum(f*f*old[2*j] for j,f in enumerate(factors))).upper()
    mass=sum(c)
    constant=arb_mat([[val.sqrt()]for val in c])
    center=constant*constant.transpose()/mass
    return matrix,center,epsilon,trace_tail


def rational_upper(x,den=10**8):
    n=int((x.upper()*den).ceil().unique_fmpz())+1
    val=Q(n,den)
    assert x<enclose(val)
    return val


def verify(record):
    r,m,N=Q(record["rate"]),record["harmonic"],record["order"]
    assert m in (1,2) and N==186 and 0<r<1
    space0,project,eps,tail=finite_gram(r,m,N)
    n=space0.nrows()
    I=arb_mat([[int(i==j) for j in range(n)] for i in range(n)])
    upper=(1+eps)*space0+tail*I-project
    lower=(1-eps)*space0-project
    vectors=record["direction"]
    assert len(vectors)==2 and all(len(col)==n for col in vectors)
    V=arb_mat([[enclose(Q(col[j],record["direction_den"])) for col in vectors] for j in range(n)])
    tau,threshold=map(Q,(record["tau"],record["threshold"]))
    increases=tuple(map(Q,record["increases"]))
    assert all(v>0 for v in increases) and 0<tau<threshold<1
    D=arb_mat([[enclose(x) if i==j else arb(0) for j in range(2)] for i,x in enumerate(increases)])
    cap=enclose(tau)*I+V*D*V.transpose()
    main_pivot=positive_pivots(cap-upper)
    gram_lower=V.transpose()*lower*V
    gram_upper=V.transpose()*upper*V
    independence=positive_pivots(gram_lower)
    H=(enclose(tau)*D.inv()+V.transpose()*V).inv()
    gap=threshold-tau
    S=H-enclose(gap)*gram_upper.inv()
    s1=rational_upper(S[0,0]+S[0,1].abs_upper())
    s2=rational_upper(S[1,1]+S[0,1].abs_upper())
    leading=gram_lower[0,0]/(V.transpose()*V)[0,0]
    scaled_mass=sum(amplitude(r,m,N)[0])
    price_threshold=1-make_rank_probe(r,N,m,scaled_mass,(Q(1),Q(0))).alpha
    assert leading>enclose(price_threshold)>=enclose(threshold) and s2<0<s1
    print(r,m,"gap",gap,"signed coefficients",s1,s2,"pivots",float(main_pivot),
          float(independence),"centered lower",float(leading.lower()),"price threshold",str(price_threshold),
          "relative quadrature allowance",float(eps),"tail trace",float(tail),flush=True)
    return dict(rate=str(r),harmonic=m,mean_coefficient=str(1-threshold),
                witness_positive=str(s1),witness_negative=str(s2),unobserved_gap=str(gap))


def harmonic_row_distance(rate,order):
    """Directed L1 distance of the two normalized angular row measures."""
    data=[amplitude(rate,m,order) for m in (1,2)]
    limit=16
    step=Q(1,128)
    polys=[]
    normalizations=[]
    for m,(mass,coeff) in enumerate(data,1):
        poly=[arb(0)]*(2*len(coeff)+m)
        for j,c in enumerate(coeff):
            poly[m+1+2*j]=c
        first=[j*x for j,x in enumerate(poly[1:],1)]
        second=[j*x for j,x in enumerate(first[1:],1)]
        polys.append((poly,first,second))
        normalizations.append(sum(mass))
    def densities(x):
        return tuple(2*(-x*x).exp()*horner(poly[0],x)/norm
                     for poly,norm in zip(polys,normalizations,strict=True))
    h=enclose(step)
    a=arb(0)
    old=densities(a)
    lin=arb(0)
    error=arb(0)
    for k in range(1,int(limit/step)+1):
        b=enclose(k*step)
        new=densities(b)
        lin+=h*((old[0]-old[1]).abs_upper()+(new[0]-new[1]).abs_upper())/2
        second=sum(2*(-a*a).exp()*(horner(Q2,b)+4*b*horner(Q1,b)
                    +(4*b*b+2)*horner(Q0,b))/norm
                   for (Q0,Q1,Q2),norm in zip(polys,normalizations,strict=True))
        error+=h**3*second/8
        a,old=b,new
    tail=arb(0)
    for m,((mass,_),norm) in enumerate(zip(data,normalizations,strict=True),1):
        x=arb(limit**2)
        tail+=sum(c*x.gamma_upper(1+arb(m)/2+j)/((1+arb(m)/2+j).gamma()*norm)
                  for j,c in enumerate(mass))
    upper=(lin+error+tail).upper()
    result=rational_upper(upper,10**6)
    print(rate,"normalized row L1 upper",result,"secant error",float(error.upper()),
          "tail",float(tail.upper()),flush=True)
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input",type=Path,default=SOURCE/"three_cell_signed_angular_gamma_split.json")
    args=parser.parse_args()
    clock=perf_counter()
    ctx.prec=600
    packet=json.loads(args.input.read_text())
    records=packet["records"]
    inherited=json.loads((SOURCE/"three_cell_angular_radial_rank_one.json").read_text())
    thresholds={(Q(x["rate"]),x["harmonic"]):Q(x["continuum"]) for x in inherited}
    assert {(Q(x["rate"]),x["harmonic"]) for x in records}==set(thresholds)
    for row in records:
        assert Q(row["threshold"])==thresholds[Q(row["rate"]),row["harmonic"]]
    result=[verify(row) for row in records]
    rates=sorted({Q(row["rate"]) for row in records})
    distance={str(rate):str(harmonic_row_distance(rate,186)) for rate in rates}
    assert dict(decompositions=result,row_l1=distance)==packet["expected"]
    print("verified",len(result),"signed angular decompositions, seconds",perf_counter()-clock,flush=True)


if __name__=="__main__":
    main()
