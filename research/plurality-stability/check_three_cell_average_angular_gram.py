"""Directed angular Gram duals for three inner rings."""
import argparse
from fractions import Fraction
from itertools import combinations_with_replacement
from pathlib import Path
import json

from flint import arb, arb_mat, ctx


from check_three_cell_inner_angular_gram import (
    arc_sample, positive, primitive, psd, to_arb,
)


def radii(record):
    grid=record['grid']
    assert type(grid) is int and grid>0
    bounds=record['edges']
    assert len(bounds)==3 and all(len(row)==2 and all(type(u) is int for u in row) for row in bounds)
    assert 0<bounds[0][0]
    assert all(lo<hi<grid for lo,hi in bounds)
    assert all(a[1]<=b[0] for a,b in zip(bounds,bounds[1:]))
    omega=Fraction(bounds[0][1]-bounds[0][0],grid)
    assert all(Fraction(hi-lo,grid)==omega for lo,hi in bounds)
    return [[(-to_arb(1-Fraction(u,grid)).log()).sqrt() for u in row] for row in bounds],omega


def weighted_kernels(x,N,r):
    n=len(x)
    d=1-r*r
    k=r*r/d
    angles=[2*arb.pi()*arb(j)/N for j in range(N//2+1)]
    cos=[a.cos() for a in angles]
    sine=[a.sin() for a in angles]
    sine[-1]=arb(0)
    result=[]
    for a,b in combinations_with_replacement(range(n),2):
        corners=[]
        for z in x[a]:
            for y in x[b]:
                A=2*r*z*y/d
                gauss=(1 if a==b else 2)*(-k*(z*z+y*y)).exp()/d
                corners.append([gauss*A*v*(A*u).exp() for u,v in zip(cos,sine)])
        slope=[]
        for values in zip(*corners,strict=True):
            low=min(v.lower() for v in values)
            slope.append(max(arb(0),low))
        delta=[(2*arb.pi()/N)*u.min(v) for u,v in zip(slope,slope[1:])]
        result.append([sum(delta[j:]) for j in range(N//2+1)])
    return result


def certify(record,r,N=24,mean_error=Fraction(0),variance_budget=Fraction(0)):
    L=N//2+1
    scale=record['dual_scale']
    raw_scale=record['geometry_scale']
    assert type(scale) is int and scale>0 and type(raw_scale) is int and raw_scale>0
    x,omega=radii(record)
    profiles=[[[Fraction(a,raw_scale),Fraction(b,raw_scale),1-Fraction(a+b,raw_scale)]
               for a,b in group] for group in record["profiles"]]
    k=len(profiles[0])
    assert len(profiles)==3 and k and all(len(g)==k for g in profiles)
    assert all(hi-lo==k for lo,hi in record["edges"])
    assert all(t>=0 for group in profiles for row in group for t in row)
    p=[[sum(row[i] for row in group)/k for i in range(3)] for group in profiles]
    measure=[to_arb(Fraction(m,N)) for m in [1]+[2]*(L-2)+[1]]
    weight=weighted_kernels(x,N,r)
    pairs=list(combinations_with_replacement(range(3),2))
    pref=record['prefix']
    assert len(weight)==len(pref)==len(pairs)
    terms=[arb_mat(9,9) for _ in range(L)]
    const=arb(0)
    lin=[arb(0) for _ in range(9)]
    sub=[[[arb(0) for _ in range(3)] for _ in range(k)] for _ in range(3)]
    charge=[arb(0) for _ in range(9)]
    aligned=arb(0)
    for (a,b),c,prices in zip(pairs,weight,pref,strict=True):
        samples=[[sum(arc_sample(u[i],v[i],j,N) for u in profiles[a] for v in profiles[b])/(k*k)
                  for i in range(3)] for j in range(L)]
        for j in range(L):
            v=measure[j]*c[j]
            for i in range(3):
                aligned+=v*samples[j][i]
                terms[j][3*a+i,3*b+i]+=v
        signed=[list(c) for _ in range(3)]
        for t,i,m in positive(prices,L-1,3):
            u=arb(m)/scale
            for j in range(t+1):
                v=u*measure[j]
                const+=v*samples[j][i]
                terms[j][3*a+i,3*b+i]-=v
                signed[i][j]-=u
        for i,kernel in enumerate(signed):
            for j,u in enumerate(profiles[a]):
                for l,v in enumerate(profiles[b]):
                    cplus=primitive(kernel,u[i]+v[i],N)
                    cminus=primitive(kernel,u[i]-v[i],N)
                    sub[a][j][i]+=(cplus-cminus)/(2*k*k)
                    sub[b][l][i]+=(cplus+cminus)/(2*k*k)
            M=max(arb(v).abs_upper() for v in kernel)/2
            charge[3*a+i]+=M
            charge[3*b+i]+=M
    for j,slot,v in positive(record['positivity'],L,81):
        terms[j][slot//9,slot%9]+=arb(v)/scale
    pflat=[to_arb(v) for row in p for v in row]
    basis=arb_mat([[int(a//3==b//2)*([1,0],[0,1],[-1,-1])[a%3][b%2]
                    for b in range(6)] for a in range(9)])
    assert len(record['local'])==3 and len(record['psd'])==L-1
    for a,vec in enumerate(record['local']):
        M=psd(vec,3,scale)
        for i in range(3):
            const+=M[i,i]*pflat[3*a+i]
            lin[3*a+i]-=M[i,i]
            for j in range(3):
                terms[0][3*a+i,3*a+j]-=M[i,j]
    quad=arb_mat(9,9)
    for T in terms:
        quad+=T
    reduced=[basis.transpose()*T*basis for T in terms]
    for m,vec in enumerate(record['psd'],1):
        dual=psd(vec,6,scale)
        for j,T in enumerate(reduced):
            c=(2*arb.pi()*arb(j*m)/N).cos()*(1 if m==N//2 else 2)
            dual+=c*T
        dual=(dual+dual.transpose())/2
        select=[0,1,3,4,6,7]
        for i in range(6):
            for j in range(6):
                quad[select[i],select[j]]+=dual[i,j].abs_upper()
    for i in range(9):
        lin[i]-=sum((quad[i,j]+quad[j,i])*pflat[j] for j in range(9))
    const+=sum(quad[i,j]*pflat[i]*pflat[j] for i in range(9) for j in range(9))
    for a in range(3):
        for j in range(k):
            for i in range(3):
                sub[a][j][i]+=lin[3*a+i]/k
    first=sum((max(v.upper() for v in row)-min(v.lower() for v in row))/2
               for group in sub for row in group)
    second=arb(0)
    # Center both labels, using the zero sums of the radial width changes.
    for a in range(3):
        for b in range(3):
            block=[[quad[3*a+i,3*b+j] for j in range(3)] for i in range(3)]
            centered=[block[i][j]-sum(block[i])/3-sum(block[k][j] for k in range(3))/3+sum(sum(row) for row in block)/9
                      for i in range(3) for j in range(3)]
            second+=max(v.abs_upper() for v in centered)
    e=to_arb(mean_error)
    pressure=first*e+second*e*e+max(v.upper() for v in charge)*to_arb(variance_budget)
    return aligned-const-pressure,(first,second,max(v.upper() for v in charge)),omega



def rate_transport(record,r):
    r0=to_arb(Fraction(19,20))
    x,_=radii(record)
    X=max(row[1].upper() for row in x)
    d,d0=1-r*r,1-r0*r0
    dq=(2*r/d-2*r0/d0).abs_upper()
    dk=(r*r/d-r0*r0/d0).abs_upper()
    return (r*d0*d0/(r0*d*d)*(-(dq+2*dk)*X*X).exp()).lower()


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--index',type=int)
    cli.add_argument('--region',action='store_true')
    args=cli.parse_args()
    ctx.prec=160
    records=json.loads(Path(__file__).with_name('three_cell_average_angular_gram.json').read_text())
    for j,row in enumerate(records):
        if args.index is not None and j!=args.index:
            continue
        r0=to_arb(Fraction(19,20))
        r=arb(94956,76)/100000
        eta=rate_transport(row,r) if args.region else arb(1)
        mean_error,variance=(Fraction(1,1000),Fraction(1,5000)) if args.region else (Fraction(0),Fraction(0))
        value,cost,omega=certify(row,r0,mean_error=mean_error,variance_budget=variance)
        lower=eta*value*to_arb(omega**2)
        print(row['name'],'eta',float(eta.lower()),'weighted gap lower',float(lower.lower()),
              'cost coefficients',*[float(v.upper()) for v in cost])
        anchor=(Fraction(141,10**6),Fraction(144,10**6),Fraction(216,10**6))
        regional=(Fraction(84,10**6),Fraction(81,10**6),Fraction(136,10**6))
        assert lower>to_arb((regional if args.region else anchor)[j])
