"""Directed angular Gram duals for three inner rings."""
import argparse
from fractions import Fraction
from itertools import combinations_with_replacement
from pathlib import Path
import json

from flint import arb, arb_mat, ctx


def to_arb(x):
    x=Fraction(x)
    return arb(x.numerator)/x.denominator


def arc_overlap(p, q, t):
    u=abs((t+Fraction(1,2))%1-Fraction(1,2))
    overlap=min(p,q,max(0,(p+q)/2-u))
    return overlap+max(0,(p+q)/2+u-1)


def arc_sample(p,q,j,N):
    x=Fraction(j,N)
    h=Fraction(1,N)
    start={Fraction(-1),Fraction(0),Fraction(1)}
    switches=[0,Fraction(1,2),abs(p-q)/2,(p+q)/2,1-(p+q)/2]
    for s in switches:
        for sign in (-1,1):
            for translate in (-1,0,1):
                u=(sign*s+translate-x)/h
                if -1 < u < 1:
                    start.add(u)
    grid=sorted(start)
    value=Fraction(0)
    for u,v in zip(grid,grid[1:]):
        left,right=arc_overlap(p,q,x+h*u),arc_overlap(p,q,x+h*v)
        a,b=1-abs(u),1-abs(v)
        value+=(v-u)*(2*left*a+left*b+right*a+2*right*b)/6
    return to_arb(value)


def psd(rows,dimension,scale):
    assert all(len(row)==dimension and all(type(v) is int for v in row) for row in rows)
    out=arb_mat(dimension,dimension)
    for row in rows:
        vec=arb_mat([[arb(v)/scale] for v in row])
        out+=vec*vec.transpose()
    return out


def positive(rows,dim1,dim2):
    for j,k,c in rows:
        assert type(j) is int and 0<=j<dim1
        assert type(k) is int and 0<=k<dim2
        assert type(c) is int and c>=0
        yield j,k,c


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
        a0=2*r*x[a]*x[b]/d
        kmax=(1 if a==b else 2)*(-k*(x[a]**2+x[b]**2)).exp()/d
        slope=[kmax*a0*v*(a0*u).exp() for u,v in zip(cos,sine)]
        delta=[(2*arb.pi()/N)*u.min(v) for u,v in zip(slope,slope[1:])]
        result.append([sum(delta[j:]) for j in range(N//2+1)])
    return result


def primitive(data,s,N):
    if s>1:
        return 2*primitive(data,Fraction(1),N)-primitive(data,2-s,N)
    x=abs(s)/2
    sign=1 if s>=0 else -1
    k=len(data)-1
    v=arb(0)
    for j in range(k):
        lo,hi=Fraction(j,N),Fraction(j+1,N)
        if x<=lo:
            break
        w=min(hi,x)-lo
        u=data[j]+(data[j+1]-data[j])*to_arb(N*w)/2
        v+=2*to_arb(w)*u
    return sign*v


def certify(record,r,N=24,width_error=Fraction(0)):
    L=N//2+1
    scale=record['dual_scale']
    raw_scale=record['geometry_scale']
    assert type(scale) is int and scale>0 and type(raw_scale) is int and raw_scale>0
    x=[arb(u)/raw_scale for u in record['x']]
    p=[[Fraction(a,raw_scale),Fraction(b,raw_scale),1-Fraction(a+b,raw_scale)]
       for a,b in record['p']]
    assert len(x)==len(p)==3 and all(a>0 for a in x) and all(t>=0 for row in p for t in row)
    measure=[to_arb(Fraction(m,N)) for m in [1]+[2]*(L-2)+[1]]
    weight=weighted_kernels(x,N,r)
    transport=2*to_arb(width_error)*sum(pts*v for row in weight for pts,v in zip(measure,row))
    pairs=list(combinations_with_replacement(range(3),2))
    pref=record['prefix']
    assert len(weight)==len(pref)==len(pairs)
    terms=[arb_mat(9,9) for _ in range(L)]
    const=arb(0)
    lin=[arb(0) for _ in range(9)]
    charge=[arb(0) for _ in range(9)]
    aligned=arb(0)
    for (a,b),c,prices in zip(pairs,weight,pref,strict=True):
        samples=[[arc_sample(p[a][i],p[b][i],j,N) for i in range(3)] for j in range(L)]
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
            cplus=primitive(kernel,p[a][i]+p[b][i],N)
            cminus=primitive(kernel,p[a][i]-p[b][i],N)
            lin[3*a+i]+=(cplus-cminus)/2
            lin[3*b+i]+=(cplus+cminus)/2
            M=max(arb(v).abs_upper() for v in kernel)/2
            charge[3*a+i]+=M
            charge[3*b+i]+=M
    for j,k,v in positive(record['positivity'],L,81):
        terms[j][k//9,k%9]+=arb(v)/scale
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
    first=sum((max(v.upper() for v in lin[3*a:3*a+3])-min(v.lower() for v in lin[3*a:3*a+3]))/2 for a in range(3))
    second=sum(max(charge[3*a:3*a+3])/2 for a in range(3))
    # Center both labels, using the zero sums of the radial width changes.
    for a in range(3):
        for b in range(3):
            block=[[quad[3*a+i,3*b+j] for j in range(3)] for i in range(3)]
            centered=[block[i][j]-sum(block[i])/3-sum(block[k][j] for k in range(3))/3+sum(sum(row) for row in block)/9
                      for i in range(3) for j in range(3)]
            second+=max(v.abs_upper() for v in centered)
    e=to_arb(width_error)
    return aligned-const-transport.min(first*e+second*e*e)


def rate_radius_transport(record,r,x_radius):
    r0=to_arb(Fraction(19,20))
    scale=record['geometry_scale']
    x0=[arb(u)/scale for u in record['x']]
    h=to_arb(x_radius)
    d,d0=1-r*r,1-r0*r0
    ratios=[]
    for a,b in combinations_with_replacement(range(len(x0)),2):
        v0=2*r0*x0[a]*x0[b]/d0
        gauss0=r0*r0*(x0[a]**2+x0[b]**2)/d0
        for sign_x in (-1,1):
            for sign_y in (-1,1):
                x=x0[a]+sign_x*h
                y=x0[b]+sign_y*h
                v=2*r*x*y/d
                diff=(v-v0).abs_upper()
                log_gauss=gauss0-r*r*(x*x+y*y)/d
                ratios.append((v*d0/(v0*d)*(log_gauss-diff).exp()).lower())
    return min(ratios)


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--index',type=int)
    cli.add_argument('--region',action='store_true')
    cli.add_argument('--wide',action='store_true')
    args=cli.parse_args()
    ctx.prec=160
    records=json.loads(Path(__file__).with_name('three_cell_inner_angular_gram.json').read_text())
    refs=[Fraction(824,10000),Fraction(1141,10000),Fraction(549,10000)]
    if args.region:
        refs=[Fraction(20,1000),Fraction(33,1000),Fraction(85,10000)]
    if args.wide:
        refs=[Fraction(29,1000),Fraction(20,1000),Fraction(18,1000)]
    for j,(row,minimum) in enumerate(zip(records,refs,strict=True)):
        if args.index is not None and args.index!=j:
            continue
        if args.region or args.wide:
            r=arb(94956,76)/100000
            eta=rate_radius_transport(row,r,Fraction(1,50))
            error=Fraction(1,100 if args.wide else 1000)
            value=eta*certify(row,to_arb(Fraction(19,20)),width_error=error)
            print('transport factor lower',float(eta.lower()))
        else:
            value=certify(row,to_arb(Fraction(19,20)))
        print(row['name'],'angular gap lower',float(value.lower()))
        assert value>to_arb(minimum)
