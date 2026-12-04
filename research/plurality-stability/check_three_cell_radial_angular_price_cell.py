"""Directed replay of one joint radial-angular price cell on the full band."""

import json
from fractions import Fraction as Q
from functools import cache
from math import comb, factorial
from pathlib import Path
import numpy as np
from flint import arb,ctx
from check_three_cell_radial_angular_prices import FIRST,RATIO_ROWS,enclose

SCALE=1<<26
EXACT=1<<24
NG=120
DIAG=50
N=60
END=Q(16)
STEP=1000
BANDS = tuple((Q(x, 1000), Q(x + 3, 1000)) for x in range(788, 800, 3))
LOWER_DIAGONAL_FACTOR = Q(153, 200)
INPUT = Path(__file__).with_name("three_cell_radial_angular_price_cell.json")

def dyad(z):
    return int((z.lower()*SCALE).floor().unique_fmpz()),int((z.upper()*SCALE).ceil().unique_fmpz())

@cache
def q(n,m):
    return enclose(Q(2*comb(n,(n-m)//2),2**n))

def bound_diag(n,lo,hi,rlo,rhi):
    def g(x):
        return (2*x.sqrt())**n*(-x).exp()*((1+arb(n)/2).gamma()/factorial(n))
    k0=rlo**2/(1-rlo**2)
    k1=rhi**2/(1-rhi**2)
    x0=k0*lo
    x1=k1*hi
    endpoint0=g(x0)
    endpoint1=g(x1)
    mn=min(endpoint0.lower(),endpoint1.lower())
    if x0>=arb(n)/2: mx=endpoint0.upper()
    elif x1<=arb(n)/2: mx=endpoint1.upper()
    else: mx=g(arb(n)/2).upper()
    return mn,mn.union(mx)

def poly_at_range(coeffs,left,right):
    mid=(left+right)/2
    half=(right-left)/2
    shifted=[sum(coeffs[k]*comb(k,j)*mid**(k-j) for k in range(j,len(coeffs))) for j in range(len(coeffs))]
    error=sum(abs(q)*half**j for j,q in enumerate(shifted) if j)
    return (shifted[0]-error).union(shifted[0]+error)

def dot_upper(coeffs,responses):
    ranges=np.asarray([dyad(x) for x in coeffs],dtype=np.int64)
    cl,cu=ranges[:,0,None],ranges[:,1,None]
    rl,ru=responses[:,0,:],responses[:,1,:]
    assert int(np.max(np.abs(ranges)))*int(np.max(np.abs(responses)))*len(ranges)*3<2**62
    return np.sum(np.maximum(np.maximum(cl*rl,cl*ru),np.maximum(cu*rl,cu*ru)),axis=0)

def width_data(M):
    b=arb(1)/3
    x=[arb(j)/NG for j in range(NG+1)]
    response=[[dyad(v-b) for v in x],[dyad((v-b)*(v-b)) for v in x]]
    for mn in range(1,DIAG+1):
        sb=(mn*b).sin_pi()
        den=(mn*arb.pi())**2
        response.append([dyad(((mn*v).sin_pi()*(mn*v).sin_pi()-sb*sb)/den) for v in x])
    for mn in range(1,M+1):
        sb=(mn*b).sin_pi()
        response.append([dyad((mn*v).sin_pi()-sb) for v in x])
    order=np.array([(i,j,NG-i-j) for i in range(NG+1) for j in range(NG+1-i)]).T
    return np.array(response,dtype=np.int64).transpose(0,2,1),order

def gamma_strip(s, a, b, d0, d1):
    """Enclose the strip mass, using monotonicity on either side of the mode."""
    def inside(d):
        h = (a/d).gamma_upper(s,1)
        return h if b is None else h-(b/d).gamma_upper(s,1)
    first, last = inside(d0), inside(d1)
    lower = min(first.lower(),last.lower())
    upper = max(first.upper(),last.upper())
    if a>0 and b is not None:
        critical=(b-a)/(s*(b/a).log())
        if not (critical<d0 or critical>d1):
            upper=max(upper,inside(critical).upper())
    return lower.union(upper)


def param(rlo,rhi,steps,psi):
    d0=1-rhi**2
    d1=1-rlo**2
    elements=[]
    constant=arb(0)
    for m,table in enumerate(psi,1):
        parts=[]
        for n in range(m,N+1,2):
            s=arb(1)+arb(n)/2
            weights=[gamma_strip(s,a,b,d0,d1) for a,b in zip(steps,steps[1:])]
            rows=[sum(w*h for w,h in zip(weights,column)) for column in zip(*table)]
            var=sum(
                sum(w*(h-mu.mid())*(h-mu.mid()) for w,h in zip(weights,column))
                for column,mu in zip(zip(*table), rows)
            )
            g=s.gamma()**2/factorial(n)*q(n,m)/(m*arb.pi())**2
            # r^n d can be enclosed by the product of endpoint factors.
            beta=(d0*(2*rlo)**n).union(d1*(2*rhi)**n)*g
            constant+=beta*var
            parts.append((n,rows,-2*q(n,m)/(m*arb.pi())**2,beta))
        elements.append(parts)
    return constant,elements

def verify_band(rate_lower, rate_upper, data):
    rlo, rhi = map(enclose, (rate_lower, rate_upper))
    row_factor = enclose(LOWER_DIAGONAL_FACTOR)
    rows = len(data["edges"]) - 1
    assert len(data["eta"]) == len(data["balance"]) == 3
    assert len(data["probes"]) == 9
    assert all(len(table) == rows and all(len(row) == 3 for row in table)
               for table in data["probes"])
    edges = list(map(Q, data["edges"]))
    assert edges[0] == 1 and edges[-1] == 0
    assert all(a > b for a, b in zip(edges, edges[1:]))
    psi=[[[arb(x)/EXACT for x in table] for table in probes] for probes in data['probes']]
    eta=[arb(x)/EXACT for x in data['eta']]
    xi=[arb(x)/EXACT for x in data['balance']]
    steps = [arb(0)] + [-enclose(edge).log() for edge in edges[1:-1]]
    steps.append(None)
    constant,param_data=param(rlo,rhi,steps,psi)
    tab,grid=width_data(len(psi))
    coeff=[sum(enclose(Q(FIRST[j-1],EXACT))*enclose(Q(4,5))**j*
                 arb((-1)**k*comb(j,k))/factorial(k) for j in range(max(k,1),17)) for k in range(17)]
    nodes=[(t,-1,i) for i,t in enumerate(steps[:-1]) if t<enclose(END)]
    nodes.extend((enclose(l),i,-1) for i,(l,r,c) in enumerate(RATIO_ROWS))
    nodes.extend((enclose(Q(k*k,STEP*STEP)),-1,-1) for k in range(1,4*STEP+1))
    nodes.sort(key=lambda t: float(t[0]))
    merged=[]
    for edge,i,j in nodes:
        if merged and edge.overlaps(merged[-1][0]):
            assert j<0 and merged[-1][2]<0 and (i<0 or merged[-1][1]<0)
            prev,io,jo=merged[-1]
            merged[-1]=prev.intersection(edge),max(i,io),max(j,jo)
        else:
            assert not merged or edge>merged[-1][0],(edge,merged[-1])
            merged.append((edge,i,j))
    # Bound the outside with the absolute linear-price tails. The diagonal
    # minus the lower-row part is nonpositive without the angular prices.
    tailphi=2*(-enclose(END)/2).exp()*sum(abs(enclose(Q(a,EXACT)))*enclose(Q(4,5))**j for j,a in enumerate(FIRST,1))
    total=tailphi*sum(abs(c) for c in eta)*arb(2)/3
    total+=(-enclose(END)).exp()*sum(abs(c) for c in xi)*arb(2)/3
    for m,parts in enumerate(param_data):
        for n,means,factor,beta in parts:
            mu=(enclose(END)/(1-rlo**2)).gamma_upper(1+arb(n)/2,1)
            hmax=sum(max(*(abs(row[i]-v).upper() for row in psi[m])) for i,v in enumerate(means))
            total+=4*beta*mu*hmax
    assert len(merged) - 1 == 4133
    ipo=-1; ish=-1
    for j in range(len(merged)-1):
        left,i,k=merged[j]
        right=merged[j+1][0]
        if i>=0: ipo=i
        if k>=0: ish=k
        assert ish>=0
        evalrow=row_factor*(enclose(RATIO_ROWS[ipo][2]) if ipo>=0 else enclose(Q(6,25))*right.sqrt())
        pol=poly_at_range(coeff,left,right)
        d_bounds=[bound_diag(n,left,right,rlo,rhi) for n in range(1,max(DIAG,N)+1)]
        diag=[arb(0)]*DIAG
        for n in range(1,DIAG+1):
            for m in range(1+(n%2==0),n+1,2):
                diag[m-1]+=q(n,m)*d_bounds[n-1][0]
        sh=[[-(x*pol+y),evalrow]+diag[:] for x,y in zip(eta,xi)]
        bend=[2*evalrow+2*sum(diag)]*3
        for m,parts in enumerate(param_data,1):
            ang=[arb(0)]*3
            for n,means,factor,_ in parts:
                for i,(mean,probe) in enumerate(zip(means,psi[m-1][ish])):
                    ang[i]+=factor*(probe-mean)*d_bounds[n-1][1]
            for i in range(3):
                sh[i].append(ang[i])
                bend[i]+=(m*arb.pi())**2*abs(ang[i])
        hg=[dot_upper(x,tab) for x in sh]
        supp=arb(int(np.max(sum(a[b] for a,b in zip(hg,grid)))))/(SCALE**2)
        err=sum(bend)/(8*NG**2)
        total+=(((-left).exp()-(-right).exp())*(supp+err)).upper()
    E=arb(6).sqrt()
    e0=[2/E,-1/E,-1/E]
    e1=[arb(0),arb(2).sqrt()/2,-arb(2).sqrt()/2]
    tol=Q(1,500)
    results=[]
    for a in [Q(1,4)-tol,Q(1,4)+tol]:
        for b in [Q(1,25)-tol,Q(1,25)+tol]:
            z=[enclose(a)*t+enclose(b)*u for t,u in zip(e0,e1)]
            results.append(total+constant+enclose(Q(6781,10000)*(a*a+b*b))+sum(a*b for a,b in zip(eta,z)))
    worst = max(x.upper() for x in results)
    assert worst < enclose(Q(-1, 2000)), (rate_lower, rate_upper, worst)
    print(f"[{rate_lower}, {rate_upper}] worst vertex upper bound {worst}", flush=True)


if __name__ == "__main__":
    ctx.prec = 120
    data = json.loads(INPUT.read_text())
    for lower, upper in BANDS:
        verify_band(lower, upper, data)
