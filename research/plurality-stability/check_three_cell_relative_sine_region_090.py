"""Directed relative .90 comparison for a wide-amplitude two-probe moment region."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import json
import numpy as np
from flint import arb,arb_mat,ctx
from check_three_cell_phase_block_cells import (
    END,SCALE,TABLE_SCALE,prepare,blocks,exact_endpoint,dot_upper,
    width_table,width_curvatures,verify_spectral,
)
from check_three_cell_sharp_angular_diagonal import sharp_rows,sharp_gram
from check_three_cell_radial_angular_prices import enclose,positive_pivots
from check_three_cell_phase_rate_transport import simplex,slope,verify_lower_join

DEFAULT=Path(__file__).with_name('three_cell_relative_sine_region_090.json')

def verify_radial(data):
    ctx.prec=640
    rate,ref=map(Q,(data['rate'],data['probe_rate']))
    finite,tail,coefficient=map(Q,(data['finite'],data['tail'],data['coefficient']))
    assert 0<rate<1 and 0<ref<1 and 0<finite<finite+tail<=coefficient<1
    directions=data['directions']
    degree=len(directions[0])
    assert len(directions)==2 and degree==80 and all(len(row)==degree for row in directions)
    assert all(type(value) is int for row in directions for value in row)
    W=arb_mat([[enclose(Q(v)) for v in row] for row in data['theta']])
    positive_pivots(W)
    V=arb_mat([[enclose(Q(row[i],SCALE)*(ref/rate)**(i+1)) for row in directions]
              for i in range(degree)])
    G,cap=sharp_gram(sharp_rows(rate,fine=True),rate,degree)
    assert cap<enclose(tail)
    positive_pivots(G)
    I=arb_mat([[int(i==j) for j in range(degree)] for i in range(degree)])
    pivot=positive_pivots(enclose(finite)*G.inv()-I+V*W*V.transpose())
    print('inverse Gram finite pivot',pivot,flush=True)

def ceil_divide(p,q):
    assert isinstance(q,int) and q>0 or np.all(q>0)
    return (p+(q-1))//q

def max_quadratic(LL,QQ,y0,y1):
    """Integer upper bound for max_y L*y+Q*y^2 on a positive rational interval."""
    assert 0<y0<=y1<=16
    den=2**31
    # Round both coefficients up independently before multiplying by y,y².
    L=ceil_divide(LL,den)
    Q0=ceil_divide(QQ,den)
    assert max(np.max(np.abs(L)),np.max(np.abs(Q0)))<2**28
    a,b=y0.numerator,y0.denominator
    c,d=y1.numerator,y1.denominator
    assert max(a,b,c,d)<2**12
    left=np.max(ceil_divide(L*a*b+Q0*a*a,b*b))
    right=np.max(ceil_divide(L*c*d+Q0*c*c,d*d))
    result=max(int(left),int(right))
    inside=(Q0<0)&(L*b+2*Q0*a>0)&(L*d+2*Q0*c<0)
    LL0=L[inside]
    QQ0=Q0[inside]
    if len(LL0):
        result=max(result,int(np.max(ceil_divide(LL0*LL0,-4*QQ0))))
    return arb(result)*den/TABLE_SCALE**2

def make_evaluator(price,data,params):
    rate,ref=map(Q,(data['rate'],data['probe_rate']))
    edges=tuple(map(Q,data['edges']))
    assert edges[0]==1 and edges[-1]==0 and all(a>b for a,b in zip(edges,edges[1:]))
    assert -enclose(edges[-2]).log()<enclose(END)
    width,N,polar,diag,angle=params
    assert 0<angle<=diag<=polar and angle==len(price['probes'])
    assert width%6==0 and width>0 and N>0
    directions=data['directions']
    assert len(price['eta'])==2 and all(len(row)==3 for row in price['eta'])
    assert len(price['balance'])==3
    assert len(price['offset'])==len(price['offset_price'])==2
    assert all(len(group)==3 for key in ('offset','offset_price') for group in price[key])
    assert all(type(x) is int for key in ('eta','probes') for row in price[key]
               for x in (row if key=='eta' else [n for triple in row for n in triple]))
    assert all(type(x) is int for x in price['balance'])
    assert all(len(table)==len(edges)-1 and all(len(row)==3 for row in table)
               for table in price['probes'])
    combined=tuple(tuple(sum(price['eta'][j][i]*terms[k] for j,terms in enumerate(directions))
                         for k in range(len(directions[0]))) for i in range(3))
    xi=[arb(x)/SCALE for x in price['balance']]
    psi=[[[arb(x)/SCALE for x in row] for row in table] for table in price['probes']]
    shape=tuple(map(Q,data['amplitude']))
    assert shape[0]<shape[1]
    y0,y1=1/shape[1],1/shape[0]
    rb=((Q(0),Q(data['coefficient'])),)
    panels,quad,tail_phi,factors,pi=prepare(
        rate,rate,ref,combined,SCALE**2,edges,rb,N,polar,diag,'spectral')
    h0=(arb(1)/3).sin_pi()
    # Penalties of the residual quadratic form, together with a physical tail
    # for the linear terms, all measured relative to s².
    total=enclose(y1)*(sum(tail_phi)+(-enclose(END)).exp()*sum(map(abs,xi)))*arb(2)/3
    moments=[]
    for m,table in enumerate(psi,1):
        output=[]
        for n,f in zip(range(m,polar+1,2),factors[m-1],strict=True):
            mass,tail,aa=quad[n-1]
            mean=[sum(a*b for a,b in zip(mass,column)) for column in zip(*table)]
            var=sum(sum(a*(b-u.mid())**2 for a,b in zip(mass,column))
                    for column,u in zip(zip(*table),mean))
            total+=aa*f*var+enclose(y1)*4*aa*tail*f*sum(abs(c-u) for c,u in zip(table[-1],mean))
            output.append((n,mean,-2*f))
        moments.append(output)
    reserves=blocks(rate,edges,quad,factors,'spectral')
    co=[]
    mass=[]
    for rec,offset,lagrange in zip(reserves,price['offset'],price['offset_price'],strict=True):
        M=sum(rec.masses)
        assert M>0
        center=list(map(lambda x:enclose(Q(x)),offset))
        lam=list(map(lambda x:enclose(Q(x)),lagrange))
        mu=[sum(a*b for a,b in zip(rec.masses,col)) for col in zip(*psi[0])]
        means=[v/M for v in mu]
        variance=sum(sum(a*b*b for a,b in zip(rec.masses,col)) for col in zip(*psi[0]))-sum(v*v for v in mu)/M
        total-=variance
        total+=M*sum(c*(l-c) for c,l in zip(center,lam))
        phase=[[2*(a-b+c)-d for a,b,c,d in zip(row,means,center,lam)] for row in psi[0]]
        total+=enclose(y1)*2*rec.tail*sum(abs(a) for a in phase[-1])
        co.append(phase)
        mass.append(M)
    widths,grid,mesh=width_table(None,width,diag,angle)
    curvature=width_curvatures(None,width,diag,angle)
    dual_scale=2**24
    rounding=int(((mesh*mesh/8)*dual_scale).upper().ceil().unique_fmpz())
    assert 0<rounding<dual_scale
    def support_round(profile):
        prices,C,D,h=profile
        response=[[-v,C,*D] for v in prices]
        for m,vals in enumerate(h,1):
            for i,v in enumerate(vals):
                response[i].append(v)
        raw=[dot_upper(a,widths) for a in response]
        bends=[[-2*C,*[-2*x for x in D],
                *[(m*pi)**2*v[i] for m,v in enumerate(h,1)]] for i in range(3)]
        uppers=[]
        for H,B in zip(raw,bends):
            bend=np.maximum(dot_upper(B,curvature),0)
            q0,r0=np.divmod(bend,dual_scale)
            S=q0*rounding+(r0*rounding+(dual_scale-1))//dual_scale
            assert max(abs(int(H.min())),abs(int(H.max())))+int(S.max())<2**61
            uppers.append(H+S)
        return sum(a[i] for a,i in zip(uppers,grid))
    ze=arb(0)
    zeros=[ze]*diag
    empty=[[ze]*3 for _ in range(angle)]
    previous=None
    for ste,w0,w1,rw,c0,c1,guard,F,Fpp,g,gpp,hpp,F0,F1,g0,g1,h0x,h1x,ri,ci,which,sw in panels:
        def reserve(g):
            return [sum(c*g[n] for n,c in zip(row.indices,row.scale,strict=True)) for row in reserves]
        def ang(g):
            out=[[sum(f*(psi[m][ste][i]-u[i])*g[n] for n,u,f in part)
                  for i in range(3)] for m,part in enumerate(moments)]
            for vals,value in zip(co,reserve(g),strict=True):
                out[0]=[u+q*value for u,q in zip(out[0],vals[ste],strict=True)]
            return out
        Lpp=arb(4)/3*max(abs(v).upper() for v in Fpp)
        Lpp+=2*sum(abs(z) for vals in ang(gpp) for z in vals)
        Qpp=3*sum(abs(z) for z in hpp)+3*abs(sum(reserve(gpp)))
        bound=enclose(y1)*Lpp+enclose(y1*y1)*Qpp
        def combined(C,D,F,G):
            linear=support_round(([a+b for a,b in zip(F,xi)],ze,zeros,ang(G)))
            q=sum(reserve(G))
            D0=D[:]
            D0[0]-=pi*pi*q
            h=empty[:]
            h[0]=[2*q*h0]*3
            quad=support_round(([ze]*3,C,D0,h))
            return max_quadratic(linear,quad,y0,y1)
        key=(ste,ri,ci,sw)
        first=previous[1] if previous is not None and previous[0]==key else combined(c0,h0x,F0,g0)
        second=combined(c1,h1x,F1,g1)
        previous=(key,second)
        total+=(w0*first+w1*second+rw*bound).upper()
    return exact_endpoint(total.upper()),mass

def verify_transport(rate, lower, upper, gap):
    first = Q(22,25)
    assert first < rate < upper < 1 and lower == first and gap > 0
    verify_lower_join(gap, left=lower, anchor=rate)
    r, u = map(enclose, (rate, upper))
    mass = arb(2)/3
    e = simplex(r)-arb(1)/3-enclose(gap)
    assert 0 < e < mass
    power = (e/mass).log()/r.log()
    assert slope(u) < e*power/u
    margin = simplex(u)-arb(1)/3-mass*(e/mass)**(u.log()/r.log())
    assert margin > 0
    print("Parseval right join", rate, upper, "uniform deficit", float(margin.lower()), flush=True)


def verify_region(data, price, region, computed):
    interval = tuple(map(Q, region["amplitude"]))
    r = Q(data["rate"])
    if interval not in computed:
        computed[interval] = make_evaluator(price, {**data, "amplitude": interval},
                                             tuple(data["resolution"]))
    result, masses = computed[interval]
    print("relative integrated constant upper", float(result), flush=True)
    K = tuple(tuple(map(Q, row)) for row in data["theta"])
    D = tuple(tuple(map(Q, row)) for row in data["moment_center"])
    radius = Q(region["moment_halfwidth"])
    assert radius > 0
    choices = [(x-radius, x+radius) for pair in D for x in pair]
    vals = []
    for u,v,w,x in product(*choices):
        B = ((u,v-u,-v),(w,x-w,-x))
        quadratic = sum(K[i][j]*sum(a*b for a,b in zip(first,second,strict=True))
                        for i,first in enumerate(B) for j,second in enumerate(B))
        affine = sum(sum(a*Q(b,SCALE) for a,b in zip(v,y,strict=True))
                     for v,y in zip(B,price["eta"],strict=True))
        vals.append(quadratic+affine)
    result += max(vals)
    off = Q(region["offset_halfwidth"])
    assert off > 0
    penalty = sum(M*enclose(3*off*off+off*sum(abs(Q(x)) for x in la))
                  for M,la in zip(masses,price["offset_price"],strict=True))
    U = enclose(result)+penalty
    reserve = Q(region["reserve"])
    assert reserve > 0 and U < -enclose(reserve)
    print("normalized relative region", interval, "B/s centers", D,
          "half-width", radius, "normalized offsets half-width", off,
          "upper", float(U.upper()), flush=True)
    l,u = map(Q, region["band"])
    verify_transport(r,l,u,reserve*interval[0]**2)


def main(args):
    data = json.loads(args.input.read_text())
    assert Q(data["rate"])==Q(".9") and Q(data["probe_rate"])==Q(".95")
    verify_radial(data)
    verify_spectral(Q(data["rate"]))
    cache = {}
    for region in data["regions"]:
        verify_region(data, data["price"], region, cache)


if __name__=="__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--input", type=Path, default=DEFAULT)
    main(cli.parse_args())
