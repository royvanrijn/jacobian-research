"""Directed .95 point-price comparison with four reserved angular variances."""

from functools import cache
from dataclasses import dataclass
import json
from pathlib import Path
from argparse import ArgumentParser
import sys
sys.path.insert(0,str(Path.cwd()/"research/plurality-stability"))
from fractions import Fraction as Q
from math import comb, factorial
import numpy as np
from flint import arb, ctx

from check_three_cell_radial_angular_price_band import (
    END, SCALE, TABLE_SCALE, width_table,
)
from check_three_cell_radial_angular_price_cell import (
    dyad, gamma_strip, q,
)
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_sharp_angular_diagonal import sharp_rows
from check_three_cell_phase_price_obstruction import gamma_survival
from check_three_cell_radial_angular_prices import positive_pivots
from check_three_cell_sharp_angular_diagonal import sharp_gram
from check_three_cell_phase_rate_transport import (
    verify_rate_transport, verify_lower_join, verify_right_transport,
)
from flint import arb_mat, arb_poly

def poly_at_range(coefficients,left,right):
    center=(left+right)/2
    radius=(right-left)/2
    polynomial=arb_poly(coefficients)(arb_poly([center,radius]))
    middle=polynomial[0]
    error=sum(abs(q) for q in list(polynomial)[1:])
    return (middle-error).union(middle+error)


MIN_GROUPS=((0,2),(3,6),(7,12),(13,20))
SPECTRAL_GROUPS=((0,4,Q(16,25)),(4,8,Q(3,5)))
SWITCH=Q(11,2)

def crossing(n1,n2,d):
    a=1+arb(n1)/2
    b=1+arb(n2)/2
    return d*((b.lgamma()-a.lgamma())/(b-a)).exp()

def strict_less(a,b):
    if a<b:
        return True
    assert a>b or a.is_exact() and b.is_exact() and a==b
    return False

def width_mass(a,b,c,nt,d):
    if b is not None and not strict_less(c,b):
        return gamma_strip(1+arb(nt[1])/2,a,b,d,d)
    if not strict_less(a,c):
        return gamma_strip(1+arb(nt[0])/2,a,b,d,d)
    return (gamma_strip(1+arb(nt[1])/2,a,c,d,d)
            +gamma_strip(1+arb(nt[0])/2,c,b,d,d))

@dataclass(frozen=True)
class Block:
    indices: tuple
    crossing: arb
    masses: tuple
    tail: arb
    weight: arb
    scale: tuple

def blocks(rate,edges,quad,factors,kind):
    d=1-enclose(rate)**2
    ends=[arb(0)]+[-enclose(e).log() for e in edges[1:-1]]+[None]
    records=[]
    if kind=='spectral':
        for first,count,gap in SPECTRAL_GROUPS:
            ns=tuple(2*j+1 for j in range(first,first+count))
            weights=[enclose(gap)*quad[n-1][2]*factors[0][(n-1)//2] for n in ns]
            masses=tuple(sum(w*quad[n-1][0][i] for w,n in zip(weights,ns,strict=True))
                         for i in range(len(ends)-1))
            tail=sum(w*quad[n-1][1] for w,n in zip(weights,ns,strict=True))
            scales=tuple(w/quad[n-1][2] for w,n in zip(weights,ns,strict=True))
            records.append(Block(ns,None,masses,tail,sum(weights),scales))
        return records
    assert kind=='minimum'
    for lo,hi in MIN_GROUPS:
        nt=(2*lo+1,2*hi+1)
        w=sum(quad[2*j][2]*factors[0][j] for j in range(lo,hi+1))
        cut=crossing(*nt,d)
        mass=tuple(w*width_mass(a,b,cut,nt,d) for a,b in zip(ends,ends[1:]))
        tail=w*width_mass(enclose(END),None,cut,nt,d)
        scale=tuple(w/quad[n-1][2] for n in nt)
        records.append(Block(nt,cut,mass,tail,w,scale))
    return records




def dot_upper(coefficients, responses):
    bounds = [dyad(x) for x in coefficients]
    assert all(max(abs(a), abs(b)) < 2**63 for a,b in bounds)
    assert int(responses.min()) > -2**63
    response_caps = np.max(np.abs(responses), axis=(1,2))
    cap = sum(max(abs(a), abs(b))*int(r) for (a,b),r in zip(bounds,response_caps,strict=True))
    assert cap < 2**61
    ranges = np.asarray(bounds,dtype=np.int64)
    cl,cu = ranges[:,0,None],ranges[:,1,None]
    rl,ru = responses[:,0,:],responses[:,1,:]
    return np.sum(np.maximum(np.maximum(cl*rl,cl*ru),np.maximum(cu*rl,cu*ru)),axis=0)


@cache
def prepare(rate, upper, ref, directions, denominator, edges, schedule, N, polar, diag, kind):
    rlo, rhi = map(enclose,(rate,upper))
    dlo, dhi = 1-rhi*rhi, 1-rlo*rlo
    kl, kh = rlo*rlo/dhi, rhi*rhi/dlo
    r, d, k = rlo.union(rhi), dlo.union(dhi), kl.union(kh)
    point = rate == upper
    if point:
        r, d, k = rlo, dlo, kl
    ends=[arb(0)]+[-enclose(e).log() for e in edges[1:-1]]+[None]
    end=enclose(END)
    rv=enclose(ref)
    polynomials=[]
    for direction in directions:
        tmp=[enclose(Q(v,denominator))*rv**i for i,v in enumerate(direction,1)]
        phi=[sum(tmp[i-1]*arb((-1)**j*comb(i,j))/factorial(j)
                 for i in range(max(j,1),len(tmp)+1)) for j in range(len(tmp)+1)]
        polynomials.append(phi)
    second=[[arb(2*j*(2*j-1))*phi[j] for j in range(1,len(phi))]
            for phi in polynomials]
    tailmom=[end.gamma_upper(arb(i+1)) for i in range(2*len(phi)-1)]
    tail_phi=[(sum(a*b*tailmom[i+j] for i,a in enumerate(phi) for j,b in enumerate(phi))
               *(-end).exp()).sqrt() for phi in polynomials]
    sharp=sharp_rows(rate,fine=True)
    locs={Q(i*i,N*N) for i in range(4*N+1)}
    locs.update(lo for lo,_,_,_ in sharp if lo<END)
    locs.update(lo for lo,_ in schedule if lo<END)
    locs.add(SWITCH)
    cut_index=[crossing(2*a+1,2*b+1,d) for a,b in MIN_GROUPS] if kind=='minimum' else []
    assert all(c<enclose(END) for c in cut_index)
    row_at={lo:i for i,(lo,_,_,_) in enumerate(sharp)}
    sch_at={lo:i for i,(lo,_) in enumerate(schedule)}
    panels=sorted([(enclose(t),None,row_at.get(t),sch_at.get(t)) for t in locs if t]+
                  [(a,i,None,None) for i,a in enumerate(ends[:-1])]+
                  [(a,None,None,None) for a in cut_index],
                  key=lambda p:float(p[0]))
    assert all(a[0]<b[0] for a,b in zip(panels,panels[1:]))
    quad=[]
    assert point
    surv=[gamma_survival(t/d if t is not None else None,polar) for t in ends]
    tail0=gamma_survival(end/d,polar)
    for n in range(1,polar+1):
        alpha=1+arb(n)/2
        gm=[a[n-1]-b[n-1] for a,b in zip(surv,surv[1:])]
        tail=tail0[n-1]
        w=d*(2*r)**n*alpha.gamma()**2/factorial(n)
        quad.append((gm,tail,w))
    pi=arb.pi()
    factors=[[q(n,m)/(m*pi)**2 for n in range(m,polar+1,2)] for m in range(1,diag+1)]
    scale=[(1+arb(n)/2).gamma()/factorial(n) for n in range(polar+3)]
    def density(n, x):
        return scale[n]*(2*x.sqrt())**n*(-x).exp() if n else (-x).exp()
    gpeak=[density(n,arb(n)/2) for n in range(polar+3)]
    def endpoint(t):
        s=t.sqrt()
        e=(-t).exp()
        if point:
            X=kl*t
            g=[(-X).exp(),2*X.sqrt()*(-X).exp()*(arb(3)/2).gamma()]
            for n in range(2,polar+3):
                g.append(g[n-2]*2*X/(n-1))
        else:
            tlo,thi=kl*t,kh*t
            g=[]
            for n in range(polar+3):
                level=arb(n)/2
                bound=density(n,tlo).union(density(n,thi))
                if not (tlo>level or thi<level):
                    bound=bound.union(gpeak[n])
                g.append(bound)
        diag0=[(m*pi)**2*sum(f*g[n] for n,f in zip(range(m,diag+1,2),factors[m-1]))
               for m in range(1,diag+1)]
        fitted=[]
        for phi in polynomials:
            value=arb(0)
            for c in reversed(phi):
                value=value*t+c
            fitted.append(value)
        return s,e,-s*e+pi.sqrt()*s.erf()/2,fitted,g,diag0
    data=[]
    prv=endpoint(panels[0][0])
    idx=-1
    rowidx=schidx=0
    block_active=[1]*len(cut_index)
    for (a,ste,ri,ci),(b,_,_,_) in zip(panels,panels[1:]):
        if not strict_less(a,enclose(SWITCH)):
            row_switch=1
        else:
            assert not strict_less(enclose(SWITCH),b)
            row_switch=0
        # The crossing object itself is also the sorted panel endpoint. Every
        # transition is certified by exact source identity or strict Arb order.
        for j,c in enumerate(cut_index):
            if a is c or a>c:
                block_active[j]=0
            else:
                assert a<c and (b is c or b<c)
        if ste is not None:
            idx=ste
        if ri is not None:
            rowidx=ri
        if ci is not None:
            schidx=ci
        assert idx>=0
        nex=endpoint(b)
        s0,e0,j0,F0,G0,H0=prv
        s1,e1,j1,F1,G1,H1=nex
        dlt=s1-s0
        w=e0-e1
        right=(j1-j0-s0*w)/dlt
        left=w-right
        taper=sharp[rowidx][2]
        row0=taper*(s0 if sharp[rowidx][3] else 1)
        row1=taper*(s1 if sharp[rowidx][3] else 1)
        rowbound=enclose(schedule[schidx][1])
        # Every g_n lies in the unimodal bound copied from the original point checker.
        xs=(kl*a,kh*b)
        dens=[g0.union(g1) for g0,g1 in zip(G0,G1)]
        for n in range(1,polar+3):
            cutoff=arb(n)/2
            if not (xs[0]>cutoff or xs[1]<cutoff):
                dens[n]=dens[n].union(gpeak[n])
        gpp=[None]+[2*k*((n*dens[n-2] if n>1 else arb(0))
                        -(2*n+1)*dens[n]+(n+1)*dens[n+2]) for n in range(1,polar+1)]
        hpp=[sum(f*gpp[n] for n,f in zip(range(m,diag+1,2),factors[m-1]))
                    for m in range(1,diag+1)]
        F=[poly_at_range(phi,a,b) for phi in polynomials]
        Fpp=[poly_at_range(phi2,a,b) for phi2 in second]
        if row_switch:
            H0=H1=[arb(0)]*diag
            hpp=[arb(0)]*diag
        data.append((idx,left,right,w*dlt*dlt/8,row0*(rowbound-row_switch),
                     row1*(rowbound-row_switch),
                     row0*(1-rowbound),F,Fpp,dens,gpp,hpp,
                     F0,F1,G0,G1,H0,H1,rowidx,schidx,tuple(block_active),row_switch))
        prv=nex
    return data,quad,tail_phi,factors,pi

@cache
def width_curvatures(radius,count,diag,angle):
    if radius is None:
        widths=[Q(j,count) for j in range(count+1)]
    else:
        mid=count//2
        widths=[Q(1,3)+Q(j-mid,mid)*radius for j in range(count+1)]
    segments=[(widths[max(0,j-1)],widths[min(count,j+1)]) for j in range(count+1)]
    def cos_bounds(a,b):
        aa=enclose(a*2).cos_pi()
        bb=enclose(b*2).cos_pi()
        out=aa.union(bb)
        if -(-a//1)<=b:
            out=out.union(arb(1))
        if -(-(a-Q(1,2))//1)+Q(1,2)<=b:
            out=out.union(arb(-1))
        return out
    data=[[(TABLE_SCALE,TABLE_SCALE)]*(count+1)]
    data.extend([dyad(cos_bounds(m*a,m*b)) for a,b in segments] for m in range(1,diag+1))
    data.extend([dyad(cos_bounds(m*a/2-Q(1,4),m*b/2-Q(1,4))) for a,b in segments]
                for m in range(1,angle+1))
    return np.array(data,dtype=np.int64).transpose(0,2,1)

def certify_price(args):
    """Match the rectangle checker's point-price calling convention."""
    rate, upper, edges, idx, price, schedule, row_scale, sharp, fine, probe, params, kind = args
    ref, direction = probe
    assert 0 < rate == upper < 1 and sharp and fine and row_scale == 1
    assert edges[0] == 1 and edges[-1] == 0
    assert all(a > b for a,b in zip(edges,edges[1:]))
    assert schedule[0][0] == 0 and all(0 < c < 1 for _,c in schedule)
    assert all(a < b for (a,_),(b,_) in zip(schedule,schedule[1:]))

    width,N,polar,diag,angle=params
    assert width > 0 and width % 6 == 0 and N > 0
    assert 0 < angle == len(price["probes"]) <= diag <= polar
    assert len(price["balance"]) == 3
    assert all(len(table) == len(edges)-1 and all(len(row) == 3 for row in table)
               for table in price["probes"])
    multiple = isinstance(price["eta"][0], (list, tuple))
    if multiple:
        # Combine the dyadic probe prices label by label before evaluating.
        assert len(price["eta"]) == len(direction)
        assert all(len(row) == 3 for row in price["eta"])
        assert len({len(terms) for terms in direction}) == 1
        directions = tuple(
            tuple(sum(price["eta"][j][i]*terms[k] for j,terms in enumerate(direction))
                  for k in range(len(direction[0]))) for i in range(3)
        )
        denominator = SCALE**2
    else:
        assert len(price["eta"]) == 3
        directions, denominator = (tuple(direction),), SCALE
    ctx.prec = 352 if multiple else 280
    eta = None if multiple else [arb(x)/SCALE for x in price["eta"]]
    xi = [arb(x)/SCALE for x in price["balance"]]
    psi = [[[arb(x)/SCALE for x in row] for row in table] for table in price["probes"]]
    panels,quad,tail_phi,factors,pi=prepare(rate,upper,ref,directions,denominator,edges,schedule,N,polar,diag,kind)
    radial_tail = sum(tail_phi) if multiple else tail_phi[0]*sum(abs(a) for a in eta)
    total=(radial_tail+(-enclose(END)).exp()*sum(map(abs,xi)))*arb(2)/3

    def radial_prices(values):
        response = values if multiple else [values[0]*a for a in eta]
        return [r+b for r,b in zip(response,xi,strict=True)]

    moments=[]
    for m,table in enumerate(psi,1):
        terms=[]
        for n,f in zip(range(m,polar+1,2),factors[m-1],strict=True):
            masses,tail,aa=quad[n-1]
            mean=[sum(a*b for a,b in zip(masses,column)) for column in zip(*table)]
            var=sum(sum(a*(b-mu.mid())**2 for a,b in zip(masses,column))
                    for column,mu in zip(zip(*table),mean))
            total+=aa*f*var+4*aa*tail*f*sum(abs(c-u) for c,u in zip(table[-1],mean))
            terms.append((n,mean,-2*f))
        moments.append(terms)
    gr=blocks(rate,edges,quad,factors,kind)
    co=[]
    ms=[]
    off=price['offset']
    linear=price.get('offset_price',[[0,0,0] for _ in off])
    assert len(linear)==len(gr) and all(len(row)==3 for row in linear)
    assert len(off)==len(gr)
    h0=(arb(1)/3).sin_pi()
    for block,offset,lam in zip(gr,off,linear,strict=True):
        assert len(offset)==3 and all(Q(0)<=Q(a)<=Q(1) for a in offset)
        s=[enclose(Q(a)) for a in offset]
        eta_s=[enclose(Q(z)) for z in lam]
        mass=sum(block.masses)
        moment=[sum(a*b for a,b in zip(block.masses,column)) for column in zip(*psi[0])]
        mean=[a/mass for a in moment]
        energy=sum(sum(a*b*b for a,b in zip(block.masses,col))
                   for col in zip(*psi[0]))-sum(a*a for a in moment)/mass
        total-=energy
        total-=mass*sum((a-h0)**2 for a in s)
        total+=mass*sum(c*(b-h0) for b,c in zip(s,eta_s))
        total+=block.tail*sum(abs(2*(a-b+c)-d) for a,b,c,d in zip(psi[0][-1],mean,s,eta_s))
        total+=arb(9)/4*block.tail
        co.append([[2*(a-b+c)-d for a,b,c,d in zip(p,mean,s,eta_s)] for p in psi[0]])
        ms.append(mass)
    print('directed prepared',len(panels),'radial panels; block masses',
          [float(v) for v in ms],flush=True)
    memo=None
    for ste,w0,w1,rw,c0,c1,guard,F,Fpp,g,gpp,hpp,F0,F1,g0,g1,h0,h1,ri,ci,which,sw in panels:
        def reserve(g):
            if kind=='spectral':
                return [sum(c*g[n] for n,c in zip(rec.indices,rec.scale,strict=True)) for rec in gr]
            return [rec.scale[k]*g[rec.indices[k]] for rec,k in zip(gr,which,strict=True)]
        def ang(g):
            out=[]
            for m,terms in enumerate(moments):
                out.append([sum(f*(psi[m][ste][i]-u[i])*g[n] for n,u,f in terms)
                           for i in range(3)])
            for listed,value in zip(co,reserve(g),strict=True):
                out[0]=[u+v*value for u,v in zip(out[0],listed[ste],strict=True)]
            return out
        radius=None
        U=enclose(min(3*radius,Q(4,3)) if radius else Q(4,3))
        V=enclose(min(radius,Q(2,3)) if radius else Q(2,3))
        # Fixed feasible width p on the panel: the row term is affine in sqrt(t).
        # Therefore L below bounds |d²F/du²|, using the same width radius.
        L=U*(max(abs(v).upper() for v in Fpp) if multiple else abs(Fpp[0])*max(abs(e).upper() for e in eta))
        Hpp=hpp[:]
        Hpp[0]-=sum(reserve(gpp))
        L+=sum(abs(h)*min(arb(3),(m*pi*U).upper())
               for m,h in enumerate(Hpp,1))
        L+=sum(sum(abs(x) for x in h)*min(arb(2),(m*pi*V).upper())
               for m,h in enumerate(ang(gpp),1))
        widths,grid,mesh=width_table(radius,width,diag,angle)
        def support(C,D,F,G):
            co=ang(G)
            D=D[:]
            D[0]-=pi**2*sum(reserve(G))
            rr=[[-price,C,*D] for price in radial_prices(F)]
            for m,L in enumerate(co,1):
                for i,p in enumerate(L):
                    rr[i].append(p)
            H=[dot_upper(a,widths) for a in rr]
            curvatures=width_curvatures(radius,width,diag,angle)
            curvature_coeffs=[[-2*C,*[-2*x for x in D],
                               *[(m*pi)**2*v[i] for m,v in enumerate(co,1)]] for i in range(3)]
            dual_scale=2**24
            mesh_scale=int(((mesh*mesh/8)*dual_scale).upper().ceil().unique_fmpz())
            B=[]
            assert 0 < mesh_scale < dual_scale
            for row in curvature_coeffs:
                maxbend=np.maximum(dot_upper(row,curvatures),0)
                # The quotient product is bounded by maxbend and the
                # remainder product is bounded by dual_scale squared.
                quotient,remainder=np.divmod(maxbend,dual_scale)
                B.append(quotient*mesh_scale+
                         (remainder*mesh_scale+(dual_scale-1))//dual_scale)
            assert all(max(abs(int(x.min())),abs(int(x.max())))+int(y.max()) < 2**61
                       for x,y in zip(H,B))
            maximum=arb(int(np.max(sum((a+b)[v] for a,b,v in zip(H,B,grid)))))/TABLE_SCALE**2
            return maximum
        key0=(ste,radius,ri,ci,which,sw)
        key1=(ste,radius,ri,ci,which,sw)
        if memo is not None and memo[0]==key0:
            s0=memo[1]
        else:
            s0=support(c0,h0,F0,g0)
        s1=support(c1,h1,F1,g1)
        memo=(key1,s1)
        total+=(w0*s0+w1*s1+rw*L).upper()
    num,ex=total.upper().man_exp()
    return idx, Q(int(num))*Q(2)**int(ex),tuple(ms)


def verify_radial(rate, price, directions, schedule):
    ctx.prec=384
    degree=len(directions[0])
    assert len(directions)==2 and all(len(row)==degree for row in directions)
    assert all(type(q) is int for row in directions for q in row)
    tail=Q(price['tail'])
    sharp=sharp_rows(rate,fine=True)
    _,exact_tail=sharp_gram(sharp,rate,degree)
    assert exact_tail<enclose(tail)
    weighted=[]
    for a,b,w,near in sharp:
        for i,(l,c) in enumerate(schedule):
            assert tail<c<1
            r=schedule[i+1][0] if i+1<len(schedule) else None
            left=max(a,l)
            ends=[x for x in (b,r) if x is not None]
            right=min(ends) if ends else None
            if right is None or left<right:
                weighted.append((left,right,w*enclose(c-tail),near))
    G,_=sharp_gram(weighted,rate,degree)
    B=arb_mat([[int(i==j) for j in range(degree)] for i in range(degree)])
    for tau,direction in zip(price['tau'],directions,strict=True):
        assert Q(0)<Q(tau)<Q(1)
        v=arb_mat([[enclose(Q(z,SCALE))] for z in direction])
        B-=enclose(Q(tau))*v*v.transpose()
    positive_pivots(B)
    pivot=positive_pivots(B.inv()-G)
    assert pivot>arb(36)/1000
    return pivot


def exact_endpoint(x):
    man,exponent=x.man_exp()
    return Q(int(man))*Q(2)**int(exponent)


def price_ellipsoid(price, constant, masses):
    # The radial coordinates are (beta_1,-beta_3) for each of the
    # two independent centered label moment vectors.
    radial=[]
    for label_price,weight in zip(price['eta'],price['tau'],strict=True):
        t=Q(weight)
        centered=[Q(3*k-sum(label_price),3*SCALE) for k in label_price]
        constant-=sum(a*a for a in centered)/(4*t)
        radial.append((t,(-centered[0]/(2*t),centered[2]/(2*t))))
    linear=price.get('offset_price',[[0,0,0] for _ in masses])
    angular=[]
    intervals=[]
    for row,offset,slope in zip(masses,price['offset'],linear,strict=True):
        lo,hi=exact_endpoint(row.lower()),exact_endpoint(row.upper())
        assert 0<lo<=hi
        intervals.append((lo,hi))
        c=tuple(map(Q,offset))
        eta=tuple(map(Q,slope))
        constant-=lo*sum(v*v for v in eta)/4
        angular.append((hi,tuple(a-b/2 for a,b in zip(c,eta,strict=True))))
    return constant,radial,angular,intervals


def ellipsoid_on_cube(ellipsoid,beta_center,beta_radius,offset_center,offset_radius):
    constant,radial,angular,_=ellipsoid
    for (weight,center),nominal in zip(radial,beta_center,strict=True):
        x,y=(a-b for a,b in zip(nominal,center,strict=True))
        constant+=weight*max(a*a+(a-b)**2+b*b
            for a in (x-beta_radius,x+beta_radius)
            for b in (y-beta_radius,y+beta_radius))
    for (weight,center),nominal in zip(angular,offset_center,strict=True):
        constant+=weight*sum(max((max(Q(0),a-offset_radius)-b)**2,
                                 (min(Q(1),a+offset_radius)-b)**2)
                             for a,b in zip(nominal,center,strict=True))
    return constant

@cache
def verify_spectral(rate):
    from check_three_cell_phase_spectral_reserve import gram
    ctx.prec=300
    for group in SPECTRAL_GROUPS:
        gram(rate,*group,256)


def verify_cell(input_data):
    price=input_data['price']
    rate=Q(input_data['rate'])
    assert rate==Q(19,20)
    directions=tuple(map(tuple,input_data['directions']))
    edges=tuple(map(Q,input_data['edges']))
    assert -enclose(edges[-2]).log()<enclose(END)
    schedule=tuple((Q(l),1/Q(v)+Q(price['tail']))
                  for l,v in zip(price['radial_breaks'],price['annular_reciprocals'],strict=True))
    kind=input_data['reserve_kind']
    assert kind in ('minimum','spectral')
    if kind=='spectral':
        verify_spectral(rate)
    pivot=verify_radial(rate,price,directions,schedule)
    print('annular Gram pivot',float(pivot),flush=True)
    opts=tuple(input_data['parameters'])
    _,val,mass=certify_price((rate,rate,edges,0,price,schedule,Q(1),True,True,(rate,directions),opts,kind))
    beta=tuple(tuple(map(Q,row)) for row in input_data['beta_center'])
    energy=Q(input_data['beta_halfwidth'])
    off=Q(input_data['offset_halfwidth'])
    assert len(beta)==2 and energy>0 and off>0
    offset=tuple(tuple(map(Q,row)) for row in price['offset'])
    ellipse=price_ellipsoid(price,val,mass)
    fixed=ellipsoid_on_cube(ellipse,beta,energy,offset,Q(0))
    with_off=ellipsoid_on_cube(ellipse,beta,energy,offset,off)
    deficit=Q(input_data['required_deficit'])
    assert with_off<-deficit
    lo,hi=map(Q,input_data['rate_band'])
    if lo==Q(22,25):
        verify_lower_join(deficit)
        verify_right_transport(deficit,hi,Q(input_data['band_deficit']))
    else:
        verify_rate_transport(deficit,lo,hi,Q(input_data['band_deficit']))
    print(kind,'reserve at',rate,'width/radial/degree parameters',opts,
          'upper at fixed offsets',float(fixed),'upper on offset cube',float(with_off),
          'beta centers',beta,'beta halfwidth',energy,'dyadic offsets',price['offset'],
          'offset halfwidth',off,'total reserve measure',sum(mass),flush=True)
    constant,radial,angular,mass_bands=ellipse
    return dict(name=input_data['name'],rate=str(rate),score_integral_bound=str(val),
                rank_prices=price['eta'],rank_weights=price['tau'],
                offset_prices=price.get('offset_price',[[0,0,0] for _ in mass]),
                fixed_offsets=price['offset'],
                reserve_mass_bounds=[list(map(str,pair)) for pair in mass_bands],
                ellipsoid_constant=str(constant),
                radial=[(str(w),list(map(str,c))) for w,c in radial],
                angular=[(str(w),list(map(str,c))) for w,c in angular])


def main(args):
    data=json.loads(args.input.read_text())
    assert data and len({row['name'] for row in data})==len(data)
    proved=[]
    for row in data:
        if not args.cell or row['name'] in args.cell:
            proved.append(verify_cell(row))
    if args.cell:
        assert set(args.cell)<={row['name'] for row in data}
    if args.output:
        args.output.write_text(json.dumps(proved,indent=2)+'\n')


if __name__=='__main__':
    cli=ArgumentParser()
    cli.add_argument('--input',type=Path,default=Path(__file__).with_name('three_cell_phase_block_cells.json'))
    cli.add_argument('--cell',action='append')
    cli.add_argument('--output',type=Path)
    main(cli.parse_args())
