"""Directed fixed-rank same-label kernel at .920."""
from itertools import product
from pathlib import Path
import json

import numpy as np
from flint import arb

import check_three_cell_d900_psd_quartet_obstruction_0920 as psd

base = psd.base
J = base.J
N = base.N
L = J // 2 + 1
SCALE = 1 << 38


def dot(x, y):
    return sum((a*b for a,b in zip(x,y,strict=True)), arb(0))


def centered_factors(U, S):
    u = [[[arb(v)/SCALE for v in row] for row in block] for block in U]
    raw_mean = [dot(base.m, [a[j] for a in u[0]]) for j in range(2)]
    u[0] = [[x-y for x,y in zip(row,raw_mean,strict=True)] for row in u[0]]
    scale = arb(999)/1000
    bump = arb(1)/(1 << 30)
    matrices=[]
    for a,b,c in S:
        A=arb(a)/SCALE+bump
        C=arb(c)/SCALE+bump
        B=arb(b)/SCALE
        M=[[scale*A,scale*B],[scale*B,scale*C]]
        psd.positive_definite(M)
        matrices.append(M)
    return u, matrices


def verify_tv(F):
    tvslack=arb(1)
    for w,(low,high) in enumerate(base.state_panels):
        for i in range(base.order+1):
            for j in range(i+1,min(i+4,base.order+1)):
                u=w*(base.order+1)+i
                v=w*(base.order+1)+j
                odds=((base.comb(base.order,i)*base.masses[v])/
                      (base.comb(base.order,j)*base.masses[u]))**(arb(1)/(j-i))
                cut=low+(high-low)*odds/(1+odds)
                z=base.gauss_powers(low,cut,base.order)
                tv=base.pol_integral(base.bernstein[u],z)/base.masses[u]-base.pol_integral(base.bernstein[v],z)/base.masses[v]
                g,h=base.groups[u],base.groups[v]
                for c,k in product(range(N),range(J)):
                    slack=tv-abs(F[g][c][k]-F[h][c][k])
                    assert slack>0
                    tvslack=tvslack.min(slack)
    return tvslack


def fail_common_simplex_frame(U0, S0):
    root00=S0[0][0].sqrt()
    root10=S0[1][0]/root00
    root11=(S0[1][1]-root10*root10).sqrt()
    z = [[v[0]*root00+v[1]*root10,v[1]*root11] for v in U0[:2]]
    assert all(arb(2)/3*dot(a,a)<1 for a in z)
    norms = [dot(row,row).sqrt() for row in z]
    assert all(1/arb(6).sqrt() < r < 2/arb(6).sqrt() for r in norms)
    angle = (dot(z[0],z[1])/(norms[0]*norms[1])).acos()
    period = 2*arb.pi()/3
    distance = angle.min(abs(angle-period))
    allowed_radius = sum((arb.pi()/3-(1/(arb(6).sqrt()*r)).acos() for r in norms),arb(0))
    arc_gap = distance-allowed_radius
    assert arc_gap>arb(".20")
    steps=256
    one_third=arb(1)/3
    scale=(2*one_third).sqrt()
    radius=period/(2*steps)
    upper=-arb(1)
    for j in range(steps):
        center=period*(2*j+1)/(2*steps)
        phi=[center+k*period for k in range(3)]
        values=[[one_third+scale*(a*theta.cos()+b*theta.sin()) for theta in phi] for a,b in z]
        best_at_center=min([v.upper() for row in values for v in row])
        upper=upper.max(best_at_center+radius)
    assert upper<arb("-.025")
    return upper, arc_gap


def replay(packet):
    assert set(packet)=={"U","S"}
    U,S=packet["U"],packet["S"]
    assert np.array(U).shape==(L,N,2) and np.array(S).shape==(L,3)
    assert all(type(v) is int and abs(v)<(1<<58) for v in np.asarray(U,dtype=object).ravel())
    assert all(type(v) is int and abs(v)<(1<<58) for v in np.asarray(S,dtype=object).ravel())
    u, matrices=centered_factors(U,S)
    blocks=[]
    for phi,A in zip(u,matrices,strict=True):
        stage=[[dot(row,v) for v in phi] for row in A]
        blocks.append([[dot(row,[mat[a] for mat in stage]) for a in range(N)]for row in phi])
    F = [[[arb(1)/3+sum(((2 if 0<l<L-1 else 1)*blocks[l][a][b]*(2*arb.pi()*l*k/J).cos()
                         for l in range(L)),arb(0))
           for k in range(J)] for b in range(N)] for a in range(N)]
    # Centering the factors makes balance exact, even after dyadic rounding.
    assert all(arb(0)<x<arb(1) for row in F for arr in row for x in arr)
    assert all(F[a][a][0]>arb(1)/3 for a in range(N))
    n=1<<41
    raw=np.array([[[round(n*float(x.mid())) for x in arr]for arr in row]for row in F],dtype=np.int64)
    assert all(abs(F[a][b][k]-arb(int(raw[a,b,k]))/n)<arb(2)/n
               for a,b,k in product(range(N),range(N),range(J)))
    max_violation=max(psd.cuts(raw,n))
    assert -arb(max_violation)/n-12/arb(n)>arb(".0006")
    psd.four_point_hull()
    tv_slack=verify_tv(F)
    weights=[arb(1)]+[(2 if l<L-1 else 1)/((arb.pi()*l/J).sin()/(arb.pi()*l/J))**2 for l in range(1,L)]
    budget=arb(1)/3+sum((weights[l]*sum((base.m[a]*blocks[l][a][a] for a in range(N)),arb(0))
                         for l in range(L)),arb(0))
    assert budget<arb(".998")

    def gram(a,b,l=0):
        v=[dot(a,[row[j]for row in u[l]]) for j in range(2)]
        w=[dot(b,[row[j]for row in u[l]]) for j in range(2)]
        return weights[l]*dot(v,[dot(row,w) for row in matrices[l]])

    a,b=base.weighted[:2]
    g11,g22,g12=gram(a,a),gram(b,b),gram(a,b)
    assert arb(".068")<g11<arb(".0785")
    y1=arb(".113")
    x1=(y1+(2*g11-3*y1*y1).sqrt())/2
    v=(x1,y1-x1,-y1)
    r=((g22-g12*g12/g11)/g11).sqrt()
    x2=g12*x1/g11+r*(v[2]-v[1])/arb(3).sqrt()
    y2=g12*y1/g11-r*(v[1]-v[0])/arb(3).sqrt()
    assert arb(".208")<x1<arb(".229") and arb(".106")<y1<arb(".125")
    assert arb(0)<x2<arb(".666") and arb("-.230")+arb(5)/9*x2<y2<arb(".14")
    rate=arb(23)/25
    objective=sum(((8-k)*rate**k*gram(v,v,l) for (k,l),v in
                   zip(base.heads,base.weighted[2:],strict=True)),arb(0))
    a0,b0=(-rate).acos(),(rate/2).acos()
    threshold=3*(8*(a0*a0-b0*b0)-rate*(2*a0/(1-rate**2).sqrt()+b0/(1-rate**2/4).sqrt()))/(4*arb.pi()**2)
    assert objective>threshold+arb(".20")
    common_frame_upper, arc_gap=fail_common_simplex_frame(u[0],matrices[0])
    print("minimum TV slack",tv_slack.str(16),"shape slack bound",(-arb(max_violation)/n-12/arb(n)).str(16))
    print("objective",objective.str(16),"threshold",threshold.str(16),
          "excess",(objective-threshold).str(16))
    print("total rank-two Parseval budget",budget.str(16))
    print("projected Gram",*(v.str(16) for v in (g11,g22,g12)))
    print("physical coordinates",*(v.str(16) for v in (x1,y1,x2,y2)))
    print("common label-frame angular separation beyond the arc radii",arc_gap.str(16))
    print("upper on the best-frame smallest mass in the first two states",common_frame_upper.str(16))


if __name__=="__main__":
    packet=Path(__file__).with_name("three_cell_d900_rank_two_obstruction_0920.json")
    replay(json.loads(packet.read_text()))
