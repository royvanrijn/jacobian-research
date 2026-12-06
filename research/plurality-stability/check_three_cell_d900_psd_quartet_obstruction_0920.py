"""Directed four-point and PSD obstruction at .920."""
from itertools import combinations, product
from pathlib import Path
import contextlib
import io
import json

import numpy as np
from flint import arb

with contextlib.redirect_stdout(io.StringIO()):
    import check_three_cell_d900_triangle_obstruction_0920 as base


def four_point_hull():
    """Certify that the 23 halfspaces have exactly the 14 allowed vertices."""
    edges = list(combinations(range(4), 2))
    E = np.eye(6,dtype=np.int64)
    rows = [np.r_[-v, 0] for v in E]
    for i, j, k in combinations(range(4),3):
        q = [E[edges.index(z)] for z in [(i,j),(i,k),(j,k)]]
        rows.extend(np.r_[sum(q)-2*v,1] for v in q)
    for i in range(4):
        rows.append(np.r_[[1 if i in z else -1 for z in edges],1])
    rows.append(-np.ones(7,dtype=np.int64))
    rows = np.array(rows)
    vertices = {tuple(int(v[i]==v[j]) for i,j in edges)
                for v in product(range(3),repeat=4)}
    assert len(rows)==23 and len(vertices)==14
    assert all((rows[:,:6]@v<=rows[:,6]).all() for v in np.array(tuple(vertices)))
    flagged = set()
    for block in np.array_split(np.array(list(combinations(range(23),6))),20):
        data = rows[block].copy()
        denominator = np.ones(len(data),dtype=np.int64)
        for i in range(6):
            pos = np.flatnonzero((data[:,i:,i]!=0).any(axis=1))
            data,denominator = data[pos],denominator[pos]
            p = (data[:,i:,i]!=0).argmax(axis=1)+i
            j = np.arange(len(data))
            data[j,i],data[j,p]=data[j,p].copy(),data[j,i].copy()
            new = data[:,i,i].copy()
            if i<5:
                numer=(data[:,i+1:,i+1:]*new[:,None,None]
                      -data[:,i+1:,i,None]*data[:,None,i,i+1:])
                assert np.all(numer%denominator[:,None,None]==0)
                data[:,i+1:,i+1:]=numer//denominator[:,None,None]
                data[:,i+1:,i]=0
            denominator = new
        x = np.empty((len(data),6),dtype=np.int64)
        for i in range(5,-1,-1):
            numer=data[:,i,6]*denominator-(data[:,i,i+1:6]*x[:,i+1:]).sum(axis=1)
            assert np.all(numer%data[:,i,i]==0)
            x[:,i] = numer//data[:,i,i]
        x = x*np.sign(denominator[:,None])
        d = np.abs(denominator)
        passes = (x@rows[:,:6].T<=d[:,None]*rows[:,6]).all(axis=1)
        assert np.all(x[passes] % d[passes,None]==0)
        flagged.update(map(tuple,x[passes]//d[passes,None]))
    assert flagged==vertices


def cuts(raw, scale):
    R,_,J=raw.shape
    shifts = np.arange(J)
    tri = max(int(np.max(raw[:,:,k,None,None] + raw[None,:,:,(shifts-k)%J]
                         - raw[:,None,:,:] - scale)) for k in shifts)
    idx = np.arange(R*J)
    matrix = raw[idx[:,None]//J,idx[None,:]//J,(idx[None,:]-idx[:,None])%J]
    clique,star=-10*scale,-10*scale
    for i in idx[::J]:
        for j in idx[i:]:
            u=matrix[i,i:]+matrix[j,i:]
            local=scale-matrix[i,j]-u[:,None]-u[None,:]-matrix[i:,i:]
            clique=max(clique,int(local.max()))
        for j in idx:
            u=matrix[i,j:]-matrix[j,j:]
            local=matrix[i,j]-scale+u[:,None]+u[None,:]-matrix[j:,j:]
            star=max(star,int(local.max()))
    return tri,clique,star


def positive_definite(M):
    """Interval Cholesky with a strict positive lower bound at every pivot."""
    n = len(M)
    pivots=[]
    L=[[arb(0) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(i+1):
            v=M[i][j]-sum((L[i][k]*L[j][k] for k in range(j)),arb(0))
            if i==j:
                assert v>0
                pivots.append(v)
                L[i][j]=v.sqrt()
            else:
                L[i][j]=v/L[j][j]
    return min(pivots,key=lambda x: float(x.lower()))


def replay(packet):
    J,N,S,rate,K=16,14,1<<34,arb(23)/25,8
    groups=base.groups
    m=base.m
    ids=np.full((N,N,J),-1,dtype=np.int64)
    n=0
    for a,b,k in product(range(N),range(N),range(J)):
        if ids[a,b,k]<0:
            ids[a,b,k]=ids[a,b,-k%J]=ids[b,a,k]=ids[b,a,-k%J]=n
            n+=1
    assert isinstance(packet,list) and len(packet)==n
    assert all(type(v) is int and 0<=v<=S for v in packet)
    raw=np.array(packet,dtype=np.int64)[ids]
    deficits=cuts(raw,S)
    assert max(deficits)<S//1000, deficits
    tau=arb(1)/100
    eps=arb(1)/16
    m2=sum(u*u for u in m)
    mu = [[arb(int(raw[a,b].sum()))/(J*S) for b in range(N)] for a in range(N)]
    res=[(1-tau)*(sum((x*p for x,p in zip(row,m)),arb(0))-arb(1)/3) for row in mu]
    avg=sum((x*p for x,p in zip(res,m)),arb(0))
    correction=[[-u-v+avg for v in res]for u in res]
    assert all(abs(q)<arb("0.00000010") for row in correction for q in row)
    # The neutral kernel differs from 1/3 by at most 2*eps.
    # This gives uniform strict slack in each shape constraint.
    assert 2*eps<arb(1)/3
    neutral_slack = (arb(2)/3 - 6*eps).min(1 - 12*eps)
    row_slack = (tau*neutral_slack - (1-tau)*arb(max(deficits))/S
                 - 6*arb("0.00000010"))
    assert row_slack > arb(".001")
    F = [[[
        (1-tau)*arb(int(raw[a,b,k]))/S
        +tau*(arb(1)/3+eps*(int(a==b)-m[a]*m[b]/m2
                           +int(a==b)*(int(k==0)-arb(1)/J)))
        +correction[a][b]
        for k in range(J)]
        for b in range(N)]
        for a in range(N)]
    assert all(arb(0)<x<arb(1) for row in F for arr in row for x in arr)
    assert all(F[a][a][0]>arb(1)/3 for a in range(N))
    tvslack=arb(1)
    for w,(a,b) in enumerate(base.state_panels):
        for i in range(base.order+1):
            for j in range(i+1,min(i+4,base.order+1)):
                u=w*(base.order+1)+i
                v=w*(base.order+1)+j
                cut=((base.comb(base.order,i)*base.masses[v])/
                     (base.comb(base.order,j)*base.masses[u]))**(arb(1)/(j-i))
                cut=a+(b-a)*cut/(1+cut)
                z=base.gauss_powers(a,cut,base.order)
                tv=base.pol_integral(base.bernstein[u],z)/base.masses[u]-base.pol_integral(base.bernstein[v],z)/base.masses[v]
                g,h=groups[u],groups[v]
                for c,k in product(range(N),range(J)):
                    slack=tv-abs(F[g][c][k]-F[h][c][k])
                    assert slack>0
                    tvslack=tvslack.min(slack)

    four_point_hull()
    B=[]
    pivots=[]
    for l in range(J//2+1):
        cs=[(2*arb.pi()*l*k/J).cos()/J for k in range(J)]
        B.append([[sum((x*c for x,c in zip(F[a][b],cs)),arb(0))
                   -(arb(1)/3 if l==0 else 0)
                   for b in range(N)]for a in range(N)])
        # B[0]m=0 exactly. Deleting any index with m[a]>0 suffices.
        pivots.append(positive_definite([row[:-1] for row in B[0][:-1]] if l==0 else B[l]))

    def gram(v,w,l=0):
        vfactor=2/(((arb.pi()*l/J).sin()/(arb.pi()*l/J))**2) if l else arb(1)
        return sum((v[a]*B[l][a][b]*w[b] for a,b in product(range(N),repeat=2)),arb(0))*vfactor

    a,b=base.weighted[:2]
    g11,g22,g12=gram(a,a),gram(b,b),gram(a,b)
    y1=arb(".113")
    x1=(y1+(2*g11-3*y1*y1).sqrt())/2
    u=(x1,y1-x1,-y1)
    r=( (g22-g12*g12/g11)/g11 ).sqrt()
    x2=g12*x1/g11+r*(u[2]-u[1])/arb(3).sqrt()
    y2=g12*y1/g11-r*(u[1]-u[0])/arb(3).sqrt()
    assert arb(".208")<x1<arb(".229") and arb(".106")<y1<arb(".125")
    assert arb(0)<x2<arb(".666") and arb("-.230")+arb(5)/9*x2<y2<arb(".14")
    objective=sum(((K-k)*rate**k*gram(v,v,l) for (k,l),v in
                   zip(base.heads,base.weighted[2:],strict=True)),arb(0))
    a0,b0=(-rate).acos(),(rate/2).acos()
    threshold=3*(K*(a0*a0-b0*b0)-rate*(2*a0/(1-rate**2).sqrt()+b0/(1-rate**2/4).sqrt()))/(4*arb.pi()**2)
    assert objective>threshold+arb(".20")
    # Remaining zero-frequency rank after the two physical probes.
    contraction_a=[sum((x*y for x,y in zip(row,a)),arb(0)) for row in B[0]]
    contraction_b=[sum((x*y for x,y in zip(row,b)),arb(0)) for row in B[0]]
    residual_trace=sum((m[i]*(B[0][i][i]-(g22*contraction_a[i]**2-2*g12*contraction_a[i]*contraction_b[i]
                                             +g11*contraction_b[i]**2)/(g11*g22-g12*g12))
                        for i in range(N)),arb(0))
    assert residual_trace>arb(".0001")
    # AL10 counts true Fourier mass plus the alias cost of rank beyond two.
    sector = 1
    point = arb.pi()/J
    sinc_squared = (point.sin()/point)**2
    roots = [mass.sqrt() for mass in m]
    weighted_sector = [[roots[i]*B[sector][i][j]*roots[j]/sinc_squared
                        for j in range(N)] for i in range(N)]
    rank_probe_indices = (1, 2, 4)
    third_eigenvalue_floor = arb(".002")
    rank_probe = [[weighted_sector[i][j] - (third_eigenvalue_floor if i == j else 0)
                   for j in rank_probe_indices] for i in rank_probe_indices]
    rank_probe_pivot = positive_definite(rank_probe)
    sector_trace = sum((weighted_sector[i][i] for i in range(N)), arb(0))
    zero_trace = sum((m[i]*(B[0][i][i]+arb(1)/3) for i in range(N)), arb(0))
    alias_charge = ((J-sector)**2-sector**2)*third_eigenvalue_floor/sector**2
    alias_budget_lower = zero_trace+2*(sector_trace+alias_charge)
    assert alias_budget_lower > arb("1.7")
    print("raw triangle, clique, star violations", [float(x/S) for x in deficits])
    print("minimum triangle, clique and star slack",row_slack.str(16))
    print("minimum TV slack",tvslack.str(16),"Cholesky pivots", *(v.str(8) for v in pivots))
    print("objective",objective.str(16),"contact threshold",threshold.str(16),
          "excess",(objective-threshold).str(16))
    print("projected Gram",*(v.str(16) for v in (g11,g22,g12)))
    print("physical coordinates",*(v.str(16) for v in (x1,y1,x2,y2)))
    print("strict weighted zero-mode Schur residual",residual_trace.str(16))
    print("first angular rank-probe least Cholesky pivot",rank_probe_pivot.str(12))
    print("single-sector AL10 lower bound",alias_budget_lower.str(16))
    D = np.sqrt(np.array([float(x) for x in m]))
    z0=np.array([[float(x) for x in row] for row in B[0]])*D[:,None]*D[None,:]
    print("weighted zero-mode numerical eigenvalues", np.linalg.eigvalsh(z0)[::-1])


if __name__=="__main__":
    packet=Path(__file__).with_name("three_cell_d900_psd_quartet_obstruction_0920.json")
    replay(json.loads(packet.read_text()))
