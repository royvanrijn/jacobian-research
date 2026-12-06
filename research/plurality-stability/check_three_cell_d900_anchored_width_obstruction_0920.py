"""Directed rank-two same-label obstruction with an actual radial width table."""
from fractions import Fraction
from pathlib import Path
from itertools import product
import contextlib
import io
import json

import numpy as np
from flint import arb

with contextlib.redirect_stdout(io.StringIO()):
    import check_three_cell_d900_psd_quartet_obstruction_0920 as psd

base=psd.base
DATA=Path(__file__).with_name("three_cell_d900_angular_radial_localization_0920.json")
from check_three_cell_d900_rank_two_obstruction_0920 import dot, verify_tv


def width_table():
    packet=json.loads(DATA.read_text())
    y=[Fraction(x) for x in packet['survival_knots']]
    knot_widths=[[Fraction(x) for x in row] for row in packet['width_knots']]
    assert y==[Fraction(j,12) for j in range(13)]
    assert len(knot_widths)==len(y) and all(min(p)>0 and sum(p)==1 for p in knot_widths)
    assert all(sum((u[j]+v[j])/24 for u,v in zip(knot_widths,knot_widths[1:]))==Fraction(1,3)
               for j in range(3))
    x=[(-base.q(t).log()).sqrt() for t in y[1:]]
    slope=[[(v-u)*12 for u,v in zip(a,b)]for a,b in zip(knot_widths,knot_widths[1:])]
    intercept=[[u-v*z for u,v in zip(p,m)] for p,m,z in zip(knot_widths,slope,y)]
    one_plus_tail=[]
    deg=base.order
    root2=arb(2).sqrt()
    for i,(lo,hi) in enumerate(base.state_panels):
        partial = [[arb(0) for _ in range(3)] for _ in range(deg+1)]
        for j in range(len(slope)):
            a=lo.max(x[j])
            b=hi.min(x[j-1]) if j else hi
            if a>=b:continue
            assert a<b
            moments1=base.gauss_powers(a,b,deg)
            moments2=[m/(2*root2**k) for k,m in enumerate(base.gauss_powers(root2*a,root2*b,deg))]
            for k in range(deg+1):
                poly=base.bernstein[i*(deg+1)+k]
                w1=base.pol_integral(poly,moments1)
                w2=base.pol_integral(poly,moments2)
                for l in range(3):
                    partial[k][l]+=base.q(intercept[j][l])*w1+base.q(slope[j][l])*w2
        one_plus_tail.extend(partial)
    t=base.masses[-1]
    assert t<arb(1)/12
    one_plus_tail.append([base.q(c)*t+base.q(d)*t*t/2 for c,d in zip(intercept[0],slope[0])])
    moments=[[sum((a[i] for g,a in zip(base.groups,one_plus_tail) if g==k),arb(0))
              for i in range(3)] for k in range(base.N)]
    assert all(abs(sum(p)-m)<arb('1e-40') for p,m in zip(moments,base.m))
    assert all(abs(sum(p[i] for p in moments)-arb(1)/3)<arb('1e-40') for i in range(3))
    table=[[a/m for a in p]for p,m in zip(moments,base.m)]
    return table



def closing_support(widths, x, y):
    """AM1 for the matrix [[1+x,y],[y,1-x]] in the centered label plane."""
    weights = [1+x+arb(3).sqrt()*y, 1+x-arb(3).sqrt()*y, 1-2*x]
    caps = [(arb.pi()*width).sin()/arb.pi() for width in widths]
    squares = [cap**2 for cap in caps]
    negative = [i for i, weight in enumerate(weights) if weight < 0]
    assert all(weight < 0 or weight >= 0 for weight in weights)
    assert len(negative) <= 1
    if negative:
        i = negative[0]
        j, k = [j for j in range(3) if j != i]
        squares[i] = (caps[j]-caps[k])**2
    return dot(weights, squares)


def replay(packet):
    J=base.J
    N=base.N
    L=J//2+1
    scale=1<<46
    assert set(packet)=={"U","S"}
    raw_u,raw_s=packet["U"],packet["S"]
    assert np.array(raw_u).shape==(L-1,N,2) and np.array(raw_s).shape==(L-1,3)
    assert all(type(v) is int and abs(v)<(1<<60)
               for arr in (raw_u,raw_s) for v in np.asarray(arr,dtype=object).ravel())
    widths=width_table()
    centered=[[v-arb(1)/3 for v in row] for row in widths]
    blocks=[[[dot(u,v) for v in centered] for u in centered]]
    factors=[centered]
    coupling=[None]
    neutral=arb(999)/1000
    bump=arb(1)/(1<<40)
    for U,S in zip(raw_u,raw_s,strict=True):
        u=[[arb(x)/scale for x in row] for row in U]
        a,b,c=(arb(x)/scale for x in S)
        s=[[neutral*(a+bump),neutral*b],[neutral*b,neutral*(c+bump)]]
        psd.positive_definite(s)
        factors.append(u)
        coupling.append(s)
        stage=[[dot(row,v) for v in u] for row in s]
        blocks.append([[dot(row,[mat[a] for mat in stage]) for a in range(N)]for row in u])
    angles=[2*arb.pi()*k/J for k in range(J)]
    mult=[2 if l<L-1 else 1 for l in range(1,L)]
    weights=[arb(1)]+[mult[l-1]/((arb.pi()*l/J).sin()/(arb.pi()*l/J))**2 for l in range(1,L)]
    F = [[[dot(widths[a],widths[b])+sum((mult[l-1]*blocks[l][a][b]*(l*angles[k]).cos()
                         for l in range(1,L)),arb(0))
            for k in range(J)] for b in range(N)] for a in range(N)]
    # The centered zeroth block comes from the same exact balanced width law.
    assert all(arb(0)<x<arb(1) for row in F for arr in row for x in arr)
    assert all(F[a][a][0]>arb(1)/3 for a in range(N))
    n=1<<41
    raw=np.array([[[round(n*float(x.mid())) for x in arr]for arr in row]for row in F],dtype=np.int64)
    assert all(abs(F[a][b][k]-arb(int(raw[a,b,k]))/n)<arb(2)/n
               for a,b,k in product(range(N),range(N),range(J)))
    max_violation=max(psd.cuts(raw,n))
    shape_slack=-arb(max_violation)/n-12/arb(n)
    assert shape_slack>arb(".0001")
    psd.four_point_hull()
    tv_slack=verify_tv(F)

    pair_slack=arb(1)
    for a,b in product(range(N),repeat=2):
        lower=sum(((x+y-1).max(0) for x,y in zip(widths[a],widths[b],strict=True)),arb(0))
        upper=sum((x.min(y) for x,y in zip(widths[a],widths[b],strict=True)),arb(0))
        for value in F[a][b]:
            slack=(value-lower).min(upper-value)
            assert slack>0
            pair_slack=pair_slack.min(slack)

    circle_slack=arb(1)
    local_budget_slack=arb(1)
    total=arb(0)
    for a in range(N):
        cap=sum((((arb.pi()*p).sin()/arb.pi())**2 for p in widths[a]),arb(0))
        for l in range(1,L):
            slack=cap-blocks[l][a][a]
            assert slack>0
            circle_slack=circle_slack.min(slack)
        local=arb(1)/3+sum((weights[l]*blocks[l][a][a] for l in range(L)),arb(0))
        assert local<1
        local_budget_slack=local_budget_slack.min(1-local)
        total+=base.m[a]*local
    assert total<arb(".957")

    # The first five radial states are the ungrouped Bernstein states on [0,1].
    # Their signed coefficients give the shifted Legendre polynomial P_4(2x-1).
    direction=[base.m[a]*c for a,c in enumerate((1,-4,6,-4,1))]
    overlap_value=sum((direction[a]*blocks[3][a][b]*direction[b]
                       for a,b in product(range(5),repeat=2)),arb(0))
    outer=((15+2*arb(30).sqrt())/35).sqrt()
    inner=((15-2*arb(30).sqrt())/35).sqrt()
    roots=[arb(0),(1-outer)/2,(1-inner)/2,(1+inner)/2,(1+outer)/2,arb(1)]
    polynomial=[1,-20,90,-140,70]
    l1=sum(((-1)**i*dot(polynomial,base.gauss_powers(a,b,4))
            for i,(a,b) in enumerate(zip(roots,roots[1:]))),arb(0))
    overlap_bound=9*l1*l1/(4*arb.pi()**2)
    assert overlap_value>overlap_bound+arb(".00177")

    # Localized shared covariance (AL16), tested in the same signed radial
    # direction across all observed residues. Use 1-|p(t)|^2 <= 2/3.
    shared_energy = sum(
        weights[l] * sum(
            (direction[a]*blocks[l][a][b]*direction[b]
             for a, b in product(range(5), repeat=2)), arb(0))
        for l in range(1, L)
    )
    polynomial_square = [sum(polynomial[i]*polynomial[j]
                             for i, j in product(range(5), repeat=2) if i+j == k)
                         for k in range(9)]
    radial_mass = 1 - (-arb(1)).exp()
    shared_upper = (2*radial_mass/3
                    * dot(polynomial_square, base.gauss_powers(arb(0), arb(1), 8)))
    print("shared radial-angular covariance", shared_energy.str(16),
          "upper", shared_upper.str(16), "violation", (shared_energy-shared_upper).str(16))
    assert shared_energy > shared_upper + arb(".05674")

    # AL14 on two rows of the first frequency, using a fixed AM1 dual matrix.
    x, y = -arb(683)/2000, -arb(1901)/5000
    determinant = 1-x*x-y*y
    assert determinant > 0
    first, second = 2, 5
    main_cap = (closing_support(widths[first], x, y)
                *closing_support(widths[second], -x, -y)/determinant).sqrt()
    block = [[weights[1]*blocks[1][a][b]/2 for b in range(N)] for a in range(N)]
    remainders = [(1-dot(widths[a], widths[a]))/2-block[a][a]
                  for a in (first, second)]
    assert min(remainders) > 0
    alias_cap = (remainders[0]*remainders[1]).sqrt()/224
    pair_value = abs(block[first][second])
    pair_upper = main_cap+alias_cap
    assert pair_value > pair_upper+arb(".0104")

    def gram(a,b,l=0):
        v=[dot(a,[row[j]for row in factors[l]]) for j in range(len(factors[l][0]))]
        w=[dot(b,[row[j]for row in factors[l]]) for j in range(len(factors[l][0]))]
        return dot(v,w) if l==0 else weights[l]*dot(v,[dot(row,w) for row in coupling[l]])

    a,b=base.weighted[:2]
    h=[[dot(w,[row[i] for row in centered])for i in range(3)] for w in (a,b)]
    x1,y1=h[0][0],-h[0][2]
    x2,y2=h[1][0],-h[1][2]
    assert arb(".208")<x1<arb(".229") and arb(".106")<y1<arb(".125")
    assert arb(0)<x2<arb(".666") and arb("-.230")+arb(5)/9*x2<y2<arb(".14")
    g11,g22,g12=gram(a,a),gram(b,b),gram(a,b)
    rate=arb(23)/25
    objective=sum(((8-k)*rate**k*gram(v,v,l) for (k,l),v in
                   zip(base.heads,base.weighted[2:],strict=True)),arb(0))
    a0,b0=(-rate).acos(),(rate/2).acos()
    threshold=3*(8*(a0*a0-b0*b0)-rate*(2*a0/(1-rate**2).sqrt()+b0/(1-rate**2/4).sqrt()))/(4*arb.pi()**2)
    assert objective>threshold+arb(".006")
    print("minimum TV slack",tv_slack.str(16),"shape slack bound",shape_slack.str(16))
    print("objective",objective.str(16),"threshold",threshold.str(16),
          "excess",(objective-threshold).str(16))
    print("total rank-two Parseval budget",total.str(16),
          "local budget slack",local_budget_slack.str(16),"Fourier cap slack",circle_slack.str(16))
    print("pair-probability slack",pair_slack.str(16),"projected Gram",*(v.str(16) for v in (g11,g22,g12)))
    print("exact actual-width projected coordinates",*(v.str(16) for v in (x1,y1,x2,y2)))
    print("universal radial-overlap direction",overlap_value.str(16),
          "upper",overlap_bound.str(16),"violation",(overlap_value-overlap_bound).str(16))
    print("first-frequency closing pair",pair_value.str(16),
          "upper",pair_upper.str(16),"violation",(pair_value-pair_upper).str(16))


if __name__=="__main__":
    packet=Path(__file__).with_name("three_cell_d900_anchored_width_obstruction_0920.json")
    replay(json.loads(packet.read_text()))
