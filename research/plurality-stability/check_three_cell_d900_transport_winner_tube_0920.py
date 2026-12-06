"""Directed replay of the low-positive D900 joint transport and winner test."""

import json
from fractions import Fraction as Q
from math import comb, factorial
from pathlib import Path
from flint import acb, arb, ctx

N = 128
LEFT = Q(223, 250)
RIGHT = Q(23, 25)

def real(q):
    q = Q(q)
    return arb(q.numerator) / q.denominator

def norm_sq(z):
    return z.real**2+z.imag**2

def profile(data):
    rows = data["panels"]
    final = Q(1)
    masses = [Q(0)]*3
    res = []
    for edge, widths, phase in rows:
        edge, widths, phase = Q(edge), tuple(map(Q,widths)), Q(phase)
        assert 0<=edge<final and min(widths)>=0 and sum(widths)==1
        masses = [mi + (final-edge)*wi for mi,wi in zip(masses,widths,strict=True)]
        res.append((edge,widths,phase))
        final = edge
    assert final==0 and masses==[Q(1,3)]*3
    return res

def exact_coeffs(rows, limit):
    edges = [arb(0)] + [-real(y).log() for y,_,_ in rows[:-1]]
    gam = []
    for m in range(limit+1):
        s = 1+real(Q(m,2))
        ag = s.gamma()
        up = [ag] + [e.gamma_upper(s) for e in edges[1:]] + [arb(0)]
        gam.append([a-b for a,b in zip(up[:-1],up[1:],strict=True)])
    coeff = [[[acb(0) for i in range(3)] for p in range(m+1)] for m in range(limit+1)]
    for l in range(limit+1):
        astr = []
        for edge,widths,phase in rows:
            if l==0:
                astr.append([acb(real(width)) for width in widths])
            else:
                start = phase
                b = []
                freq = 2*arb.pi()*l
                for width in widths:
                    # Positive sinc factor times the complex midpoint phase.
                    amp = (arb.pi()*l*real(width)).sin()/(arb.pi()*l)
                    a=freq*real((start+width/2)%1)
                    b.append(acb(amp*a.cos(),-amp*a.sin()))
                    start+=width
                astr.append(b)
        powers = []
        for k in range((limit-l)//2+1):
            powers.append([sum(a[i]*w for a,w in zip(astr,gam[l+2*k],strict=True)) for i in range(3)])
        for k in range(len(powers)):
            m=l+2*k
            scale=(arb(factorial(k))/arb(factorial(k+l))).sqrt()
            line = []
            for i in range(3):
                z=sum(((-1)**(k+j) * comb(k+l,k-j) * powers[j][i]/factorial(j)
                       for j in range(k+1)),acb(0))*scale
                line.append(z)
            coeff[m][l+k]=line
            coeff[m][k]=[z.conjugate() for z in line]
    return coeff

def degree_weights(coeff):
    return [sum(norm_sq(z) for row in block for z in row) for block in coeff]

def raising(block):
    m=len(block)-1
    out=[[acb(0) for i in range(3)]for p in range(m+2)]
    for p,row in enumerate(block):
        a,b=((-acb(0,2*p-m))*(arb(j)/2).sqrt() for j in (m-p+1,p+1))
        for i,z in enumerate(row):
            out[p][i]+=a*z
            out[p+1][i]+=b*z
    return out

def lowering(block):
    m=len(block)-2
    out=[[acb(0) for i in range(3)]for p in range(m+1)]
    for p in range(m+1):
        a,b=((acb(0,2*p-m))*(arb(j)/2).sqrt() for j in (m-p+1,p+1))
        for i in range(3):
            out[p][i]=a*block[p][i]+b*block[p+1][i]
    return out

def mp_values(coeff):
    up=[raising(b) for b in coeff[:-1]]
    down=[lowering(b) for b in coeff[1:]]
    action=[sum(a.conjugate()*b for aa,bb in zip(g,v,strict=True)
              for a,b in zip(aa,bb,strict=True)).real for g,v in zip(coeff[1:],up,strict=True)]
    return up,down,action

def mp_slice(partial_norm, info, lo, hi, rad):
    up,down,action = info
    # Interval dependence is reduced by the exact maximum and endpoint minimum.
    c=[]
    K=arb(0)
    for m in range(N):
        a,b=(1-lo)*lo**m,(1-hi)*hi**m
        t=max(lo,min(hi,Q(m,m+1)))
        up_bound=(1-t)*t**m
        c.append(real(min(a,b)).union(real(up_bound)))
        K=max(K, (real(up_bound)*m*arb(m+1).sqrt()).upper())
    val=sum(cm*t for cm,t in zip(c,action,strict=True))
    gl=arb(0)
    for m in range(N+1):
        for p in range(m+1):
            for i in range(3):
                q=acb(0)
                if m:
                    q+=c[m-1]*up[m-1][p][i]
                if m<N:
                    q+=c[m]*down[m][p][i]
                gl+=abs(q.real).upper()**2+abs(q.imag).upper()**2
    assert partial_norm > rad
    err=1-(partial_norm-rad)**2
    # m>=N: c_m b_m increases in r on this interval and decreases in m.
    assert hi < Q(N,N+1)
    assert hi**2*(N+1)*(N+2)<N**2
    tail=real((1-hi)*hi**N)*N*arb(N+1).sqrt()*err
    return val-gl.sqrt()*rad-K*rad**2-tail, val,gl.sqrt(),K,tail


def multiply_coordinate(h, dim):
    c = acb(1) if dim == 0 else acb(0,-1)
    n = len(h)-1
    out = [[acb(0) for _ in range(m+1)] for m in range(n)]
    for m in range(1,n+1):
        for p in range(m):
            lo,hi=(arb(m-p)/2).sqrt(),(arb(p+1)/2).sqrt()
            out[m-1][p]+=c*lo*h[m][p]+c.conjugate()*hi*h[m][p+1]
    for m in range(n-1):
        for p,value in enumerate(h[m]):
            lo,hi=(arb(m-p+1)/2).sqrt(),(arb(p+1)/2).sqrt()
            out[m+1][p]+=c.conjugate()*lo*value
            out[m+1][p+1]+=c*hi*value
    return out

def multiply_polynomial(h,q):
    degree=max(a+b for a,b in q)
    m={}
    m[0,0]=h
    for d in range(1,degree+1):
        for a in range(d+1):
            b=d-a
            m[a,b]=multiply_coordinate(m[a-1,b],0) if a else multiply_coordinate(m[a,b-1],1)
    out=[[acb(0) for _ in range(j+1)] for j in range(len(h)-degree)]
    for (a,b),c in q.items():
        for row,v in zip(out,m[a,b]):
            for p,z in enumerate(v):
                row[p]+=c*z
    return out

def prepare_winner(coeff,i,j,q):
    h=[[row[i] for row in block] for block in coeff]
    contrast=[[row[i]-row[j] for row in block]for block in coeff]
    v=multiply_polynomial(multiply_polynomial(h,q),q)
    c=[sum(a.conjugate()*b for a,b in zip(w,d,strict=True)).real
       for w,d in zip(v,contrast)]
    order=max(sum(power) for power in q)
    q4=multiply_polynomial(multiply_polynomial(v[:2*order+1],q),q)[0][0].real
    assert q4>0
    return c,q4.sqrt(),v[0][0].real

def check_winner(coeff, data, steps, caps, tail_cap):
    assert len(data)==len(caps)==2 and data[0][0]==data[1][0][::-1]
    for row, cap in zip(data,caps,strict=True):
        k,j = row[0]
        q={tuple(ij):real(x) for ij,x in row[1]}
        assert max(sum(power) for power in q)<=4
        c,norm,prob=prepare_winner(coeff,k,j,q)
        n=len(c)-1
        tail=(real(RIGHT)**(n+1)*norm*(arb(2)/3).sqrt()).upper()
        bounds=[]
        for lo,hi in steps:
            # Interval Horner evaluation for one rate slab.
            r=real(lo).union(real(hi))
            val=arb(0)
            for x in reversed(c):
                val=val*r+x
            bounds.append((val+tail).upper())
        print("winner",k+1,j+1,"mass",float(prob.mid()),"norm",float(norm.upper()),
              "tail",float(tail),"upper entire band",float(max(bounds)),flush=True)
        assert prob>0 and tail<real(tail_cap) and max(bounds)<real(cap)

def check_head(rows):
    from check_three_cell_d900_joint_moment_0920 import directions
    edges=[arb(0)]+[-real(x).log()for x,_,_ in rows[:-1]]
    width=[[real(w) for w in widths]for _,widths,_ in rows]
    vals=[]
    for col in directions():
        lag=[]
        for t in edges:
            lag_t=[arb(1),1-t]
            for j in range(1,len(col)):
                lag_t.append(((2*j+1-t)*lag_t[-1]-j*lag_t[-2])/(j+1))
            lag.append((-t).exp()*sum(real(q)*(lag_t[j]-lag_t[j+1])for j,q in enumerate(col)))
        lag.append(arb(0))
        v=[sum((b-a)*w[i]for a,b,w in zip(lag[:-1],lag[1:],width,strict=True))for i in range(3)]
        vals.append((v[0],-v[2]))
    a,b=vals
    assert real('.208')<a[0]<real('.229') and real('.106')<a[1]<real('.125')
    assert b[0]>0 and b[1]<real('.14') and b[1]-real(Q(5,9))*b[0]>-real('.230')
    print("verified exact balanced low positive D900 head",[[float(z.mid())for z in row]for row in vals],flush=True)
    return (*a, *b)

def old_width_head(rows, physical):
    """The order-186 row sine and rank observations of an ordinary width profile."""
    from three_cell_radial_angular_rank_probe import make_rank_probe

    edges = [Q(1), *(edge for edge, _, _ in rows)]
    widths = [width for _, width, _ in rows]
    scale = real(1 - RIGHT**2)
    endpoints = [-real(e).log() / scale for e in edges[:-1]]
    means, ranked = [], []
    for m in (1, 2):
        weights = [arb(0) for _ in rows]
        for n in range(m,187,2):
            shape = 1 + arb(n)/2
            gamma = shape.gamma()
            coefficient = 2*scale*real(RIGHT**n)*gamma**2/(
                (m*arb.pi())**2 * factorial((n-m)//2) * factorial((n+m)//2))
            masses = [t.gamma_upper(shape)/gamma for t in endpoints]+[arb(0)]
            weights = [w+coefficient*(a-b)
                       for w,a,b in zip(weights,masses[:-1],masses[1:],strict=True)]
        mass = sum(weights)
        probe = make_rank_probe(RIGHT,186,m,mass,tuple(edges))
        rank = [a-probe.center_coefficient*b for a,b in zip(probe.masses,weights,strict=True)]
        base = (arb(m)/3).sin_pi()
        for i in range(3):
            values = [(m*real(w[i])).sin_pi()-base for w in widths]
            means.append(sum(a*b for a,b in zip(weights,values,strict=True))/mass.sqrt())
            ranked.append(sum(a*b for a,b in zip(rank,values,strict=True)))
    return (*physical,*means,*ranked)


def verify_previous_regions(roots, src):
    """Check the old corridor overlap and the second reference's strict exterior margins."""
    from check_three_cell_d900_observer_gate_inclusion_0920 import DEN
    from check_three_cell_d900_positive_corner_0920 import phases
    from check_three_cell_d900_positive_ray_high_0920 import load_xz

    old, new = roots
    cap = load_xz("three_cell_d900_far_southern_cap_0920.json.xz")
    upper = load_xz("three_cell_d900_positive_upper_right_0920.json.xz")["prices"][1]
    corner = load_xz("three_cell_d900_positive_corner_prices_0920.json.xz")[0]
    south = json.loads((src/"three_cell_d900_southern_directional_0920.json").read_text())["south"]
    coef = phases(upper)[0]
    theta = real(upper["theta"][1][1])
    left, right = (tuple(map(real,z["head_center"])) for z in (corner,upper))
    southern = (arb(0),arb(0),*map(real,south["center"]))

    def dist(a,b):
        x,y = a[2]-b[2], a[3]-b[3]
        return 2*theta*(x*x+y*y-x*y)+sum(
            real(d)*(u-v)**2 for d,u,v in zip(coef,a[4:],b[4:],strict=True))

    def scalar(a,b):
        return sum(real(x)*y for x,y in zip(a,b,strict=True))

    blend = real(Q(2,25))
    corridor_position = tuple((1-blend)*a+blend*b for a,b in zip(left,right,strict=True))
    assert real(".208")<old[0]<real(".2106") and real(".12256")<old[1]<real(".125")
    assert dist(old,corridor_position)<real(".00004")

    # The upper/distant ray, static southern regions and southeast corridors
    # are removed by the already checked radial conditions and this first pair.
    assert real(".209")<new[0]<real(".227") and real(".114")<new[1]<real(".124")
    axial = scalar(cap["normal"],new)-scalar(cap["normal"],tuple(map(real,cap["center"])))
    assert axial < real(".056301")
    gate = json.loads((src/"three_cell_d900_observer_head_gate_0920.json").read_text())
    direction = [Q(0)]*16
    for k,j in gate["query"]["ineq_multipliers"]:
        direction[k%16] += Q(-j if k<16 else j,DEN)
    observer = scalar(direction,new)-real(gate["support_cap"])
    gate2 = json.loads((src/"three_cell_d900_southern_observer_0920.json").read_text())["plane"]
    observer2 = scalar(gate2["head_normal"],new)-real(gate2["constant"])
    assert observer<real("-.80466") and observer2<real("-.25529")
    squared_distance = dist(new,right)
    assert squared_distance > real(".0093709")

    def tube_margin(start,r0,r1,squared=False):
        a,b,d = dist(new,start),squared_distance,dist(start,right)
        coefficients = (a-r0,b-a-d,d) if squared else (a-r0*r0,b-a-d-2*r0*r1,d-r1*r1)
        f0,f1,f2 = (z.lower() for z in coefficients)
        assert f2>0
        # Coefficientwise lower bounds are valid for lambda >= 0.
        # The unconstrained minimum of their quadratic is a lower bound.
        return (f0-f1*f1/(4*f2)).lower()

    ordinary_margin = tube_margin(left,real(".0029"),arb(0),squared=True)
    southern_margin = tube_margin(southern,real(".030"),real(".037"))
    assert ordinary_margin>real(".0033374") and southern_margin>real(".0045525")
    print("outside reference axial and two observers",float(axial.upper()),float(observer.upper()),
          float(observer2.upper()),"right distance squared",float(squared_distance.lower()),
          "corridor margins",float(ordinary_margin),float(southern_margin),flush=True)


def check_one(data, steps, radius, required, winner_caps, tail_cap):
    rows = profile(data)
    head = check_head(rows)
    coeff = exact_coeffs(rows, N)
    weights = degree_weights(coeff)
    partial_norm = sum(weights[:-1]).sqrt()
    check_winner(coeff,data["winner_probes"],steps,winner_caps,tail_cap)
    ops = mp_values(coeff)
    out = [mp_slice(partial_norm,ops,lo,hi,real(radius)) for lo,hi in steps]
    margin = min(z[0].lower() for z in out)
    assert margin > real(required)
    print("radius",radius,"minimum margin",float(margin),
          "smallest center",min(float(z[1].lower()) for z in out),
          "largest gradient",max(float(z[2].upper()) for z in out),
          "largest block norm",max(float(z[3].upper()) for z in out),
          "largest tail",max(float(z[4].upper()) for z in out),flush=True)
    return rows,head,weights


def main():
    from check_three_cell_radial_purity_extension import simplex

    ctx.prec = 448
    src = Path(__file__).resolve().parent
    packet = json.loads((src/"three_cell_d900_transport_winner_tube_0920.json").read_text())
    step = Q(1,1000)
    count = (RIGHT-LEFT)/step
    assert count.denominator == 1
    steps = [(LEFT+j*step,LEFT+(j+1)*step) for j in range(count.numerator)]

    rows,head,_ = check_one(packet,steps,Q(3,50),".0027518",("-.02556","-.09199"),".000825")
    width0 = old_width_head(rows,head)
    data = packet["outside_reference"]
    rows,head,weights = check_one(data,steps,Q(1,25),".0098178",("-.40587","-.43210"),".000177")
    width1 = old_width_head(rows,head)
    verify_previous_regions((width0,width1),src)

    # Audit the ordinary energy on the second tube independently of transport.
    r = real(RIGHT)
    centered = sum(r**m*weights[m] for m in range(1,N+1))
    value = arb(1)/3+(centered.sqrt()+r.sqrt()*real(Q(1,25)))**2+arb(2)/3*r**(N+1)
    assert value<real(".683") and simplex(real(LEFT))>value
    print("second tube whole-band ordinary stability upper",float(value.upper()),flush=True)


if __name__ == "__main__":
    main()
