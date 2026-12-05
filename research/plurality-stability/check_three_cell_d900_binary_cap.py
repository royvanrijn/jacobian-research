
"""Directed binary contrast and one-label defect comparison at the D900 outer cap."""
import argparse
import json
from fractions import Fraction as Q
from math import comb, factorial
from pathlib import Path
from bisect import bisect_right

from flint import arb, arb_mat, arb_poly, ctx

from check_three_cell_d900_inner_0888 import probe
from check_three_cell_radial_angular_prices import enclose, positive_pivots
from check_three_cell_radial_residual_price import laguerre_values

INPUT = Path(__file__).with_name("three_cell_d900_binary_cap.json")
B = None
D900 = tuple(Q(x, 2**24)*Q(".90")**j for j,x in enumerate(probe(), 1))


def diagonal_matrix(values):
    return arb_mat([[values[i] if i == j else arb(0) for j in range(len(values))]
                    for i in range(len(values))])


def polynomials(rate, degree, mode):
    """Hermite eigenbasis of the mode, with t^(mode/2) factored out."""
    r = enclose(rate)
    out = []
    first = int(mode == 0)
    for n in range(first, degree+first):
        scale = r**n * (r**mode * enclose(Q(factorial(n), factorial(n+mode)))).sqrt()
        out.append([scale*arb((-1)**k*comb(n+mode, n-k))/factorial(k) if k <= n else arb(0)
                    for k in range(degree+1)])
    return arb_mat(out)


def primitive(t, degree):
    if t is None:
        return [arb(0)]*(degree+1)
    result = [(-t).exp()]
    for j in range(1, degree+1):
        result.append(t**j*result[0]+j*result[-1])
    return result


def check_rows(rate, degree, cuts, rows, modes):
    """Verify each row on its list of angular modes."""
    tail = enclose(rate**(2*degree+1))
    largest_mode = max(m for row in modes for m in row)
    n = 2*degree+largest_mode
    ends = [primitive(t, n) for t in cuts]
    gram_rows = [
        [sum((left[j]-right[j])/d for left,right,d in zip(ends,ends[1:],row))
         for j in range(n+1)]
        for row in rows
    ]
    pivots=[]
    for group, moments in zip(modes, gram_rows, strict=True):
        for mode in group:
            basis = polynomials(rate, degree, mode)
            M = arb_mat([[moments[j+k+mode] for k in range(degree+1)]
                         for j in range(degree+1)])
            if not mode:
                constant = arb_mat([[x] for x in moments[:degree+1]])
                M -= constant*constant.transpose()/moments[0]
            G = basis*M*basis.transpose()
            pivots.append(positive_pivots(diagonal_matrix([arb(1)]*degree)-G))
    print("binary row PSD", rate, "tail", tail.upper().str(12),
          "min pivot", min(pivots).lower().str(12), flush=True)
    return tail


def simplex(rate):
    r=enclose(rate)
    return arb(1)/3+3*((-r).acos()**2-(r/2).acos()**2)/(4*arb.pi()**2)


def radial_tail_energy(rate, degree):
    lag = laguerre_values(B, degree)
    return (arb(1)/9+sum(enclose(rate**(2*j))*(lag[j]-lag[j-1])**2/9
                         for j in range(1,degree+1))
            +enclose(Q(2,9)*rate**(2*degree+2)))


def probe_poly():
    coefficients = [
        sum(value*Q((-1)**k*comb(n,k),factorial(k))
            for n,value in enumerate(D900,1) if n>=k)
        for k in range(len(D900)+1)]
    return arb_poly([enclose(x) for x in coefficients])


def score_gaps(rate, mesh, origin):
    """Directed noncentral chi-square survival and its uniform second derivative."""
    k=enclose(rate*rate/(1-rate*rate))
    q=B/enclose(1-rate*rate)
    degree=280
    p=(-q).exp()
    central=[p]
    for j in range(1,degree+1):
        p*=q/j
        central.append(central[-1]+p)
    def score(t):
        x=k*t
        p=(-x).exp()
        mass=p
        value=p*central[0]
        for j in range(1,degree+1):
            p*=x/j
            mass+=p
            value+=central[j]*p
        return value+arb(0).union(max(arb(0),(1-mass).upper()))
    scores=[score(t if t<5 else arb(5)) for t in mesh]
    at=scores[origin]
    gaps=[max(arb(0),(at-x if j<origin else x-at).lower()) for j,x in enumerate(scores)]
    return gaps,k*k


def width_grid(divisions):
    pi=arb.pi()
    return [(e, e**2, (pi*e).sin()**2, (pi*e/2).sin()**2)
            for e in (enclose(Q(j,divisions)) for j in range(divisions+1))]


def width_support(upper_linear, extras, points):
    if extras is None:
        return max(arb(0),upper_linear.upper())
    quad, sine, half_sine, error=extras
    return (max((upper_linear*x+quad*x2+sine*s1+half_sine*s2).upper()
                for x,x2,s1,s2 in points)+error).upper()


def pressure_data(rows, step, cap, poly, tail, width_points):
    """Precompute upper endpoints for width prices and Gaussian secant weights."""
    lam,mu=map(enclose, (Q(step["lambda"]),Q(step["mu"])))
    p0=poly(B)
    tag = lambda x: Q(x) if x!="log3" else Q("1.09861228866811")
    splits = list(map(tag, step["cuts"]))
    grid=sorted(set([0,5,cap,*[Q(k,100) for k in range(1,500)],
        *[Q(k,20) for k in range(101,20*cap)],
        *[Q(x) for x in step["cuts"] if x!="log3" and Q(x)<cap], "log3"]),
        key=tag)
    mesh=[B if x=="log3" else enclose(x) for x in grid]
    q=poly.derivative().derivative()
    values=[poly(t) for t in mesh]
    exp=[(-t).exp() for t in mesh]
    shifted=[q(arb_poly([arb(k),arb(1)])) for k in range(cap)]
    origin = grid.index("log3")
    intervals=[]
    frac=8/arb.pi()**2
    mode_split=len(rows)>2
    for j,(a,b) in enumerate(zip(mesh,mesh[1:])):
        assert a<b
        mid=(tag(grid[j])+tag(grid[j+1]))/2
        i=bisect_right(splits,mid)-1
        assert splits[i]<=mid
        sign=1 if j<origin else -1
        assert i+1==len(splits) or tag(grid[j+1])<=splits[i+1]
        extras=None
        if mode_split:
            h1,h2,g0,g1,g2=[w[i] for w in rows]
            bias=3*(g2+tail)/2-sign*h2/2+mu*sign
            quad=3*(g0-g2)/2
            sine=3*(g1-g2)/arb.pi()**2
            half_sine=-sign*frac*(h1-h2)/2
            second=2*abs(quad)+2*arb.pi()**2*abs(sine)+arb.pi()**2*abs(half_sine)/2
            extras=(quad,sine,half_sine,(second/(8*width_points**2)).upper())
        else:
            h,g=rows[0][i],rows[1][i]
            bias=3*(g+tail)/2-sign*h/2+mu*sign
        index=min(cap-1,int(mid))
        curvature=abs(shifted[index](a.union(b)-index)).upper()
        error=(lam*curvature*(b-a)**2/8).upper()
        top_l=(bias-sign*lam*(values[j]-p0)+error).upper()
        top_h=(bias-sign*lam*(values[j+1]-p0)+error).upper()
        weight_h=(exp[j]-exp[j+1]*(1+b-a))/(b-a)
        weight_l=exp[j]-exp[j+1]-weight_h
        assert weight_l>0 and weight_h>0
        intervals.append((top_l,top_h,weight_l,weight_h,extras))
    end=arb(cap)
    y_tail=(-end).exp()
    endix=bisect_right(splits,cap)-1
    hrows,grows=(rows[:2],rows[2:]) if mode_split else (rows[:1],rows[1:])
    tmax=max(x.upper() for row in hrows for x in row[endix:])
    gmax=max(x.upper() for row in grows for x in row[endix:])
    extra=(3*(gmax+tail)/2+tmax/2+abs(mu)+lam*abs(p0))*y_tail
    extra+=lam*y_tail.sqrt()*enclose(sum(q*q for q in D900)).sqrt()
    return mesh, origin, intervals, extra.upper()


def verify(entry):
    global B
    ctx.prec=max(1050, 20*int(entry["degree"]))
    B=arb(3).log()
    low,high,cutoff=(Q(entry[key]) for key in ("low","high","cutoff"))
    assert low == high
    cuts=[B if x=="log3" else enclose(Q(x)) for x in entry["cuts"]]+[None]
    splits=[float(x.mid()) for x in cuts[:-1]]
    assert cuts[0].is_zero() and all(a<b for a,b in zip(cuts[:-2],cuts[1:-1]))
    split="contrast_first" in entry
    if split:
        keys=("contrast_first","contrast_rest","defect_radial","defect_first","defect_rest")
        modes=((1,),(0,2),(0,),(1,),(2,))
        assert all(Q(a)>=Q(b) for a,b in zip(entry[keys[0]],entry[keys[1]],strict=True))
    else:
        keys=("contrast","defect")
        modes=((0,1),(0,1))
    rows=[[enclose(Q(x)) for x in entry[key]] for key in keys]
    assert all(len(row)==len(splits) and min(row)>0 for row in rows)
    tail=check_rows(high,int(entry["degree"]),cuts,rows,modes)
    ctx.prec=160
    B=arb(3).log()
    cuts=[B if x=="log3" else enclose(Q(x)) for x in entry["cuts"]]+[None]
    lam=enclose(Q(entry["lambda"]))
    i=entry["cuts"].index("log3")
    frac=8/arb.pi()**2
    half_weights=[frac*h1+(1-frac)*h2 for h1,h2 in zip(*rows[:2],strict=True)] if split else rows[0]
    base_row=sum(((-a).exp()-(-b).exp())*(h+tail)
                 for a,b,h in zip(cuts[:i],cuts[1:i+1],half_weights[:i],strict=True))/2
    P=probe_poly()
    lag=laguerre_values(B,len(D900))
    reference=sum(enclose(coeff)*(lag[j-1]-lag[j])/3 for j,coeff in enumerate(D900,1))
    budget=lam*(reference-enclose(cutoff))
    constant=arb(1)/6+base_row+budget
    divisions=160
    points=width_grid(divisions) if split else None
    grid,origin,tab,extra=pressure_data(rows,entry,36,P,tail,divisions)
    sections=int(entry["sections"])
    worst=None
    for j in range(sections):
        a,b=low+(high-low)*j/sections,low+(high-low)*(j+1)/sections
        assert a==b
        gaps,curvature=score_gaps(a,grid,origin)
        qsum=extra
        for j,(v_l,v_h,weight_l,weight_h,extras) in enumerate(tab):
            err=(3*curvature*(grid[j+1]-grid[j])**2/8).upper() if grid[j]<5 else arb(0)
            qsum+=weight_l*width_support(v_l-3*gaps[j]+err,extras,points)
            qsum+=weight_h*width_support(v_h-3*gaps[j+1]+err,extras,points)
        result=constant+3*radial_tail_energy(b,120)/2-simplex(a)+qsum
        worst=result.upper() if worst is None else max(worst,result.upper())
        assert result<0,(a,b,result,constant,qsum)
    print("band",str(low),str(high),"cutoff",str(cutoff),
          "upper",worst.str(14),"price tail",extra.str(12),flush=True)

    return low,cutoff,-worst,lam


def check_chord(left,right):
    l,cut_l,d_l,lam_l=left
    u,cut_u,d_u,lam_u=right
    cutoff=max(cut_l,cut_u)
    d_l=(d_l+lam_l*enclose(cutoff-cut_l)).lower()
    d_u=(d_u+lam_u*enclose(cutoff-cut_u)).lower()
    r=enclose(u)
    d=1-r*r
    curvature=(3/(2*arb.pi()**2)*(1/d+r*(-r).acos()/d**(arb(3)/2))).upper()
    c=(curvature*enclose((u-l)**2/2)).upper()
    f=d_u-d_l-c
    assert c>0 and d_l>0 and d_u>0
    if f>=0:
        margin=d_l
    elif f+2*c<=0:
        margin=d_u
    else:
        margin=(d_l-f*f/(4*c)).lower()
    assert margin>0,(l,u,margin)
    print("chord",l,u,"cap",max(cut_l,cut_u),"reserve",margin.str(12),flush=True)

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=INPUT)
    args=parser.parse_args()
    anchors=[verify(record) for record in json.loads(args.input.read_text())]
    for a,b in zip(anchors, anchors[1:]):
        check_chord(a,b)
