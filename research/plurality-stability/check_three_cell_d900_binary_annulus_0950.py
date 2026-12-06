"""Directed signed annular price with the exact antipodal complement modes."""
import argparse
from bisect import bisect_right
from fractions import Fraction as Q
import json
from math import ceil
from pathlib import Path

from flint import arb, arb_poly, ctx

from check_three_cell_d900_binary_annulus import (
    INPUT as LEFT_PRICE, LEFT as LOWER_PRICE, laguerre_polynomial, moments,
    score_curvature, score_function, verify as verify_left_price,
)
from check_three_cell_d900_binary_cap import D900, check_rows, simplex
from check_three_cell_d900_joint_moment_band import FIRST, left_endpoint
from check_three_cell_radial_angular_prices import enclose

INPUT = Path(__file__).with_name("three_cell_d900_binary_annulus_0950.json")
SCALE = 2**42


def integer_upper(value):
    scaled = (value*SCALE).upper()
    integer = ceil(float(scaled))
    while not arb(integer)>scaled:
        integer += 1
    return integer


def grid_rows(mode, divisions):
    """Fourier mass for the contrast, the spectator and its split complement."""
    sines = [
        tuple(enclose(Q(m*j,divisions)).sin_pi()/(m*arb.pi())
              for j in range(divisions+1)) for m in range(1,mode)
    ]
    outputs = []
    for inside in (0,1):
        widths = []
        for j in range(divisions+1):
            # By label exchange it suffices to align v with its price.
            for k in range((divisions-j+1)//2,divisions-j+1):
                l = divisions-j-k
                w = enclose(Q(k+l,divisions))
                v = enclose(Q(k-l,divisions))
                e = enclose(Q(divisions-j if inside else j,divisions))
                h = [v*v/2]
                g = [3*e*e/2]
                for m, sine in enumerate(sines,1):
                    a,b,c = sine[k],(-1)**m*sine[l],sine[j]
                    diff, total = a-b, a+b
                    h.append(diff*diff)
                    g.append(2*c*c+total*total)
                widths.append((divisions-j if inside else j,k-l,w,e,tuple(h),tuple(g)))
        outputs.append(tuple(widths))
    return outputs


def compiled_panel(grid, h, g, tail, divisions):
    """Store directed dyadic width values and a uniform interpolation error."""
    hm,gm = h[-1],g[-1]
    hd,gd = [x-hm for x in h[:-1]],[x-gm for x in g[:-1]]
    hessian = 2*abs(hd[0])+3*abs(gd[0])
    hessian += sum(8*abs(a)+12*abs(b) for a,b in zip(hd[1:],gd[1:],strict=True))
    error = (3*hessian/(8*divisions**2)).upper()
    rows = []
    for eindex,vindex,w,e,hc,gc in grid:
        value = (hm+tail)*w/2+3*(gm+tail)*e/2
        value += sum(a*b+c*d for a,b,c,d in zip(hd,hc,gd,gc,strict=True))
        rows.append((eindex,vindex,integer_upper(value)))
    return rows,error


def verify(entry):
    rate = Q(entry["rate"])
    shell = Q(entry["shell"])
    degree = entry["degree"]
    mode = entry["mode"]
    divisions = entry["divisions"]
    lower = Q(entry["y_min"])
    contrast = Q(entry["v_min"])
    assert rate==Q(".950") and 0<shell<Q(2,3)
    assert 2<=mode<=16 and 40<=degree<=180 and divisions>=32
    ctx.prec = max(1250,20*degree)
    t_a,t_b = ((-enclose(x).log()) for x in (Q(1,3)+shell,shell))
    def point(t):
        return t_a if t=="a" else t_b if t=="b" else enclose(Q(t))
    keys = tuple(entry["cuts"])
    cuts = tuple(map(point,keys))
    cap = 36
    assert keys[0]=="0" and "a" in keys and "b" in keys and cuts[-1]>cap
    assert all(a<b for a,b in zip(cuts[:-1],cuts[1:],strict=True))
    raw = tuple(tuple(enclose(Q(x)) for x in row) for row in entry["rows"])
    assert len(raw)==2*(mode+1)
    assert all(len(row)==len(cuts)-1 and all(x>0 for x in row) for row in raw)
    tail = check_rows(rate,degree,list(cuts[:-1])+[None],raw,tuple((m,) for m in range(mode+1))*2)

    ctx.prec = 200
    d = enclose(1-rate**2)
    k = enclose(rate**2/(1-rate**2))
    n = 120
    radial = moments(t_a,t_b,n)
    S = arb(1)/9+sum(enclose(rate**(2*j))*c*c for j,c in enumerate(radial,1))
    S += enclose(Q(2,9)*rate**(2*n+2))
    # The annular antiderivative helper returns minus the Laguerre moments.
    y_ref = sum(enclose(c)*m for c,m in zip(D900,radial))
    lam,xi,mu,eta = map(lambda value: enclose(Q(value)),entry["prices"])
    assert lam>=0 and xi>=0
    budget = lam*(y_ref-enclose(lower))-xi*enclose(contrast)
    U = score_function(t_a,t_b,d,k,arb(0))
    u0 = U(t_a)
    U = score_function(t_a,t_b,d,k,u0)
    score_dd = score_curvature(t_a,t_b,d,k)
    probe = laguerre_polynomial(D900)
    probe_dd = probe.derivative().derivative()
    polynomials = tuple(probe_dd(arb_poly([arb(j),arb(1)])) for j in range(cap))

    width_grid = grid_rows(mode,divisions)
    step = entry["core_steps"]
    assert step>=50
    key_list = sorted(
        {*map(str,(Q(j,step) for j in range(8*step+1))),
         *map(str,(Q(j,40) for j in range(321,cap*40+1))),
         *(x for x,t in zip(keys,cuts,strict=True) if t<cap)},
        key=lambda x: float(point(x).mid()),
    )
    mesh = tuple(map(point,key_list))
    assert mesh[0].is_zero() and mesh[-1]==cap
    assert all(a<b for a,b in zip(mesh[:-1],mesh[1:],strict=True))
    endpoints = []
    for t in mesh:
        v = probe(t)
        endpoints.append(((-t).exp(),3*U(t)-lam*v+mu,xi*v+eta))
    panels = {}
    integral = arb(0)
    width_error = arb(0)
    for j,(a,b) in enumerate(zip(mesh[:-1],mesh[1:],strict=True)):
        midpoint = (a+b)/2
        panel = bisect_right(cuts,midpoint)-1
        assert (key_list[j]==keys[panel] or cuts[panel]<=a)
        assert (key_list[j+1]==keys[panel+1] or b<=cuts[panel+1])
        inside = int(t_a<midpoint<t_b)
        assert not(a<t_a<b or a<t_b<b)
        if panel not in panels:
            h,g = [row[panel] for row in raw[:mode+1]],[row[panel] for row in raw[mode+1:]]
            panels[panel] = compiled_panel(width_grid[inside],h,g,tail,divisions)
        rows,e_width = panels[panel]
        dl,al,bl = endpoints[j]
        dr,ar,br = endpoints[j+1]
        wr = (dl-dr*(1+b-a))/(b-a)
        wl = dl-dr-wr
        assert wl>0 and wr>0
        index = min(cap-1,int(float(midpoint.mid())))
        err = ((3*score_dd+(lam+xi)*abs(polynomials[index](a.union(b)-index)))*(b-a)**2/8).upper()

        for linear,contrast_linear,mass in ((al,bl,wl),(ar,br,wr)):
            F = integer_upper((1-2*inside)*linear/divisions)
            H = integer_upper(abs(contrast_linear)/divisions)
            maximum = max(F*u+H*v+value for u,v,value in rows)
            integral += mass*(enclose(Q(maximum,SCALE))+err+e_width)
        width_error += (dl-dr)*e_width
    last = bisect_right(cuts,arb(cap))-1
    hf = max(x.upper() for row in raw[:mode+1] for x in row[last:])
    gf = max(x.upper() for row in raw[mode+1:] for x in row[last:])
    small = enclose(-Q(cap)).exp()
    tail_price = small*(3+abs(mu)+abs(eta)+3*(gf+tail)/2+(hf+tail)/2)
    tail_price += small.sqrt()*(lam+xi)*enclose(sum(q*q for q in D900)).sqrt()
    base = arb(1)/6+3*S/2-simplex(rate)
    upper = (base+budget+integral+tail_price).upper()
    print("annulus",rate,"modes",mode,"base",base.str(14),"budget",budget.str(14),
          "pressure",integral.str(14),"width-error",width_error.str(8),"tail",tail_price.str(8),
          "gain upper",upper.str(14),flush=True)
    assert upper < -enclose(Q(entry["margin"]))
    return upper


def chord(entry, left):
    r0,r1 = Q(".920"),Q(".950")
    assert Q(left["rate"])==r0 and Q(entry["rate"])==r1
    lower,contrast = Q(entry["y_min"]),Q(entry["v_min"])
    assert Q(left["y1min"])==lower and Q(left["contrast_min"])==contrast
    assert all(-vertex[2]>=lower and vertex[0]-vertex[1]>=contrast for vertex in FIRST)
    a,b,c = Q(".312"),Q(".316"),Q(".879")
    assert a*a<1-r1*r1 and b*b<2*(1-r1) and c*c<1-r1*r1/4
    curvature = 3/(2*Q("3.14")**2)*(1/(a*a)+r1*(Q("22/7")-b)/a**3+r1*Q("11/7")/(8*c**3))
    assert curvature<16
    reserve = min(Q(left["margin"]),Q(entry["margin"]))-16*(r1-r0)**2/8
    assert reserve>=Q(".00095")
    print("Triangle on [.920,.950], deficit >",reserve,flush=True)
    relaxed = reserve-Q(".0008")
    assert relaxed>=Q(".00015")
    print("Intersection of the relaxed halfspaces, deficit >",relaxed,flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full-left",action="store_true")
    args = parser.parse_args()
    entry = json.loads(INPUT.read_text())
    left = json.loads(LEFT_PRICE.read_text())
    verify(entry)
    chord(entry,left)
    if args.full_left:
        verify_left_price(left)
        left_endpoint(LOWER_PRICE,True)


if __name__=="__main__":
    main()
