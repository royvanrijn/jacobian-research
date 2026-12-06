"""Directed joint AP7 spread comparison throughout [.892,.970]."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
import json
import lzma
from math import ceil, factorial
from pathlib import Path

from flint import arb,arb_poly,ctx
from check_three_cell_d900_binary_cap import probe_poly,simplex
from check_three_cell_moderate_radial_moment_tube import integrate_poly
from check_three_cell_radial_minimum_pressure import (INPUT,load_price,radial_coefficients,
    phase_probe,halfspace_upper)
from check_three_cell_radial_angular_prices import enclose,moments

HEAD=620
EXTENT=5
FLOOR=Q(".0003")
RATES=tuple(map(Q,(".892",".900",".910",".920",".930",".940")))+tuple(
    Q(".950")+Q(".020")*j/16 for j in range(17))
SLABS=tuple(zip(RATES[:-1],RATES[1:],strict=True))
THRESHOLD=Q(".306")
PRICE=Path(__file__).with_name("three_cell_ap7_spread_pressure.json")
TILTED_PRICE=Path(__file__).with_name("three_cell_ap7_tilted_pressure.json")


def model():
    data=json.loads(INPUT.read_text())
    rows=[load_price(next(x for x in data if x["sign"]==sign))for sign in (1,-1)]
    assert rows[0][-1]==rows[1][-1]
    return rows,rows[0][-1]


def verify_excess_monotonicity():
    # The bound compares 3H'(r) and S_T'(r) after positive common factors cancel.
    a2=enclose(Q(".4307")**2)
    assert (1-(a2/2).sqrt().erf())/2 > arb(1)/3
    for lo,hi in SLABS:
        rlo,rhi=map(enclose,(lo,hi))
        assert (arb.pi()*(-a2/(1+rhi)).exp() <
                (-rlo).acos()+(rhi/2).acos()*((1-rhi*rhi)/(1-rhi*rhi/4)).sqrt()/2)


def evaluate_support(phi,norm,rate,scale,shift,parts,response):
    rows,knots=model()
    ends,means=radial_coefficients(rate,knots,HEAD)
    b=[row[3]*means for row in rows]
    caps=tuple(s*row[1]for s,row in zip(scale,rows,strict=True))
    k=rate**2/(1-rate**2)
    x_max=k*EXTENT**2
    assert x_max<HEAD-1
    tail=(-x_max).exp()*x_max**(HEAD-1)/factorial(HEAD-1)/(1-x_max/HEAD)
    length=len(knots)
    dif=sum(s*max((w[a,n+1]-w[a,n]).abs_upper()
              for a in range(length)for n in range(HEAD))for s,w in zip(scale,b,strict=True))
    dif2=sum(s*max((w[a,n+2]-2*w[a,n+1]+w[a,n]).abs_upper()
              for a in range(length)for n in range(HEAD-1))for s,w in zip(scale,b,strict=True))
    cap_sum=sum(caps)
    phi2=phi.derivative().derivative()
    polynomials={}

    def residual(x,coef,alpha):
        p=(-k*x*x).exp()
        a,b=((1-alpha)*c[0]+alpha*d[0]for c,d in coef)
        val1,val2=p*a,p*b
        for n in range(1,HEAD+1):
            p*=k*x*x/n
            a,b=((1-alpha)*c[n]+alpha*d[n]for c,d in coef)
            val1+=p*a
            val2+=p*b
        z=phi(x)
        p0=response[0]*z-shift[0]-val1
        p1=-response[1]*z-shift[1]-val2
        return p0.max(p1).max(arb(0))-(p0+p1)/3+2*cap_sum*tail/3

    total=arb(0)
    for i,(l,r) in enumerate(zip(ends[:-1],ends[1:],strict=True)):
        count=max(1,ceil(float((r-l).upper())*parts))
        co=tuple(tuple(tuple(w[j,n]*s for n in range(HEAD+1))for j in (i,i+1))
                 for w,s in zip(b,scale,strict=True))
        cross=sum(max((v[n+1]-v[n]-u[n+1]+u[n]).abs_upper() for n in range(HEAD)) for u,v in co)
        h0=residual(l,co,arb(0))
        for j in range(count):
            lo=l+(r-l)*j/count
            hi=l+(r-l)*(j+1)/count
            h1=residual(hi,co,arb(j+1)/count)
            width=hi-lo
            mom=moments(arb(1),lo,hi,2)
            blend=(mom[2]-lo*mom[1])/width
            midpoint=(lo+hi)/2
            q=int(float(midpoint)*4)
            center=arb(2*q+1)/8
            if q not in polynomials:
                polynomials[q]=phi2(arb_poly([center,1]))
            derivative=sum(response)*polynomials[q](lo.union(hi)-center).abs_upper()
            derivative+=2*k*(dif+2*cap_sum*tail)
            derivative+=4*k*k*hi*hi*(dif2+4*cap_sum*tail)
            derivative+=4*k*hi*(cross+4*cap_sum*tail)/(r-l)
            total+=(mom[1]-blend)*h0+blend*h1+mom[1]*derivative*width*width/12
            h0=h1
    tail_mass=arb(-EXTENT*EXTENT).exp()
    total+=arb(2)/3*(sum(response)*norm*tail_mass.sqrt()
                     +(sum(x.abs_upper()for x in shift)+cap_sum)*tail_mass)
    return total,caps


def verify_slab(packet):
    l,u,coeff,parts,response,target,threshold=packet
    ctx.prec=640
    phi,norm=phase_probe()
    scale=tuple(map(enclose,coeff[:2]))
    shift=tuple(map(enclose,coeff[2:]))
    assert min(scale)>=0
    assert min(response)>=0
    support,caps=evaluate_support(phi,norm,enclose(u),scale,shift,parts,tuple(map(enclose,response)))
    excess=caps[0].max(caps[1])
    lb=arb(1)/3-halfspace_upper(l)
    e=1-simplex(l)+enclose(FLOOR)
    gain=support+excess*e-(3*excess-sum(caps))*lb
    assert gain<enclose(target)<enclose(threshold),(l,u,gain.upper().str(22))
    return l,u,float(support.upper()),float(gain.upper())



def verify_attainment():
    ctx.prec=640
    phi,_=phase_probe()
    d900=probe_poly()(arb_poly([arb(0),arb(0),arb(1)]))
    edges=(arb(0),enclose(Q(3,2)).log().sqrt(),arb(3).log().sqrt(),None)

    def coordinates(poly):
        mean=integrate_poly(poly,arb(0),None,arb(1))/3
        return tuple(enclose(Q(15,16))*(integrate_poly(poly,a,b,arb(1))-mean)
                     for a,b in zip(edges[:-1],edges[1:],strict=True))

    beta=coordinates(phi)
    spread=max(beta)-min(beta)
    d900_head=coordinates(d900)
    x,y=max(d900_head),-min(d900_head)
    contrast=2*x-y
    assert max(beta)<enclose(Q(".20")) and min(beta)>enclose(Q("-.1195"))
    assert spread>enclose(Q(".30804"))>enclose(THRESHOLD)
    assert enclose(Q(".28818"))<x<enclose(Q(".28819"))
    assert enclose(Q(".19881"))<y<enclose(Q(".19882"))
    assert enclose(Q(".37754"))<contrast<enclose(Q(".37755"))
    print("Attained AP7 head",[float(w.mid()) for w in beta],
          "spread lower",float(spread.lower()),"D900 x,y,v",
          [float(w.mid()) for w in (x,y,contrast)],flush=True)



def verify_tilted_attainment(law):
    ctx.prec=700
    phi,_=phase_probe()
    d900=probe_poly()(arb_poly([arb(0),arb(0),arb(1)]))
    disk=enclose(Q(3,2)).log().sqrt()
    disk_probe=integrate_poly(phi,arb(0),disk,arb(1))-integrate_poly(phi,arb(0),None,arb(1))/3
    beta=enclose(Q(9,10))*disk_probe
    disk_y=enclose(Q(9,20))*integrate_poly(d900,arb(0),disk,arb(1))
    assert enclose(Q(".18798"))<beta<enclose(Q(".20"))
    assert 3*beta/2<enclose(THRESHOLD) and beta<enclose(Q(".211"))
    assert enclose(Q(".13832"))<disk_y<enclose(Q(".13834"))
    print("Attained positive-tier disk AP7",float(beta.lower()),
          "D900 y",float(disk_y.upper()),flush=True)

    n=law["survival_panels"]
    pairs=tuple((Q(k,n),tuple(map(Q,row)))for k,row in law["rows"])
    assert all(w>0 and len(p)==3 and min(p)>=0 and sum(p)==1 for w,p in pairs)
    assert sum(w for w,_ in pairs)==1
    assert all(sum(w*p[j]for w,p in pairs)==Q(1,3)for j in range(3))
    edges=[Q(0)]
    for w,_ in pairs:
        edges.append(edges[-1]+w)
    cuts=tuple(None if a==0 else (-enclose(a).log()).sqrt()for a in edges)

    def coordinates(poly):
        rows=tuple(integrate_poly(poly,l,u,arb(1))for u,l in zip(cuts[:-1],cuts[1:],strict=True))
        return tuple(sum(v*enclose(p[j]-Q(1,3))for v,(_,p) in zip(rows,pairs,strict=True))
                     for j in range(3))

    moments=coordinates(phi)
    tilt=max(moments)/2-min(moments)
    spread=max(moments)-min(moments)
    ordered=coordinates(d900)
    x,y=max(ordered),-min(ordered)
    mixing=1-sum(w*sum(v*v for v in p)for w,p in pairs)
    assert max(moments)<enclose(Q(".1865")) and spread<enclose(THRESHOLD)
    assert tilt>enclose(Q(".21297"))>enclose(Q(".211"))
    assert mixing>Q(".1277")>Q(".1218")
    assert y<enclose(Q(".21035"))
    with lzma.open(PRICE.with_name("three_cell_d900_binary_annulus_wider_band.json.xz"),"rt")as source:
        anchor=next(r for r in json.load(source)if Q(r["rate"])==Q(".97"))
    lam,xi=tuple(map(Q,anchor["prices"][:2]))
    assert lam>=xi>=0
    shift=enclose(lam)*(y-enclose(Q(anchor["y_min"])))+enclose(xi)*(2*x-y-enclose(Q(anchor["v_min"])))
    assert shift<enclose(Q("-.00354"))<enclose(Q("-.0032"))
    print("Attained negative tier AP7 head",[float(v.mid()) for v in moments],
          "tilt lower",float(tilt.lower()),"mixing",float(mixing),
          "maximal annular shift upper",float(shift.upper()),flush=True)


def verify_tilted_lower_band(parts,workers):
    data=json.loads(TILTED_PRICE.read_text())
    verify_tilted_attainment(data["attained_negative"])
    packets=[]
    specifications=(("positive",(1,0),Q(".185506"),Q(".1865")),
                    ("negative",(Q(1,2),1),Q(".210760"),Q(".211")))
    for name,response,target,threshold in specifications:
        for (lo,hi,coeff),(l,u) in zip(data[name],SLABS[:3],strict=True):
            assert (Q(lo),Q(hi))==(l,u) and len(coeff)==4
            packets.append((l,u,tuple(map(Q,coeff)),parts,response,target,threshold))
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for i,r in enumerate(pool.map(verify_slab,packets)):
            print("lower tilt",i,r,flush=True)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parts",type=int,default=540)
    parser.add_argument("--workers",type=int,default=6)
    parser.add_argument("--tilted-lower-band",action="store_true")
    args=parser.parse_args()
    ctx.prec=320
    verify_excess_monotonicity()
    if args.tilted_lower_band:
        verify_tilted_lower_band(args.parts,args.workers)
        return
    verify_attainment()
    data=json.loads(PRICE.read_text())
    packets=[]
    for (lo,hi,coeff),(l,u) in zip(data,SLABS,strict=True):
        assert (Q(lo),Q(hi))==(l,u)
        assert len(coeff)==4
        packets.append((l,u,tuple(map(Q,coeff)),args.parts,(1,1),Q(".305588"),THRESHOLD))
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for i,r in enumerate(pool.map(verify_slab,packets)):
            print("slab",i,r,flush=True)

if __name__=="__main__":
    main()
