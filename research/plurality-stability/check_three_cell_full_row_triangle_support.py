"""Directed simplex-triangle support for the modal full-row comparison."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import lzma
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from unittest.mock import patch

from flint import arb, arb_poly
import numpy as np
import check_three_cell_full_row_tilts as base

TILTS = base.TILTS
GROUPS = 8
PANELS = 1024


def triangle_maximum(a, b, phase, radius):
    """Directed support for q|z|²+b*v·z in one fixed fundamental orientation."""
    cosine,sine,normal=phase
    vertex=a*radius**2+b*radius*cosine
    if not a<0:
        return vertex.upper()
    if not (b*normal > -a*radius):
        return (-b*b/(4*a)).upper()
    h=arb(3).sqrt()*radius/2
    if b*sine > -2*a*h:
        return vertex.upper()
    return (a*radius**2/4+b*radius*normal/2-b*b*sine*sine/(4*a)).upper()


def float_triangle(a, b, angle):
    radius=np.sqrt(2/3)
    c=np.cos(angle)
    normal=np.cos(np.pi/3-angle)
    sine=np.sin(np.pi/3-angle)
    vertex=a*radius**2+b*radius*c
    interior=b*normal<=-a*radius
    hit_vertex=b*sine>-np.sqrt(3)*a*radius
    bcase=np.divide(b*b,4*a,out=np.zeros_like(b),where=a<0)
    edge=a*radius**2/4+b*radius*normal/2-bcase*sine*sine
    return np.where((a>=0)|(~interior&hit_vertex),vertex,np.where(interior,-bcase,edge))


def propose_grouped_prices(row, coefficients, center, norm, kappa, amplitudes, slope, order, default):
    from scipy.optimize import minimize

    x=np.arange(1,3601,dtype=float)*.002
    shape=np.polynomial.polynomial.polyval(x,[float(c.mid()) for c in coefficients])
    den=np.polynomial.polynomial.polyval(x,[float(c.mid()) for c in row])
    cb,nb,kb=float(center.mid()),float(norm.mid()),float(kappa.mid())
    balance=2*x*np.exp(-(1-kb)*x*x)
    feature=balance*(np.exp(-kb*x*x)*shape-cb)/np.sqrt(nb)
    j=x*x*den*np.exp(-x*x)/2
    r=np.sqrt(2/3)
    residual=1+float(slope)**2
    tilt=2*x**(order+1)*np.exp(-x*x)/float(base.normalization(order).mid())
    out=[]
    for group,amplitude in enumerate(amplitudes):
        ap=float(amplitude)
        angles=np.pi/(3*len(amplitudes))*np.array([group,len(amplitudes)-group-1])
        def cost(price):
            lam,sig,xi=price
            a=tilt-lam*j
            b=ap*(2*sig*feature+xi*balance)
            support=np.where(b>=0,float_triangle(a,np.maximum(0,b),angles[0]),
                                    float_triangle(a,np.maximum(0,-b),angles[1]))
            return max(0,lam*residual-2*sig)*ap**2+.002*np.sum(support)
        start=np.array(list(map(float,default)),dtype=float)
        best=minimize(cost,start,bounds=[(0,None),(0,None),(None,None)],method="SLSQP",
                      constraints=[dict(type="ineq",fun=lambda p:residual*p[0]-2*p[1])],
                      options={"maxiter":36,"ftol":2e-8})
        price=best.x if best.fun<=cost(start) else start
        lam,sig,xi=[Fraction(round(float(v)*2**18),2**18) for v in price]
        out.append((max(Fraction(),lam),max(Fraction(),sig),xi))
    return out


def priced_triangle_bounds(row, coefficients, center, norm, kappa, radius, amplitude, slope,
                           ampl_by_direction,declared_prices=None):
    if len(ampl_by_direction) % GROUPS:
        raise ValueError("The fine direction bins must tile")
    per=len(ampl_by_direction)//GROUPS
    amplitudes=[max(ampl_by_direction[i*per:(i+1)*per]) for i in range(GROUPS)]
    if declared_prices is None:
        full=base.propose_prices(row,coefficients,center,norm,kappa,amplitude,slope)
    profits={}
    axis=arb_poly([arb(0),arb(1)])
    P,Q=arb_poly(coefficients),arb_poly(row)
    width=radius/PANELS
    root_norm=norm.sqrt()
    intervals=[(i*width).union((i+1)*width).nonnegative_part() for i in range(PANELS)]
    endpoints=[i*width for i in range(PANELS+1)]
    tail_scale=1-kappa
    vertex=(arb(2)/3).sqrt()
    ub=vertex.upper()
    scaling=1/(30*kappa.sqrt().upper())
    row_mass=(tail_scale*radius**2).gamma_upper(arb(1)/2)*scaling/tail_scale.sqrt()
    balance_mass=(-tail_scale*radius**2).exp()/tail_scale
    def gaussian_pair(poly, exp):
        derivative=poly.derivative()
        d2=derivative.derivative()-4*exp*axis*derivative+(4*exp**2*axis**2-2*exp)*poly
        def value(x):
            return poly(x)*(-exp*x**2).exp()
        errors=[abs(d2(x)*(-exp*x**2).exp()).upper()*width**2/8 for x in intervals]
        return [value(x) for x in endpoints],errors
    J,JE=gaussian_pair(axis**2*Q*(arb(1)/2),arb(1))
    U,UE=gaussian_pair(2*axis*P*(1/root_norm),arb(1))
    B,BE=gaussian_pair(2*axis,tail_scale)

    retained={}
    for order in TILTS:
        if declared_prices is None:
            circumball_prices=full[order]
            selected=propose_grouped_prices(row,coefficients,center,norm,kappa,amplitudes,
                                            slope,order,circumball_prices)
        else:
            record=declared_prices[str(order)]
            circumball_prices=tuple(map(Fraction,record["circumball"]))
            selected=[tuple(map(Fraction,group)) for group in record["triangle"]]
        baseline=base.one_tilt_bound(axis,Q,P,center,norm,kappa,radius,amplitude,slope,
                                     order,circumball_prices)
        T,TE=gaussian_pair(2*axis**(order+1)*(1/base.normalization(order)),arb(1))
        tilt_mass=(radius**2).gamma_upper(arb(order+2)/2,1)
        vals=[]
        for i,(A,prices) in enumerate(zip(amplitudes,selected,strict=True)):
            if len(prices)!=3 or prices[0]<0 or prices[1]<0:
                raise ValueError("Invalid modal norm or projection prices")
            lam,sig,xi=map(base.enclose,prices)
            A=base.enclose(A)
            b0=2*sig*A
            b1=A*(xi-2*sig*center/root_norm)
            z0=max(arb(0),((lam*(1+slope**2)-2*sig)*A*A).upper())
            angles=[arb.pi()*j/(3*GROUPS) for j in (i,GROUPS-i-1)]
            phases=[(theta.cos(),(arb.pi()/3-theta).sin(),(arb.pi()/3-theta).cos()) for theta in angles]
            supports=[]
            for tilt,weight,feature,bal in zip(T,J,U,B,strict=True):
                a=(tilt-lam*weight).upper()
                term=b0*feature+b1*bal
                linear=(max(arb(0),term.upper()),max(arb(0),(-term).upper()))
                test=[triangle_maximum(a,b,phase,vertex)
                      for b,phase in zip(linear,phases,strict=True)]
                supports.append(max(arb(0),*test))
            cap=z0+width*((supports[0]+supports[-1])/2+sum(supports[1:-1],arb(0)))
            cap+=width*((sum(TE,arb(0))+lam*sum(JE,arb(0)))*ub**2+
                        (abs(b0)*sum(UE,arb(0))+abs(b1)*sum(BE,arb(0)))*ub)
            cap+=ub**2*tilt_mass+A*ub*(2*sig*row_mass.sqrt()+abs(xi)*balance_mass)
            vals.append(cap.upper())
        profits[order]=min(baseline,max(vals))
        retained[str(order)]=dict(
            circumball=list(map(str,circumball_prices)),
            triangle=[list(map(str,g)) for g in selected])
    return profits,retained


def initialise(original, band, priced_bounds):
    stage=base.rescale(base.full_stage,"<exact triangle modal bins>",{
        "left,right=Q(0),Q(2,5)":"left,right=Q(0),Q(2,5)\n        right=Q(1,2)",
        "    max_amplitude=Q(0)":"    max_amplitude=Q(0)\n    amplitudes=[]",
        "        max_amplitude=max(max_amplitude,right)":"        max_amplitude=max(max_amplitude,right)\n        amplitudes.append(right)",
        "priced_bounds(row,coefficients,center,norm,kappa,radius,max_amplitude,h)":
            "priced_bounds(row,coefficients,center,norm,kappa,radius,max_amplitude,h,amplitudes)",
    })
    with patch.object(base,"full_stage",stage):
        original(band,priced_bounds)



def certify_slab(left, right, declared_stages=None):
    original=base.initialise
    stage=0

    def priced_bounds(*args):
        nonlocal stage
        if declared_stages is not None and stage>=len(declared_stages):
            raise ValueError("Insufficient replay price records")
        prices=None if declared_stages is None else declared_stages[stage]["prices"]
        bounds=priced_triangle_bounds(*args,declared_prices=prices)
        stage+=1
        return bounds

    with patch.object(base,"initialise",lambda b,_: initialise(original,b,priced_bounds)):
        result=base.certify_slab(left,right)
    if declared_stages is not None and stage!=len(declared_stages):
        raise ValueError("Unexpected extra replay price records")
    return result


def pins():
    paths=(Path(__file__),Path(base.__file__))
    return base.pins() | {path.name: sha256(path.read_bytes()).hexdigest() for path in paths}


def replay_slab(slab):
    checked=certify_slab(*map(Fraction,slab["rho"]),slab["stages"])
    if checked!=slab:
        raise ValueError("Replayed full-row slab differs from the receipt")
    return checked["rho"],checked["total_upper"]


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--certify",nargs=2,type=Fraction,metavar=("LOWER","UPPER"))
    parser.add_argument("--output",type=Path)
    parser.add_argument("--verify",type=Path)
    parser.add_argument("--workers",type=int,default=1)
    args=parser.parse_args()
    if args.certify and not args.verify and args.output:
        slab=certify_slab(*args.certify)
        record=dict(source_sha256=pins(),slabs=[slab])
        args.output.write_bytes(lzma.compress(json.dumps(record,indent=2).encode()))
        print(slab["rho"],slab["total_upper"])
    elif args.verify and not args.certify and not args.output:
        record=json.loads(lzma.decompress(args.verify.read_bytes()))
        if record["source_sha256"]!=pins() or not record["slabs"]:
            raise ValueError("Replay input hashes or slabs mismatch")
        with ProcessPoolExecutor(max_workers=args.workers) as executor:
            for rho,total in executor.map(replay_slab,record["slabs"]):
                print(rho,total)
    else:
        parser.error("Choose either --certify LOWER UPPER --output PATH or --verify PATH")


if __name__=="__main__":
    main()
