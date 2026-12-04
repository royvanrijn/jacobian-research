"""Directed continuous two-forward-line contrast bounds on two exact mass boxes."""
import argparse
import json
from fractions import Fraction
from pathlib import Path
from flint import arb, ctx


def A(x):
    v=Fraction(x)
    return arb(v.numerator)/v.denominator


def max_upper(*x):
    return max(a.upper() for a in x)


def min_lower(*x):
    return min(a.lower() for a in x)


def upper_positive(x):
    return max(arb(0),x.upper())


def cost_upper(lo,hi,u1,u2):
    def at(x):
        return upper_positive(x-u1)+upper_positive(x-u2)-x
    return max_upper(at(lo),at(hi))


def cosine_bounds(lo,hi):
    # Angle endpoints are rational multiples of pi/6.
    values=[(A(t)*arb.pi()/6).cos() for t in (lo,hi)]
    for k in range(-2,3):
        if lo<=6*k<=hi:
            values.append(arb(1 if k%2==0 else -1))
    return min_lower(*values),max_upper(*values)


def kernel_bounds(r,obs,d,a,b,coslo,coshi):
    # At fixed s and angle the log Mehler factor is concave in radius.
    k=r*obs/d
    q=r*r/(2*d)
    def exponent(x,c):
        return k*x*c-q*(x*x+obs*obs)
    lower= min_lower(exponent(a,coslo),exponent(b,coslo))
    vertex=obs*coshi/r
    if vertex<a:
        upper=exponent(a,coshi).upper()
    elif vertex>b:
        upper=exponent(b,coshi).upper()
    else:
        upper=(k*k*coshi*coshi/(4*q)-q*obs*obs).upper()
    return (lower.exp()/d).lower(),(upper.exp()/d).upper()


def tail_bound(r,obs,d,cut):
    assert cut>r*obs
    # In two dimensions the standard Gaussian radial tail is exact.
    dist=cut-r*obs
    return (-dist*dist/(2*d)).exp()


def check_real_fixture(item, r0, mm, md):
    # Existence/uniqueness of the outer endpoint follows from strictly
    # decreasing tail of the radial first-moment density.
    inner, out_start, blo, bhi=map(A,item["radial_support"])
    def tail(x):
        return x*(-x*x/2).exp()+(arb.pi()/2).sqrt()*(x/arb(2).sqrt()).erfc()
    target=tail(out_start)-tail(inner)+tail(r0)
    assert tail(bhi)<target<tail(blo)
    w0=2*(-inner*inner/2).exp()-1
    # The actual outer endpoint lies in this exact decimal bracket.
    end=arb("3.50821 +/- 0.00001")
    assert item["radial_support"]==["0.48","1.98","3.50820","3.50822"]
    w1=((-out_start*out_start/2).exp()-(-end*end/2).exp())/(A("0.5")-arb(-72).exp())
    for panel in range(24):
        ring,sector=divmod(panel,12)
        reference=sector//4
        shift=2 if ring==0 else -2
        assigned=((sector-shift)%12)//4
        w=w0 if ring==0 else w1
        for label in range(3):
            mass=(1-w)*int(label==reference)+w*int(label==assigned)
            assert abs(A(Fraction(mm[panel][label],md))-mass)<A("0.00001")


def verify(path, nangle=48, nrad=(200,440), bank_output=None):
    ctx.prec=100
    item=json.loads(path.read_text())
    ray=item["ray"]
    assert item["r"]=="0.905"
    if item.get("conditioned_row")==37:
        assert ray==1 and item["observations"]==["0.25","1.75"]
        eta=A("0.021")
    else:
        assert item["fixture"]=="opposite_balanced_radial_rotations"
        assert ray==0 and item["observations"]==["1.94","0.44"]
        eta=A("0.023")
    r=A(item["r"])
    s,t=map(A,item["observations"])
    d=1-r*r
    mm=item["conditional_mass_numerators"]
    md=item["conditional_mass_denominator"]
    td=item["threshold_denominator"]
    th=item["threshold_numerators"]
    assert md>0 and td>0 and len(mm)==len(th)==24
    assert all(len(q)==3 and min(q)>=0 and sum(q)==md for q in mm)
    assert all(len(v)==2 and v[0]>=v[1] for v in th)
    cut=arb(4)
    r0=(2*arb(2).log()).sqrt()
    R12=arb(12)
    if ray==0:
        check_real_fixture(item,r0,mm,md)
    radial=[]
    for a,b,n in zip([arb(0),r0],[r0,cut],nrad,strict=True):
        endpoints=[a+(b-a)*i/n for i in range(n+1)]
        radial.append([(l,h,(-l*l/2).exp()-(-h*h/2).exp())
                       for l,h in zip(endpoints[:-1],endpoints[1:],strict=True)])
    absolute_box=A("0.005")
    upper=arb(0)
    sensitivity=arb(0)
    center_linear=arb(0)
    coefficients=[arb(0)]*72
    for panel in range(24):
        ring,sector=divmod(panel,12)
        u1,u2=[A(Fraction(v,td)) for v in th[panel]]
        ca,cb=(arb(0),r0) if ring==0 else (r0,R12)
        mass=((-ca*ca/2).exp()-(-cb*cb/2).exp())/12
        coef1=A(Fraction(mm[panel][(ray-1)%3],md))
        coef2=A(Fraction(mm[panel][ray],md))
        upper+=mass*(u1*coef1+u2*(1-coef2))
        sensitivity+=mass*(abs(u1)+abs(u2))
        center_linear+=mass*(u1*coef1-u2*coef2)
        coefficients[3*panel+(ray-1)%3]=mass*u1
        coefficients[3*panel+ray]=-mass*u2
        for j in range(nangle):
            alpha=Fraction(sector-4*ray)+Fraction(j,nangle)
            omega=alpha+Fraction(1,nangle)
            clo,chi=cosine_bounds(alpha,omega)
            for a,b,rmass in radial[ring]:
                alo,ahi=kernel_bounds(r,s,d,a,b,clo,chi)
                blo,bhi=kernel_bounds(r,t,d,a,b,clo,chi)
                low,high=(alo-bhi).lower(),(ahi-blo).upper()
                f=cost_upper(low,high,u1,u2)
                upper+=rmass*f/(12*nangle)
        if ring==1:
            outer_mass=((-cut*cut/2).exp()-(-R12*R12/2).exp())/12
            upper+=outer_mass*cost_upper(arb(0),arb(0),u1,u2)
    # The dual pointwise function is 1-Lipschitz. Outside B4 charge
    # the full absolute kernel difference, including the actual B12 tail.
    upper+=tail_bound(r,s,d,cut)+tail_bound(r,t,d,cut)
    extended=upper+sensitivity*absolute_box
    # Rate transport is on the physical full Gaussian law at each fixed
    # observation, before applying conditional expectation or taking boxes.
    b=A("0.91")
    db=1-b*b
    rate_bound=(s+t)*(2/arb.pi()).sqrt()/db.sqrt()+8*b/(db*arb(1).exp())
    transported=extended+A("0.005")*rate_bound
    print("B12 source with tail:",upper)
    print("Closed normalized row box:",extended)
    print("Whole [0.90,0.91]:",transported)
    assert transported < -A("0.05")
    if ray==1:
        assert transported < -A("0.0751")
    else:
        assert transported < -A("0.0825")
    # Occupancy within eta certifies each contrast is within k*eta of
    # its common price; the price cancels between the two sample points.
    k=b/db.sqrt()*(2/arb.pi()).sqrt()
    assert 2*k*eta < -transported
    if bank_output is not None:
        free_constant=upper-center_linear+A('0.005')*rate_bound+2*k*eta
        denominator=10**12
        row=[int((z*denominator).upper().ceil().unique_fmpz())
             for z in [free_constant,*coefficients]]
        assert all(z<A(Fraction(v,denominator)) or z==A(Fraction(v,denominator))
                   for z,v in zip([free_constant,*coefficients],row,strict=True))
        if 'conditioned_row' in item:
            rows=[]
            for kturn in range(3):
                for reflected in (False,True):
                    def image(slot):
                        C,i=divmod(slot,3)
                        ring,sector=divmod(C,12)
                        if reflected:
                            sector,i=(3-sector)%12,(-i)%3
                        return 3*(12*ring+(sector+4*kturn)%12)+(i+kturn)%3
                    permuted=[row[0]]+[0]*72
                    for j in range(72):
                        permuted[1+image(j)]=row[1+j]
                    rows.append({'target_index':image(item['conditioned_row']),'coefficients':permuted})
        else:
            rows=[{'target_index':None,'coefficients':row}]
        bank={'annuli':2,'sectors':12,'panels':24,'denominator':denominator,'rows':rows}
        bank_output.write_text(json.dumps(bank,indent=2)+'\n')


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument('witness',type=Path)
    p.add_argument('--angles',type=int,default=48)
    p.add_argument('--radial',type=int,nargs=2,default=(200,440))
    p.add_argument('--bank-output',type=Path)
    args=p.parse_args()
    verify(args.witness,args.angles,args.radial,args.bank_output)
