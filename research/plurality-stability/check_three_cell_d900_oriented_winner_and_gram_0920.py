
"""Directed oriented winner and joint Gram bounds on the .920 low ray."""

from fractions import Fraction as Q
from math import comb
from flint import arb, acb, ctx
from check_three_cell_d900_transport_winner_tube_0920 import real
from check_three_cell_radial_purity_extension import simplex
from check_three_cell_d900_joint_moment_0920 import directions
from check_three_cell_d900_cyclic_frequency_obstruction_0920 import (
    reference,pieces,angular,weighted_exp,integrals,derivative,
)

def tangent_probe_at_reference(parts,kappa):
    zero=arb(0)
    total=zero
    power=real(Q(3,2))
    pi=arb.pi()
    for a,b,_,_,intercept,slope in parts:
        for i in range(8):
            lo=a+(b-a)*i/8
            hi=a+(b-a)*(i+1)/8
            mid=(lo+hi)/2
            raw=[]
            for j in range(9):
                def positive(alpha):
                    f=lambda y:arb(0) if y==0 else(-alpha*real(y).log()).gamma_upper(power)
                    return (f(hi)-f(lo))/alpha**power
                raw.append(positive(real(j+1))-positive(real(j+1)+kappa))
            moments=[sum(comb(n,k)*real(-mid)**(n-k)*raw[k]for k in range(n+1))for n in range(9)]
            total+=weighted_exp(lo,hi,mid,moments,pi*real(intercept[0]),pi*real(slope[0])).imag/pi
    return total


def contrast_angular_mass(parts):
    # First angular mass of (1/2)f_1 + f_2 in the reference.
    pi=arb.pi()
    total=arb(0)
    coeff=[Q(-1,2),Q(-1,2),Q(1)]
    for lo,hi,_,_,intercept,slope in parts:
        a=(intercept[2]-intercept[0])/3
        b=(slope[2]-slope[0])/3
        ca=[a,a+intercept[0],a+intercept[0]+intercept[1]]
        cb=[b,b+slope[0],b+slope[0]+slope[1]]
        for i in range(3):
            for j in range(3):
                x=2*pi*real(ca[i]-ca[j])
                y=2*pi*real(cb[i]-cb[j])
                if y.is_zero():
                    z=real(hi-lo)*x.cos()
                else:
                    z=((x+y*real(hi)).sin()-(x+y*real(lo)).sin())/y
                total+=real(coeff[i]*coeff[j])*z
    return total/(2*pi*pi)


def gram_slope(parts, knots, H, U, C):
    A=H[1,Q(1,2)]
    W1=2*sum(abs(v)**2 for v in A)
    W2=sum(abs(v)**2 for v in H[2,Q(1)])
    Q1=contrast_angular_mass(parts)-2*abs(A[0]/2+A[1])**2
    I=C[Q(1,2)][0]
    I1=2*I-C[Q(3,2)][0]
    I2=4*I-4*C[Q(3,2)][0]+C[Q(5,2)][0]
    mu=I1/I
    cap=(abs(mu*A[0])+((I**2-abs(A[0])**2)*(I2/I-mu**2)).sqrt())**2
    caps=list(map(real,map(Q,(".265",".0076",".060",".036",".017",".0085",".016"))))
    actual=[W1,W2,U[1],U[2],U[3],Q1,cap]
    assert all(v<u for v,u in zip(actual,caps,strict=True)),actual
    # Degree 24 radial head. Degree zero is treated exactly by balance.
    panels=[integrals(knots,12,k)for k in (0,1)]
    radial=[]
    for j in range(12):
        rr=[
            sum(a*real(intercept[i])+b*real(slope[i])
                for a,b,(_,_,_,_,intercept,slope) in zip(panels[0][j],panels[1][j],parts,strict=True))
            for i in range(3)
        ]
        radial.append(sum(x*x for x in rr))

    def contact_lower(rate, signed_radial, observed):
        w1,w2,u2,u3,u4,residual,label_cap=observed
        low3=3*label_cap/2 + 2*residual
        target=5*(simplex(rate)-real(Q(1,3)))-rate*derivative(rate)
        return (target+signed_radial-4*rate*w1-(3*rate**2-rate**4)*w2
                -2*rate**3*(low3+u3)-rate**4*(u2+u4))

    def radial_head(rate):
        return sum(
            (m-5)*rate**m*w
            for m,w in zip(range(2,25,2),radial,strict=True)
        )

    lower=real(Q("-.158"))
    out=[]
    for j in range(80):
        a,b=[Q(".918")+Q(k,20000)for k in (j,j+1)]
        r=real(a).union(real(b))
        sound=radial_head(r)
        assert sound>lower,(a,b,sound)
        tail=contact_lower(r,lower,caps)
        assert tail>real(Q(".0029")),(a,b,tail)
        out.append(float(tail.lower()))

    point=real(Q(23,25))
    exact=contact_lower(point,radial_head(point),actual)
    assert exact>real(Q(".024")),exact
    print("joint angular observations",*[float(x.mid())for x in actual],flush=True)
    print("strict signed slope contradiction on every slab",min(out),"reference at .920",float(exact.lower()),flush=True)


def modified_reference(knots, widths, parts):
    left,middle,right=Q(3,20),Q(1,4),Q(7,20)
    new_knots=sorted(set(knots)|{left,middle,right})
    new_parts=[]
    for a,b in zip(new_knots,new_knots[1:]):
        source=next(part for part in parts if part[0]<=a and b<=part[1])
        _,_,_,_,intercept,slope=source
        h=Q(1,25) if left<=a and b<=middle else -Q(1,25) if middle<=a and b<=right else Q(0)
        if left<=a and b<=right:
            assert max(abs((intercept[1]-intercept[2])+(slope[1]-slope[2])*y)for y in (a,b))<Q(3,100)
        offset=[intercept[0],intercept[1]+h,intercept[2]-h]
        u=[x+a*y for x,y in zip(offset,slope,strict=True)]
        v=[x+b*y for x,y in zip(offset,slope,strict=True)]
        assert min(u+v)>0 and sum(u)==sum(v)==1
        new_parts.append((a,b,u,v,offset,slope))
    assert all(
        sum((b-a)*(u[i]+v[i])/2 for a,b,u,v,_,_ in new_parts)==Q(1,3)
        for i in range(3)
    )
    degree=max(map(len,directions()))
    base,slope=integrals(new_knots,degree,0),integrals(new_knots,degree,1)
    physical=[]
    for coeff in directions():
        for i,sign in ((0,1),(2,-1)):
            physical.append(sign*sum(
                real(c)*sum(
                    a*real(u[i])+b*real(v[i])
                    for a,b,(_,_,_,_,u,v) in zip(base[j],slope[j],new_parts,strict=True)
                )
                for j,c in enumerate(coeff)
            ))
    for v,l,u in zip(physical,(".2219",".1107",".1139",".0609"),(".2221",".1109",".1141",".0612")):
        assert real(Q(l))<v<real(Q(u)),physical
    assert max(12*sum(abs(x-y)for x,y in zip(p,q,strict=True))
               for p,q in zip(widths,widths[1:]))<Q(25,4)
    assert (-arb(1)/2).exp()<real(Q(5,8))
    difference=Q(2,25)-Q(1,5)*Q(3,100)
    mass=Q(1,5)-4*Q(1,500)*Q(5,8)
    assert Q(1,5)*difference>Q(13,1000)
    assert mass*(difference-Q(1,128))>Q(8,1000)
    H,U,C=angular(new_parts)
    assert (acb(0,-arb.pi()/3).exp()*H[1,Q(1,2)][0]).real>real(Q(".111"))
    print("different width witness physical heads",*[float(x.mid())for x in physical],flush=True)
    gram_slope(new_parts,new_knots,H,U,C)

def main():
    ctx.prec=768
    knots,widths=reference()
    part=list(pieces(knots,widths))
    r=real(Q(918,1000)).union(real(Q(922,1000)))
    d=1-r*r
    assert r*arb(2).sqrt()/d**2>52
    assert r*(2/arb.pi()/d).sqrt()<2
    assert r*r/d<6
    rhi=real(Q(922,1000))
    kappa=rhi*rhi/(1-rhi*rhi)
    H, U, C = angular(part)
    A=H[1,Q(1,2)][0]
    oriented=(acb(0,-arb.pi()/3).exp()*A).real
    probe=tangent_probe_at_reference(part,kappa)
    assert oriented>real(Q(111,1000)),oriented
    assert probe<real(Q(104,1000)),probe
    core=real(Q(1,100))
    assert min(min(v)for v in widths[-2:])>Q(3,10**6)
    assert (-core**2/2).exp()>real(knots[-2])
    mass=real(Q(3,10**6))*(1-(-core**2/2).exp())
    assert mass>real(Q(1,10**10))
    annulus=(Q(7,100),Q(9,100))
    t=real(annulus[-1]**2/2)
    y=(-t).exp()
    assert y>real(knots[-2]),(y,knots[-2])
    for yy in (y,(-real(annulus[0]**2/2)).exp()):
        z=(yy-real(knots[-2]))/real(knots[-1]-knots[-2])
        w=(1-z)*real(widths[-2][0])+z*real(widths[-1][0])
        assert w>real(Q(9,10))
    minimum=real(Q(3,2))*52*real(Q(7,1000))
    loss=max(2*Q(1,100)/R+3*R for R in annulus)
    assert minimum>0 and real(loss)/minimum<(real(Q(2,5))*arb.pi()).sin()
    print("centroid projection lower",float(oriented.lower()),"sine tangent upper",float(probe.upper()),flush=True)
    print("reference inner ball mass per label above",float(mass.lower()),flush=True)
    print("one contrast gradient above",float(minimum.lower()),"angular cutoff",float((real(loss)/minimum).upper()),flush=True)
    gram_slope(part,knots,H,U,C)
    modified_reference(knots,widths,part)
if __name__=="__main__":main()
