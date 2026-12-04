"""Directed shaped terminal comparison for the calibrated small-amplitude branch."""

from fractions import Fraction as Q
import json
import lzma
from pathlib import Path
from math import factorial
from unittest.mock import patch
from flint import arb, arb_poly, ctx
import check_three_cell_signed_spectral_sine_support as signed
import check_three_cell_signed_modal_terminal as terminal
import check_three_cell_flat_row_spectral as flat
from check_three_cell_restricted_profile_rho75 import finite_enclosure
from three_cell_sine_full_resolvent import full_resolvent
from three_cell_stage112_tilt2_modulus import bound as shared_slack_charge

RATE=Q(393,500)
RESERVE=Q(1,4000)
F1=Q(273001,100000)
C=arb(24)
TARGET=arb(21)/500
DELTA=arb(447)/500
ctx.prec=128

def exact(q):
    return arb(q.numerator)/q.denominator
sq=signed.square_enclosure
theta,xi=arb(4)/5,arb(9)/125
PI=arb.pi()
C_WEIGHTS=[(1+theta)/2,(1-theta)/2,xi/8,-xi/8]
S_VALUES=[arb(3).sqrt()/2,arb(1)/2,arb(3).sqrt()/2,-arb(1)/2]
FREQ=[PI,PI,2*PI,2*PI]
D_VALUES=[PI/2,-PI*arb(3).sqrt()/2,-PI,-PI*arb(3).sqrt()]
RAW=exact(F1)+11*theta/4+2*(1-theta)+27*xi/16
MEAN=exact(F1)+5*theta/4+2*(1-theta)-27*xi/16

def validate_shape():
    slack=MEAN-sum(c*sq(d) for c,d in zip(C_WEIGHTS,D_VALUES,strict=True))
    assert slack > 0
    slope=[c*d for c,d in zip(C_WEIGHTS,D_VALUES,strict=True)]

    cos_series=arb_poly([arb((-1)**(j+1))/factorial(2*j+2) for j in range(19)])
    sin_series=arb_poly([arb((-1)**(j+1))/factorial(2*j+3) for j in range(19)])
    radius_error=(arb(1)/2**64)
    assert (4*PI/3)**38/factorial(40)<radius_error
    assert (4*PI/3)**39/factorial(41)<radius_error
    error=arb(0,radius_error)
    highest=arb(0)
    for i in range(4800):
        x=(arb(i)/4800-arb(1)/3).union(arb(i+1)/4800-arb(1)/3)
        vec=[]
        for k,g in ((PI,0),(2*PI,2)):
            z=k*x
            a=cos_series(sq(z))+error
            b=z*sin_series(sq(z))+error
            sn,cs=S_VALUES[g:g+2]
            vec.extend((k*k*(sn*a+cs*b), k*k*(cs*a-sn*b)))
        candidate=(sum(max(arb(0), c)*sq(v) for c,v in zip(C_WEIGHTS,vec))
                   +sq(sum(a*b for a,b in zip(slope,vec)))/slack)/2
        highest=max(highest,candidate.upper())
    assert C>highest,highest

    coeff=[c*v for c,v in zip(C_WEIGHTS,S_VALUES,strict=True)]
    q=sum(c*k*k*s*s for c,k,s in zip(C_WEIGHTS,FREQ,S_VALUES,strict=True))
    c3=abs(sum(k*k*a*b for k,a,b in zip(FREQ,coeff,D_VALUES,strict=True)))/(3*arb(6).sqrt())
    c4=(PI**4*(sq(coeff[0])+sq(coeff[1])).sqrt()
        +(2*PI)**4*(sq(coeff[2])+sq(coeff[3])).sqrt())/24
    floor=arb(6)
    assert q-c3/4-c4/16>floor
    grid=128
    vals=[]
    norms=[]
    for j in range(grid+1):
        p=arb(j)/grid
        s0,c0=(PI*p).sin(),(PI*p).cos()
        s1,c1=(2*PI*p).sin(),(2*PI*p).cos()
        vals.append(-2*sum(w*(x-y) for w,x,y in zip(coeff,(s0,c0,s1,c1),S_VALUES)))
        norms.append(sq(p-arb(1)/3))
    hessian=2*(PI**2*(sq(coeff[0])+sq(coeff[1])).sqrt()
               +(2*PI)**2*(sq(coeff[2])+sq(coeff[3])).sqrt())-2*floor
    assert hessian>0
    pad=hessian/(3*grid**2)
    vertices={}
    for i in range(grid+1):
        for j in range(grid+1-i):
            k=grid-i-j
            size=norms[i]+norms[j]+norms[k]
            vertices[i,j]=(size,vals[i]+vals[j]+vals[k]-floor*size)
    for i in range(grid):
        for j in range(grid-i):
            triangles=[((i,j),(i+1,j),(i,j+1))]
            if i+j<grid-1:
                triangles.append(((i+1,j),(i,j+1),(i+1,j+1)))
            for tr in triangles:
                if all(vertices[v][0]<=arb(1)/16 for v in tr):
                    continue
                assert all(vertices[v][1]>pad for v in tr),(i,j,vertices)
    print("Signed shape constants, C and floor",highest,floor,flush=True)
    return floor,q,c3,c4

def replay(stage):
    rate=exact(RATE)
    w,beta,G,tau,S=signed.field_gram(stage)
    bank=stage["bank"]
    row=terminal.arb_poly(list(map(terminal.a_row,bank["row"])))
    angular=flat.base.cc10.proof.spent.sharp_moments(len(w))
    _,_,_,_,_,candidate,_=flat.flat_parts(rate,RATE,RATE,angular,len(w),F1,Q(0))
    assert w[1]<candidate[1] and finite_enclosure(G)[-1]<tau-DELTA
    (pg,center),_,U,V=terminal.metric(stage)
    raw,*_=full_resolvent(rate,stage,arb(3),reserve=exact(RESERVE),panels=1400)
    fee=shared_slack_charge(stage)
    U+=fee
    print('Shared second-tilt budget correction',fee.upper(),flush=True)
    total_cost=RAW+C*raw.upper()*TARGET**2
    floor,q,c3,c4=validate_shape()
    assert floor>total_cost
    points=10000
    steps=260
    eta=[arb(j)/steps for j in range(2*steps+1)]
    eta2=[sq(x) for x in eta]
    part=arb(6)/points
    charge=arb(0)
    rr=rate**2
    sample_factor=rate/(2*PI)*8/PI.sqrt()
    for i in range(points):
        cell=(i*part).union((i+1)*part).nonnegative_part()
        y2=sq(cell)
        poly=row(cell)
        assert poly>0
        local_score=pg(cell)*(-rr*y2).exp()-center
        g2density=(8*sq(local_score)*((2*rr-1)*y2).exp()/poly).nonnegative_part()
        weight=cell*poly*(-rr*y2).exp()/4
        max_defect=(arb(2)/3).sqrt().upper()
        gscale=(TARGET*abs(local_score)/weight).upper() if weight>0 else None
        radial_weight=(sample_factor/poly).lower()
        lower=DELTA
        for j in range(2*steps):
            z=min(max_defect,(gscale*eta[j+1]).upper()) if gscale is not None else max_defect
            shape=max(floor,(q-c3*z-c4*sq(z)).lower())
            s=(radial_weight*(shape-total_cost)).lower()
            assert s>0
            center_t=DELTA/(DELTA+s)
            if center_t<eta[j]:
                local=DELTA*sq(eta[j]-1)+s*eta2[j]
            elif center_t>eta[j+1]:
                local=DELTA*sq(eta[j+1]-1)+s*eta2[j+1]
            else:
                local=DELTA*s/(DELTA+s)
            lower=min(lower,local.lower())
        charge+=g2density.lower()*lower*part
    assert U<charge,(U,charge)
    print("Shaped low-amplitude terminal reserve",U.upper(),charge.lower(),(charge-U).lower(),flush=True)


RECEIPT=Path(__file__).with_name("three_cell_stage112_shaped_terminal_verification.json.xz")


def matched_replay(stage=None):
    tape=json.loads(lzma.decompress(RECEIPT.read_bytes()))
    if tape["scope"] != ["393/500","1/4000",112,"21/500"]:
        raise ValueError("Changed shaped-terminal scope")
    if stage is not None and stage != tape["stage"]:
        raise ValueError("Stage 112 does not match the live shaped-terminal input")
    before=ctx.prec
    try:
        ctx.prec=128
        with patch.object(signed,"RESERVE",RESERVE):
            replay(tape["stage"])
    finally:
        ctx.prec=before


if __name__=="__main__":
    matched_replay()
