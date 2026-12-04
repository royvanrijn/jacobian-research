from fractions import Fraction as Q
import inspect
from pathlib import Path

from flint import arb,arb_poly,ctx
from three_cell_sine_full_resolvent import full_resolvent

s=inspect.getsource(full_resolvent)
changes={
    "def full_resolvent(": "def tilt_two_resolvent(",
    "denominator = (diagonal/4)*row-2/arb.pi().sqrt()":
        "denominator = (diagonal/4)*row-arb_poly([0,1])",
    "tail_w1 = 20*(-100*rho_squared).exp()/arb.pi().sqrt()":
        "tail_w1 = 100*(-100*rho_squared).exp()",
    "200*rho_squared>1": "100*rho_squared>1",
    "g[2,0] = 2/(arb.pi().sqrt()*roots[1])": "g[3,0] = 1/roots[2]",
}
for old,new in changes.items():
    if s.count(old)!=1:
        raise ValueError(f"Unmatched tilt-two marker {old}")
    s=s.replace(old,new)
working=dict(full_resolvent.__globals__)|{"arb_poly":arb_poly}
exec(compile(s,str(Path(__file__)), "exec"),working)
tilt_two_resolvent=working["tilt_two_resolvent"]

def verify(stage,price):
    ctx.prec=128
    return tilt_two_resolvent(arb(393)/500,stage,price,reserve=arb(1)/4000,panels=1400)

def bound(stage):
    before=ctx.prec
    try:
        verify_ap_cap()
        modulus,slope,variance,margin=verify(stage,arb(3))
        if not (modulus<arb(91)/100 and margin>arb(997)/1000):
            raise ValueError("The directed tilt-two modulus failed")
        rate=arb(393)/500
        correction=rate**2*(arb(91)/100)/(32*arb.pi()**2)
        if not correction<arb(1781)/10**6:
            raise ValueError("The combined-budget allowance failed")
        return correction.upper()
    finally:
        ctx.prec=before


def verify_ap_cap():
    from check_three_cell_additive_positive_extraction import INTERIOR_ROWS
    from check_three_cell_positive_tilt_shape import SHAPES
    if not all(c/4<=Q(5,16) for _,c in INTERIOR_ROWS):
        raise ValueError("The additive interior table exceeds its allowance")
    factor,_=SHAPES[0]
    if factor/24>Q(5,16):
        raise ValueError("The additive cubic floor exceeds its allowance")
    for factor,beta in SHAPES[1:]:
        if not (factor>0 and 0<=beta<=Q(3,4)
                and factor*(Q(1,24)+beta/48)<=Q(5,16)):
            raise ValueError("The additive quartic floor exceeds its allowance")
