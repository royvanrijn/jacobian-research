"""Directed upper bound for the aligned excess on the exact .995 fixture."""
from fractions import Fraction
import json

from flint import arb, arb_mat, ctx

from check_three_cell_compatible_polar import validate_profile
from check_three_cell_first_tilt_quartic_obstruction import enclose
from check_three_cell_signed_two_mode_no_go_995 import INPUT, gamma_half_tail


def aligned_head(rho, order, harmonics, survival, masses):
    """Sum the polar head and bound its degree and angular remainders."""
    d=1-rho*rho
    pi=arb.pi()
    ends=[-enclose(s).log()/d for s in survival[1:-1]]
    exponential=[(-x).exp() for x in ends]
    tails=[exponential.copy(), [gamma_half_tail(x) for x in ends]]
    step=[ [x*e for x,e in zip(ends,exponential,strict=True)],
           [4*x*x.sqrt()*e/(3*pi.sqrt())
            for x,e in zip(ends,exponential,strict=True)] ]
    width_table=arb_mat([
        [f for m in range(harmonics+1) for f in (
            (x,(1-x)/2) if m==0 else
            ((m*x).sin_pi()/(m*pi),(m*(1-x)/2).sin_pi()/(m*pi))
        )]
        for x in map(enclose,masses)
    ])
    rate=d
    parity=[arb(1),pi/4]
    total=arb(0)
    tail_upper=arb(0)
    for n in range(order+1):
        seed=n%2
        tail=[arb(1),*tails[seed],arb(0)]
        shell=[a-b for a,b in zip(tail[:-1],tail[1:],strict=True)]
        moment=arb_mat(1,len(shell),shell)*width_table
        coefficient=parity[seed]
        component=arb(0)
        for m in range(seed,min(n,harmonics)+1,2):
            a,b=moment[0,2*m],moment[0,2*m+1]
            component+=coefficient*(1 if m==0 else 2)*(a*a+2*b*b)
            coefficient*=arb(n-m)/(n+m+2)
        total+=rate*component
        if n>harmonics:
            # After the recurrence this is the first omitted coefficient.
            # Joint angular Parseval and Jensen bound the omitted moment mass by one.
            tail_upper+=rate*coefficient
        if n%2:
            parity[1]*=arb((n+2)**2)/((n+1)*(n+3))
        rate*=rho
        tails[seed]=[old+add for old,add in zip(tails[seed],step[seed],strict=True)]
        scale=2/arb(n+4)
        step[seed]=[value*x*scale for x,value in zip(ends,step[seed],strict=True)]
    reference=arb(1)/3+3*((-rho).acos()**2-(rho/2).acos()**2)/(4*pi*pi)
    tail_upper+=(1+rho)*rho**(order+1)
    return total-reference,tail_upper



if __name__ == "__main__":
    ctx.prec=120
    data=json.loads(INPUT.read_text())
    rho=enclose(Fraction(data["rate"]))
    survival=tuple(map(Fraction,data["survival"]))
    masses=tuple(map(Fraction,data["single_label_mass"]))
    validate_profile(survival,[(x,(1-x)/2,(1-x)/2) for x in masses])
    head,tail=aligned_head(rho,4100,240,survival,masses)
    upper=(head+tail).upper()
    assert upper < arb(7604)/10**8
    print("aligned gain head",head, "tail upper",tail, "gain upper",upper,flush=True)
