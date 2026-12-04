"""Directed obstruction for signed quadratic angular extraction at 199/200."""
import argparse
import json
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from flint import arb, arb_mat, ctx

from check_three_cell_compatible_polar import validate_profile
from check_three_cell_first_tilt_quartic_obstruction import enclose

INPUT = Path(__file__).with_name("three_cell_signed_two_mode_no_go_995.json")


def gamma_half_tail(x):
    return x.sqrt().erfc()+2*x.sqrt()*(-x).exp()/arb.pi().sqrt()


def aligned_head(rho, order, harmonics, survival, masses):
    """Use a positive partial sum and two incomplete-Gamma recurrences."""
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
        if n%2:
            parity[1]*=arb((n+2)**2)/((n+1)*(n+3))
        rate*=rho
        tails[seed]=[old+add for old,add in zip(tails[seed],step[seed],strict=True)]
        scale=2/arb(n+4)
        step[seed]=[value*x*scale for x,value in zip(ends,step[seed],strict=True)]
    reference=arb(1)/3+3*((-rho).acos()**2-(rho/2).acos()**2)/(4*pi*pi)
    return (total-reference).lower()


def loss_upper(rho,survival,masses):
    """Bound the loss for every signed two-mode monotone remainder."""
    pi=arb.pi()
    d=1-rho*rho
    mass=list(map(enclose,masses))
    beta=[(x/2).cos_pi()/pi for x in mass]
    sine=[(x/2).sin_pi() for x in mass]
    radial=[-enclose(s).log() for s in survival[:-1]]
    out=arb(0)
    for i,a in enumerate(mass):
        for j in range(i+1,len(mass)):
            if masses[i]==masses[j]:
                continue
            delta=(a-mass[j])/4
            cosine=delta.cos_pi()
            z=sine[i]*sine[j]*cosine*cosine
            divisor=1-rho*z
            assert divisor>0
            gamma=4*beta[i]*beta[j]*delta.sin_pi()**2
            def shell(index):
                q=gamma_half_tail(divisor*radial[index]/d)
                if index+1<len(radial):
                    q-=gamma_half_tail(divisor*radial[index+1]/d)
                return q
            out+=2*gamma*pi*rho*d/(2*divisor**3)*shell(i)*shell(j)
    return out.upper()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs",type=Path,default=INPUT)
    args=parser.parse_args()
    ctx.prec=100
    data=json.loads(args.inputs.read_text())
    assert data["rate"]=="199/200"
    rho=enclose(Fraction(data["rate"]))
    survival=tuple(map(Fraction,data["survival"]))
    masses=tuple(map(Fraction,data["single_label_mass"]))
    validate_profile(survival,[(x,(1-x)/2,(1-x)/2) for x in masses])
    lower=aligned_head(rho,data["degree"],data["harmonic"],survival,masses)
    upper=loss_upper(rho,survival,masses)
    margin=(lower-upper).lower()
    assert margin > arb(13)/10**6, (lower,upper,margin)
    print("annuli",len(masses),"gain lower",lower,flush=True)
    print("uniform extracted loss upper",upper,"unclosed gain lower",margin,flush=True)
    print("inputs SHA256",sha256(args.inputs.read_bytes()).hexdigest())

if __name__=="__main__":
    main()
