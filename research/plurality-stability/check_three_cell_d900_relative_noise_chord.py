
"""Directed relative correlation chord in the noise-to-signal scale."""
from fractions import Fraction as Q
from math import comb, factorial
from flint import arb,arb_mat,ctx
from check_three_cell_sharp_angular_diagonal import sharp_rows,sharp_gram
from check_three_cell_radial_angular_probe_transition import probe_vector
from check_three_cell_radial_angular_prices import enclose,positive_pivots
from check_three_cell_d900_inner_0888 import probe,PROBE

ROW_RATE=Q(".888")
FIRST=Q(".890")
SECOND=Q(".892")
SLABS={
    FIRST: (ROW_RATE,Q(".898539"),Q(".002702")),
    SECOND: (FIRST,Q(".90367763"),Q(".003084")),
}
BASE_CAPS=tuple(map(Q,("3.4","2.6","2.4","2.3","2.2","2.0","1.8","1.5","1.1",".8",".5",".16")))


def noise(r):
    r=enclose(r)
    return (1-r*r).sqrt()/r


def configure_slab(right):
    global RIGHT, LEFT, RADIAL_CAP, DEBIT_CAP, ROWS, lo, hi, u, pi, phi0, root2
    ctx.prec=220
    RIGHT=right
    LEFT,RADIAL_CAP,DEBIT_CAP=SLABS[right]
    ROWS=sharp_rows(ROW_RATE,True)
    lo,hi=noise(RIGHT),noise(LEFT)
    u=lo.union(hi)
    pi=arb.pi()
    phi0=1/(2*pi).sqrt()
    root2=arb(2).sqrt()


def adverse_width_budget():
    A,e=sharp_gram(ROWS,RIGHT,48)
    c,tau=RADIAL_CAP,Q(".64")
    p=probe_vector(probe(),48,RIGHT,PROBE)
    I=arb_mat([[int(i==j) for j in range(48)] for i in range(48)])
    W=I-enclose(tau)*p*p.transpose()
    positive_pivots(W)
    positive_pivots((enclose(c)-e)*W.inv()-A)
    return tau/(1-c)

N=12
def negative_spectral_charge():
    assert N*lo**2>3
    moments=[arb(0)]*(N+1)
    for a,b,coef,origin in ROWS:
        left=enclose(a)
        right=None if b is None else enclose(b)
        for k in range(N+1):
            shape=arb(k+1)-(arb(1)/2 if origin else 0)
            m=left.gamma_upper(shape)
            if right is not None:
                m-=right.gamma_upper(shape)
            moments[k]+=m/coef
    weights=[arb(0)]+[
         max(arb(0),(n*u*(1+u**2)**(-arb(n)/2-2)*(3-(n-1)*u**2)).upper())
         for n in range(1,N+1)
    ]
    caps=BASE_CAPS if RIGHT==FIRST else tuple(Q(11,10)*cap for cap in BASE_CAPS[:-1])+(Q(1,5),)
    for m,cap in enumerate(caps,1):
        indices=range((N-m)//2+1)
        vectors=[
            [
                (arb(factorial(j))/factorial(j+m) * weights[m+2*j]).sqrt()
                * enclose(Q((-1)**k*comb(j+m,j-k),factorial(k)))
                for k in range(j+1)
            ]
            for j in indices
        ]
        gram=arb_mat([[sum(x*y*moments[m+i+j]
                          for i,x in enumerate(a) for j,y in enumerate(b))
                       for b in vectors] for a in vectors])
        n=len(vectors)
        cert=arb_mat([[enclose(cap)*int(i==j) for j in range(n)] for i in range(n)])
        positive_pivots(cert-gram)
    bound=arb(0)
    panels=6000
    for i in range(panels):
        z=enclose(Q(i,panels)-Q(1,3)).union(enclose(Q(i+1,panels)-Q(1,3)))
        value=arb(0)
        for m,cap in enumerate(caps,1):
            argument=m*pi*z/2
            sinc_square=arb(1)
            if not argument.contains(0):
                sinc_square=min(sinc_square,((argument.sin()/argument)**2).upper())
            center=(m*pi/3+argument).cos()
            value+=enclose(2*cap)*sinc_square*center**2
        bound=max(bound,value.upper())
    return bound

def row_ratio(lower,upper):
    # Uniformly bound R/(u² D(R²/2)) on an A=R/u panel.
    tl=(lo*enclose(lower))**2/2
    th=(hi*enclose(upper))**2/2
    candidates=[]
    for l,h,c,origin in ROWS:
        if h is not None and tl>enclose(h):
            continue
        if th < enclose(l):
            continue
        if origin:
            candidates.append((root2/(lo**2*c)).upper())
        else:
            candidates.append((enclose(upper)/(lo*c)).upper())
    return max(candidates)

def spectator_charge(panels,angle_panels):
    bound=arb(0)
    directions=[]
    for i in range(angle_panels):
        angle=(pi*i/angle_panels).union(pi*(i+1)/angle_panels)
        angles=[angle-pi/3,angle+pi/3]
        directions.append([(theta.cos(),theta.sin()**2) for theta in angles])
    for i in range(panels):
        a,b=Q(8*i,panels),Q(8*(i+1),panels)
        A=enclose(a).union(enclose(b))
        A2=A**2
        panel_max=arb(0)
        for ray_data in directions:
            result=arb(0)
            for s,(c,s2) in zip((-1,1),ray_data,strict=True):
                x2=A2*s2
                y=s*A*c
                y2=y**2
                phi_x=phi0*(-x2/2).exp()
                phi_y=phi0*(-y2/2).exp()
                Phi_y=(1+(y/root2).erf())/2
                result-=c*phi_x*((x2*x2-3*x2)*Phi_y+(2-2*x2-y2)*y*phi_y)
            panel_max=max(panel_max,result.upper())
        bound=max(bound,(pi*row_ratio(a,b)*panel_max).upper())
    tail_A=arb(8)
    tail_D=min(c.lower() for _,_,c,origin in ROWS if not origin)
    assert (lo*tail_A)**2/2 > enclose(ROWS[0][1])
    # Each positive Gaussian monomial after the factor A is decreasing on A>=8.
    tail=(pi*arb(3).sqrt()*tail_A/(lo*tail_D)*(
        phi0*(tail_A**4+3*tail_A**2)*(-3*tail_A**2/8).exp()
        +phi0**2*tail_A*(2+2*tail_A**2)*(-tail_A**2/2).exp()
    )).upper()
    return max(bound,tail)

def verify_curvature():
    budget=adverse_width_budget()
    spectral=negative_spectral_charge()
    spectator=spectator_charge(256,192)
    radial=max(
        (n*u*(3-(n-1)*u**2)/(1+u**2)**2).upper() for n in range(2,N+1,2)
    )
    limits=("3.291","18.914","5.84") if RIGHT==FIRST else ("3.6","23","6.5")
    for charge,limit in zip((radial,spectral,spectator),limits,strict=True):
        assert charge < enclose(Q(limit))
    curvature=(enclose(budget)*(spectral+spectator+radial)).upper()
    print("relative adverse width budget", float(budget),
          "nonradial spectrum charge", spectral,
          "radial spectrum charge", radial,
          "spectator charge", spectator, flush=True)
    return curvature


def verify_chord_constants(right=FIRST):
    configure_slab(right)
    curvature=verify_curvature()
    debit=(curvature*(hi-lo)**2/2).upper()
    assert debit < enclose(DEBIT_CAP)
    print("relative noise-coordinate chord debit", debit, flush=True)
    return debit


if __name__ == "__main__":
    verify_chord_constants()
