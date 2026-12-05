"""Directed relative local angular-price comparison for three planar cells."""
from fractions import Fraction
from math import comb, factorial
from pathlib import Path
import argparse
import json
import numpy as np
from flint import arb, arb_mat, arb_poly, ctx
from check_three_cell_radial_angular_prices import (
    FIRST, DIRECTION_835, DIRECTION_850, laguerre_gram, verify,
)
from check_three_cell_radial_support_pressure import RATIO_ROWS
from check_three_cell_weighted_dv6_local_basin import enclose, moments, tail_bound as diagonal_tail

ctx.prec=140
N=16
C=arb(153)/200
TAU=arb(6781)/10000
Q=arb(1)
GAMMA=arb(8)/5
XI=arb(17)/50
ETA=arb(1)/3
CORE=23
CORE_STEPS = [CORE]*N
VARIANCE_DEGREES = 1
RADIAL_ROW = None
RADIAL_SCHEDULE = None
GAP_TAIL = None
SIGNED_REMAINDER = False
MODE_STEPS = None
PI=arb.pi()
ZERO=arb(0)
ONE=arb(1)
D_FREQ=[arb([1,.5,-.5,-1,-.5,.5][j%6]) for j in range(1,N+1)]


RADIAL_PRICE_POLY = None
RADIAL_TEST = ()
RADIAL_TAIL = None
RADIAL_CONSTANT = ZERO
RADIAL_PHYSICAL_ROW = False


def load_case(lo, hi, data, probe=None, radial_row=None, signed_remainder=False):
    global MODE_STEPS,RADIAL_SCHEDULE
    global RADIAL_PRICE_POLY, RADIAL_TEST, RADIAL_TAIL, RADIAL_CONSTANT, RADIAL_PHYSICAL_ROW
    RADIAL_PRICE_POLY, RADIAL_TEST, RADIAL_TAIL, RADIAL_CONSTANT = None, (), None, ZERO
    RADIAL_PHYSICAL_ROW = False
    global C,TAU,GAMMA,XI,ETA,Q,PHI_POLY,CUTS,STEPS,CORE,RADIAL_ROW,GAP_TAIL,SIGNED_REMAINDER,CORE_STEPS,VARIANCE_DEGREES
    C,TAU,GAMMA,XI,ETA=(enclose(Fraction(data[key])) for key in ("c","tau","gamma","xi","eta"))
    assert 0<ETA<1
    probes={Fraction(".788"): (FIRST,Fraction(4,5)),
            Fraction(".8"): (FIRST,Fraction(4,5)),
            Fraction(".82"): (DIRECTION_835,hi),
            Fraction(".835"): (DIRECTION_850,hi)}
    direction,probe_rate=probes[lo] if probe is None else probe
    Q=ONE if lo<Fraction(4,5) else enclose(Fraction(9,16)*lo**2/(1-lo**2))
    rate=enclose(probe_rate)
    degree=len(direction)
    PHI_POLY=[
        sum(arb(direction[j-1])/2**24*rate**j*(-1)**k*comb(j,k)/factorial(k)
            for j in range(max(1,k),degree+1))
        for k in range(degree+1)
    ]
    CUTS=data["cuts_numerator"]
    CORE=data.get("core_numerator",23)
    RADIAL_ROW = None
    GAP_TAIL = data.get("tail_numerator")
    SIGNED_REMAINDER = signed_remainder
    CORE_STEPS = data.get("core_steps", [CORE]*N)
    VARIANCE_DEGREES = data.get("degrees",1)
    assert len(CORE_STEPS)==N and 1<=VARIANCE_DEGREES<=N
    assert all(c in CUTS and c > 0 for c in CORE_STEPS)
    assert VARIANCE_DEGREES == 1 or (SIGNED_REMAINDER and GAP_TAIL is not None)
    if radial_row is not None:
        assert radial_row[0][0] == 0 and radial_row[-1][1] is None
        assert all(left < right for left, right, _, _ in radial_row[:-1])
        assert all(a[1] == b[0] for a, b in zip(radial_row, radial_row[1:]))
        RADIAL_ROW = [(enclose(left).sqrt(), None if right is None else enclose(right).sqrt(),
                       value, origin) for left, right, value, origin in radial_row]
        assert all(value > 0 and (not origin or right < 1)
                   for _, right, value, origin in RADIAL_ROW)
    if GAP_TAIL is not None:
        assert GAP_TAIL in CUTS and max(CORE_STEPS) <= GAP_TAIL
    assert CUTS[0]==0 and CUTS[-1]==400 and 100 in CUTS and CORE in CUTS
    assert all(type(x) is int for x in CUTS)
    assert all(a<b for a,b in zip(CUTS,CUTS[1:]))
    RADIAL_SCHEDULE = None
    if "schedule" in data:
        raw = data["schedule"]
        origins = [ul for ul, _ in raw]
        assert origins and origins[0] == 0
        assert all(type(ul) is int and ul in CUTS[:-1] for ul in origins)
        assert all(a < b for a, b in zip(origins, origins[1:]))
        values = [enclose(Fraction(c)) for _, c in raw]
        assert all(0 < c < 1 for c in values)
        RADIAL_SCHEDULE = dict(zip(origins, values, strict=True))
    assert type(data["steps_denominator"]) is int and data["steps_denominator"]>0
    assert len(data["steps_numerator"])==len(CUTS)-1
    assert all(type(x) is int for x in data["steps_numerator"])
    STEPS=[arb(j)/data["steps_denominator"] for j in data["steps_numerator"]]
    mode_steps=data.get("mode_steps_numerator")
    MODE_STEPS=None
    if mode_steps is not None:
        assert len(mode_steps)==N
        assert all(len(shape)==len(STEPS) and all(type(j) is int for j in shape)
                   for shape in mode_steps)
        MODE_STEPS=[[arb(j)/data["steps_denominator"] for j in shape] for shape in mode_steps]

def configure_radial_residual(data, rate, direction, probe_rate, tail, row, physical=False):
    """Retain the balanced test against the certified radial residual."""
    from check_three_cell_radial_residual_price import laguerre_values

    global RADIAL_PRICE_POLY, RADIAL_TEST, RADIAL_TAIL, RADIAL_CONSTANT, RADIAL_PHYSICAL_ROW
    assert RADIAL_SCHEDULE is not None and RADIAL_ROW is not None
    assert CUTS[0]==0 and CUTS[-1]==400
    depth=len(direction)
    assert depth==len(PHI_POLY)-1
    denominator=data["radial_steps_denominator"]
    assert type(denominator) is int and denominator>0
    nums=data["radial_steps_numerator"]
    assert len(nums)==len(CUTS)-1 and all(type(j) is int for j in nums)
    steps=[arb(j)/denominator for j in nums]
    ends=[Fraction(n,100)**2 for n in CUTS]
    survs=[(-enclose(u)).exp() for u in ends]
    masses=[a-b for a,b in zip(survs[:-1],survs[1:],strict=True)]
    center=sum(w*h for w,h in zip(masses,steps,strict=True))/(survs[0]-survs[-1])
    template=[h-center for h in steps]
    observed=[laguerre_values(enclose(t),depth) for t in ends]
    primitives=[[e*(L[j-1]-L[j]) for j in range(1,depth+1)]
                for e,L in zip(survs,observed,strict=True)]
    head=[sum(g*(b[j]-a[j]) for g,a,b in zip(template,primitives[:-1],primitives[1:],strict=True))
          for j in range(depth)]
    phi= [enclose(Fraction(d,2**24)*probe_rate**j) for j,d in enumerate(direction,1)]
    beta=sum(w*y for w,y in zip(phi,head,strict=True))
    weighted=[enclose(rate**(2*j))*h for j,h in enumerate(head,1)]
    polynomial=[sum(w*enclose(Fraction((-1)**k*comb(j,k),factorial(k)))
                    for j,w in enumerate(weighted,1) if j>=k) for k in range(depth+1)]
    schedule=[(Fraction(l,100)**2,Fraction(c)) for l,c in data["schedule"]]
    schedule_end=[a for a,_ in schedule[1:]]+[ends[-1]]
    fixed=ZERO
    for a,b,g in zip(ends[:-1],ends[1:],template,strict=True):
        for lo,hi,c,origin in row:
            low=max(a,lo)
            high=min(b,hi) if hi is not None else b
            if low>=high:
                continue
            for (p,value),q in zip(schedule,schedule_end,strict=True):
                x=max(p,low)
                y=min(q,high)
                if x>=y:
                    continue
                assert tail<value
                order=arb(3)/2 if origin else ONE
                weight=enclose(x).gamma_upper(order)-enclose(y).gamma_upper(order)
                fixed+=enclose(value-tail)*c*weight*g*g
    RADIAL_PRICE_POLY=[GAMMA*a+2*b-(XI if k==0 else ZERO)
                       for k,(a,b) in enumerate(zip(PHI_POLY,polynomial,strict=True))]
    RADIAL_TEST=tuple(template)
    RADIAL_PHYSICAL_ROW=physical
    RADIAL_TAIL=enclose(tail)
    RADIAL_CONSTANT=fixed-sum(a*b for a,b in zip(head,weighted,strict=True))
    RADIAL_CONSTANT+=TAU*((1-beta)**2-1)


def configure_width_grid(count, half_width, diagonal_degrees=32):
    global ND, SHP, PAT, D_SCALE
    global M, WIDTH, GRID_COST_MAT, GRID_PRICE_MAT, GRID_SQUARE, GRID_VAR, I, J, K, PRICE_ROW_INTERVALS
    PRICE_ROW_INTERVALS = None
    assert count > 0 and count % 6 == 0 and 0 < half_width < Fraction(1, 3)
    assert diagonal_degrees >= N
    ND = diagonal_degrees
    SHP = [ONE+arb(j)/2 for j in range(1,ND+1)]
    PAT = [
        [(m-1,arb(comb(n,(n-m)//2))*arb(2)**(1-n))
         for m in range(1+(n%2==0),n+1,2)]
        for n in range(1,ND+1)
    ]
    D_SCALE = [arb(2)**n*SHP[n-1].gamma()/factorial(n) for n in range(1,ND+1)]
    M = count
    WIDTH = enclose(half_width)
    GRID_Z=[arb(j)/M-ONE/3 for j in range(M+1)]
    GRID_ARC=[[((m+1)*PI*j/M).sin()/((m+1)*PI) for j in range(M+1)] for m in range(ND)]
    GRID_DELTA=[[val-row[M//3] for val in row] for row in GRID_ARC]
    GRID_DIAG=[[row[M//3]*row[M//3]-val*val+2*row[M//3]*arb([1,.5,-.5,-1,-.5,.5][m%6])*z
                for val,z in zip(row,GRID_Z)] for m,row in enumerate(GRID_ARC,1)]
    GRID_SQUARE=[z*z for z in GRID_Z]
    GRID_VAR=[[value*value for value in row] for row in GRID_DELTA[:N]]
    GRID_COST_MAT=arb_mat(1+N+ND,M+1,[*GRID_SQUARE,*[f for row in GRID_VAR for f in row],
                                       *[f for row in GRID_DIAG for f in row]])
    GRID_PRICE_MAT=arb_mat(N+1,M+1,[*GRID_Z,*[f for row in GRID_DELTA[:N] for f in row]])
    MIN_WIDTH_NODE=(WIDTH-(arb(3).sqrt()/M)).lower()
    NODES=np.asarray([(i,j,M-i-j) for i in range(M//3+1) for j in range(i,(M-i)//2+1)
                      if not arb(sum((k-M//3)**2 for k in (i,j,M-i-j)))/M**2 < MIN_WIDTH_NODE*MIN_WIDTH_NODE],dtype=int)
    I,J,K=NODES.T


configure_width_grid(240, Fraction(1, 20))


def up(x):
    return np.nextafter(x,np.inf)
def down(x):
    return np.nextafter(x,-np.inf)

def arb_up(x):
    upper = float(up(float(x.upper())))
    assert arb(upper) >= x.upper()
    return upper


def arb_down(x):
    lower = float(down(float(x.lower())))
    assert arb(lower) <= x.lower()
    return lower


def sqrt_upper(z):
    upper = up(np.sqrt(np.maximum(z, np.finfo(float).tiny)) * np.where(z<=np.finfo(float).tiny, 2, 1))
    while np.any(down(upper * upper) < z):
        upper = up(upper)
    return upper


def univ_phi(lo,hi,poly=None):
    mid=(lo+hi)/2
    r=(hi-lo)/2
    if RADIAL_ROW is not None:
        shifted = arb_poly(PHI_POLY if poly is None else poly)(arb_poly([mid, ONE]))
        return shifted((-r).union(r))
    shifted=[sum(c*comb(j,k)*mid**(j-k) for j,c in enumerate(PHI_POLY) if j>=k) for k in range(len(PHI_POLY))]
    error=sum(abs(v)*r**k for k,v in enumerate(shifted) if k)
    return shifted[0]+arb(0,error.upper())

def normalized_row(lo, hi):
    bounds = []
    for left, right, coefficient, near_origin in RADIAL_ROW:
        if left > hi or (right is not None and right < lo):
            continue
        if near_origin:
            bounds.append(coefficient)
            continue
        a = min(max(lo.lower(), left.lower()), ONE)
        b = min(hi.upper() if right is None else min(hi.upper(), right.upper()), ONE)
        bounds.append(coefficient / a.union(b))
    return min(q.lower() for q in bounds).union(max(q.upper() for q in bounds))


def physical_row(lo,hi):
    """Enclose the radial row without dividing and remultiplying by u."""
    values=[]
    for lower,upper,coefficient,origin in RADIAL_ROW:
        if lower>hi or (upper is not None and upper<lo):
            continue
        values.append(coefficient*lo.union(hi) if origin else coefficient)
    assert values
    return min(a.lower() for a in values).union(max(a.upper() for a in values))


def incomplete_shp(n,x):
    return x.gamma_upper(SHP[n],1)

def gram_data(rlo,rhi):
    r=rlo.union(rhi)
    d=1-r*r
    dmin=(1-rhi*rhi).lower()
    dmax=(1-rlo*rlo).upper()
    kmin=(rlo*rlo/(1-rlo*rlo)).lower()
    kmax=(rhi*rhi/(1-rhi*rhi)).upper()
    bb=[d*(2*r)**(n+1)*SHP[n].gamma()**2/factorial(n+1) for n in range(N)]
    means=[]; second=[]; factors=[]; WI=[]; WO=[]; residual=ZERO; mode_cost=ZERO
    for n in range(N):
        # Survival values increase with the Gamma scale.
        def surv(x):
            return incomplete_shp(n,x/dmin).union(incomplete_shp(n,x/dmax))
        survs=[surv((arb(u)/100)**2) for u in CUTS]

        def step_integral(heights):
            # Summation by parts avoids counting the width of each
            # survival enclosure twice at each internal endpoint.
            variation=[z-u for u,z in zip(heights[:-1], heights[1:])]
            return heights[0]+sum(ds*sv for ds,sv in zip(variation,survs[1:]))-heights[-1]*survs[-1]
        if MODE_STEPS is not None:
            means.append([step_integral(shape) for shape in MODE_STEPS])
            wi=wo=ZERO
            if n<VARIANCE_DEGREES:
                core_mass=ONE-survs[CUTS.index(CORE_STEPS[n])]
                charge=core_mass*(1/ETA-1)
                if GAP_TAIL is None:
                    wi,wo=(1-ETA)*(1-core_mass),-charge
                else:
                    gap_tail=survs[CUTS.index(GAP_TAIL)]
                    assert gap_tail>charge
                    wi,wo=1-ETA,-charge/(gap_tail-charge)
            for m,q in PAT[n]:
                squared=[z*z for z in MODE_STEPS[m]]
                inside=step_integral([z if ul<CORE_STEPS[n] else ZERO
                                      for z,ul in zip(squared,CUTS)])
                whole=step_integral(squared)
                if GAP_TAIL is None:
                    outside=whole-inside
                else:
                    outside=step_integral([z if ul>=GAP_TAIL else ZERO
                                           for z,ul in zip(squared,CUTS)])
                cost=whole-means[n][m]**2-wi*inside-wo*outside
                mode_cost+=bb[n]*q*D_FREQ[m]**2*cost
        else:
            z_squared=[z*z for z in STEPS]
            means.append(step_integral(STEPS))
            second.append(step_integral(z_squared))
            factor=sum(q*D_FREQ[m]**2 for m,q in PAT[n])
            factors.append(factor)
            wi=wo=ZERO
            if n<VARIANCE_DEGREES:
                core_mass=ONE-survs[CUTS.index(CORE_STEPS[n])]
                charge=core_mass*(1/ETA-1)
                squares=step_integral([z if ul<CORE_STEPS[n] else ZERO
                                      for z,ul in zip(z_squared,CUTS)])
                if GAP_TAIL is None:
                    wi,wo=(1-ETA)*(1-core_mass),-charge
                    outside=second[-1]-squares
                else:
                    # The weighted variance retains a positive core term and
                    # places its negative coefficient on the designated tail.
                    gap_tail=survs[CUTS.index(GAP_TAIL)]
                    assert gap_tail>charge
                    wi,wo=1-ETA,-charge/(gap_tail-charge)
                    outside=step_integral([z if ul>=GAP_TAIL else ZERO
                                           for z,ul in zip(z_squared,CUTS)])
                residual+=bb[n]*factor*(wi*squares+wo*outside)
        WI.append(wi)
        WO.append(wo)
    if MODE_STEPS is not None:
        base=TAU-GAMMA+mode_cost
    else:
        base=TAU-GAMMA+sum(b*f*(s-u*u) for b,f,s,u in zip(bb,factors,second,means))-residual
    return kmin,kmax,means,base+RADIAL_CONSTANT,WI,WO

def signed_small_width_terms(x, xlo, xhi, ulo, uhi, is_origin, kmin, kmax, phase, W, tangent, diagonal):
    """Lower cost and upper response for centered widths of norm at most WIDTH."""
    assert WIDTH < enclose(Fraction(1, 12))
    r = PI * arb(3).sqrt()
    u = ulo.union(uhi)
    scale = (PI*kmin.union(kmax)).sqrt() * (ONE if is_origin else u)
    first_bound = scale*(-x).exp()
    first_at_center = (
        scale*(1+x/2)*(-3*x/4).exp()*(xlo.sqrt().union(xhi.sqrt())/2).erfc()
        - (-x).exp()*kmin.union(kmax)*(u if is_origin else u*u)
    )
    second_bound = (4*kmax*(uhi if is_origin else uhi**2)*(-xlo).exp()).upper()
    sine2 = [-m*PI*(m*PI/3).sin()/2 for m in range(1,N+1)]
    sine3 = [(m*PI)**2/(6*arb(3).sqrt()) for m in range(1,N+1)]
    quadratic = diagonal+sum(w*d*d for w,d in zip(W,D_FREQ))
    cubic = r*first_at_center/3+sum(2*w*d*q for w,d,q in zip(W,D_FREQ,sine2))
    quartic = PI**2/6 * (first_bound.upper()+second_bound)
    cross = sum(2*abs(w)*abs(d)*rm for w,d,rm in zip(W,D_FREQ,sine3))
    common_error = sum(abs(c)*(m*PI)**3/48 for m,c in enumerate(phase,1))
    response2 = sum(c*(-m*PI*(m*PI/3).sin()/2) for m,c in enumerate(phase,1))
    response3 = sum(c*(-(m*PI)**2*D_FREQ[m-1]/6) for m,c in enumerate(phase,1))
    for i in range(10):
        a,b = WIDTH*i/10, WIDTH*(i+1)/10
        quartic_error = cross+sum(max(ZERO,-w.lower())*(abs(q)/arb(2).sqrt()+rm*b)**2
                                  for w,q,rm in zip(W,sine2,sine3))
        cost = (quadratic-abs(cubic)*b/arb(6).sqrt()-(quartic+quartic_error)*b**2).lower()
        response = (abs(tangent+response3*(a*a).union(b*b)/2)
                    +abs(response2)*b/arb(6).sqrt()+common_error*b**3).upper()
        yield a,b,cost,response

def point_quantities(r_data, ulo,uhi,Z,core,need_diagonal=True,upper_phase=False,
                     R=None,lower_radius=None,coefficient=None,radial_step=None):
    if coefficient is None:
        coefficient = C
    kmin,kmax,means,_,WI,WO=r_data
    xlo=(kmin*ulo*ulo).lower()
    xhi=(kmax*uhi*uhi).upper()
    x=xlo.union(xhi)
    v=ONE if ulo>=1 else ulo.union(uhi)
    is_origin=uhi<=1
    assert is_origin or ulo>=1
    # Positive coefficient when divided by v = min(√t,1).
    if is_origin:
        c0=(kmin*ulo*(-xhi).exp()).lower()
        if uhi>0:
            c0=max(c0,((1-(-xlo).exp())/uhi).lower())
        zero_harm=c0.union(kmax*uhi if ulo==0 else (1-(-xhi).exp())/ulo)
    else:
        zero_harm=1-(-x).exp()
    if RADIAL_ROW is not None:
        dstar = normalized_row(ulo, uhi)
    else:
        dstar=(arb(6)/25*Q.sqrt()) if is_origin else (arb(6)/25*Q.sqrt()*v)
        for t,_,c in RATIO_ROWS:
            if not Q*uhi**2 < enclose(t):
                dstar=max(dstar.upper(), (enclose(c)/(ulo if is_origin else ONE)).upper())
    radial_zero=zero_harm-coefficient*dstar
    coeffs=[ZERO]*ND
    phase_g=[ZERO]*N
    W=[ZERO]*N
    weights=[ZERO]*(N+1)
    for n in range(1,ND+1 if need_diagonal else N+1):
        pow2=n-int(is_origin)
        # a_n/v has its sole interior critical point at x = pow2/2.
        f=lambda x: (-x).exp()*(x.sqrt()**pow2 if pow2 else ONE)
        lo,hi=f(xlo),f(xhi)
        upper=max(lo.upper(),hi.upper())
        if xlo<=arb(pow2)/2<=xhi:
            upper=max(upper,f(arb(pow2)/2).upper())
        a_n=D_SCALE[n-1]*min(lo.lower(),hi.lower()).union(upper)
        if is_origin:
            a_n*=kmin.union(kmax).sqrt()
        # DV7 gives a nonnegative same-degree diagonal loss on the
        # whole centered label triangle. Use the same lower scalar for
        # every harmonic of this degree before collecting coefficients.
        # The full signed interval of a_n remains in the phase and the
        # retained covariance terms.
        for m,q in PAT[n-1]:
            coeffs[m]+=q*(a_n.lower() if GROUP_DIAGONAL else a_n)
            if n<=N:
                increment=Z-means[n-1] if MODE_STEPS is None else Z[m]-means[n-1][m]
                phase_g[m]+=q*a_n*(abs(increment) if upper_phase else increment)
                region=core[n-1]
                W[m]+=q*a_n*(WI[n-1] if region==1 else WO[n-1] if region==-1 else ZERO)
    heights=[Z]*N if MODE_STEPS is None else Z
    phase_g=[g-w*z for g,w,z in zip(phase_g,W,heights)]
    if RADIAL_PRICE_POLY is None:
        phase_linear=GAMMA*univ_phi(ulo**2,uhi**2)-XI
    else:
        phase_linear=univ_phi(ulo**2,uhi**2,RADIAL_PRICE_POLY)
        if radial_step is not None:
            radial_value=physical_row(ulo,uhi) if RADIAL_PHYSICAL_ROW else v*dstar
            phase_linear-=2*radial_step*(coefficient-RADIAL_TAIL)*radial_value
    # The unnormalized response and its exact tangent.
    base_coeff=[-2*d*g*v for d,g in zip(D_FREQ,phase_g)]
    tangent=phase_linear+sum(d*g for d,g in zip(D_FREQ,base_coeff))
    D0=radial_zero+(PI*kmin).sqrt()*(ONE if is_origin else ulo)/2*(-3*xhi/4).exp()*(xhi.sqrt()/2).erfc()

    bound_small=ZERO
    if R is not None:
        if SIGNED_REMAINDER:
            terms = signed_small_width_terms(x, xlo, xhi, ulo, uhi, is_origin,
                                            kmin, kmax, base_coeff, W, tangent, D0)
        else:
            loss_per_width=(2*PI/3)*(PI*kmax).sqrt()*(ONE if is_origin else uhi)*(-xlo).exp()*(arb(2)/3).sqrt()
            phase_err2=sum(abs(c)*PI*m/(2*arb(2).sqrt()) for m,c in enumerate(base_coeff,1) if m%3)
            phase_err3=sum(abs(c)*(PI*m)**2/(6*arb(3).sqrt()) for m,c in enumerate(base_coeff,1) if m%3==0)
            assert all(w==0 for w in W[1:])
            W_lo=W[0].lower()
            terms = []
            for i in range(10):
                alpha=WIDTH*i/10
                beta=WIDTH*(i+1)/10
                d1=arb(1)/2+(-1 if W_lo>=0 else 1)*PI/2*beta*(arb(2)/3).sqrt()
                Cp=(D0-loss_per_width*beta+W_lo*d1*d1).lower()
                Pp=(abs(tangent)+phase_err2*beta+phase_err3*beta*beta).upper()
                terms.append((alpha,beta,Cp,Pp))
        for alpha,beta,Cp,Pp in terms:
            min_y=(alpha*min(ulo.lower(),ONE)/R).lower()
            max_y = None if lower_radius is None else (
                beta*min(uhi.upper(),ONE)/lower_radius
            ).upper()
            if Cp <= 0:
                assert max_y is not None and RADIAL_SCHEDULE is not None, (ulo, uhi, Cp)
                bound_small=max(bound_small,(Pp*max_y-Cp*max_y*max_y).upper())
                continue
            vertex=Pp/(2*Cp)
            if min_y>vertex:
                supremum=Pp*min_y-Cp*min_y*min_y
            elif max_y is not None and max_y<vertex:
                supremum=Pp*max_y-Cp*max_y*max_y
            else:
                supremum=Pp*Pp/(4*Cp)
            bound_small=max(bound_small,supremum.upper())
    return bound_small,phase_linear,base_coeff,-coefficient*dstar,W,coeffs

GROUP_DIAGONAL = False
COMMON_CONTRASTS = False
MOMENT_ARCS = []
PRICE_ROW_INTERVALS = None

def configure_comparison(group_diagonal=False, common_contrasts=False, moment_arcs=0):
    """Select directed dependence bounds for the same width support problem."""
    global GROUP_DIAGONAL, COMMON_CONTRASTS, MOMENT_ARCS, MOMENT_TANGENTS
    GROUP_DIAGONAL = group_diagonal
    COMMON_CONTRASTS = common_contrasts
    MOMENT_ARCS = []
    MOMENT_TANGENTS = ()
    count = moment_arcs
    if not count:
        return
    assert type(count) is int and count > 0 and not common_contrasts
    e1=[arb(2)/arb(6).sqrt(),-ONE/arb(6).sqrt(),-ONE/arb(6).sqrt()]
    e2=[ZERO,ONE/arb(2).sqrt(),-ONE/arb(2).sqrt()]
    angles = [PI*j/(3*count) for j in range(count+1)]
    dirs = [[x*t.cos()+y*t.sin() for x,y in zip(e1,e2,strict=True)] for t in angles]
    coeffs = [[(arb_down(v),arb_up(v)) for v in table] for table in dirs]
    MOMENT_ARCS = coeffs,arb_up(ONE/(PI/(6*count)).cos())


MOMENT_TANGENTS = ()

def configure_moment_arc_bounds(lower, upper):
    """Use a single closed ordered moment sector, as fractions of pi/3."""
    global MOMENT_ARCS, MOMENT_TANGENTS
    assert 0<=lower<upper<=1 and not COMMON_CONTRASTS
    e1=[arb(2)/arb(6).sqrt(),-ONE/arb(6).sqrt(),-ONE/arb(6).sqrt()]
    e2=[ZERO,ONE/arb(2).sqrt(),-ONE/arb(2).sqrt()]
    angles=[PI*enclose(a)/3 for a in (lower,upper)]
    vertices=[[x*t.cos()+y*t.sin() for x,y in zip(e1,e2,strict=True)]
              for t in angles]
    tangents=[[-x*t.sin()+y*t.cos() for x,y in zip(e1,e2,strict=True)]
              for t in angles]
    width=PI*enclose(upper-lower)/3
    MOMENT_ARCS=(
        [[(arb_down(v),arb_up(v)) for v in table] for table in vertices],
        arb_up(ONE/(width/2).cos())
    )
    MOMENT_TANGENTS=[[(arb_down(v),arb_up(v)) for v in table] for table in tangents]


def width_direction_responses(lo,hi):
    coeffs,cap=MOMENT_ARCS
    low_sorted=np.sort(np.stack([lo[I],lo[J],lo[K]]),axis=0)[::-1]
    high_sorted=np.sort(np.stack([hi[I],hi[J],hi[K]]),axis=0)[::-1]

    def product(terms,lower):
        total=np.zeros(len(I))
        direction=np.minimum if lower else np.maximum
        outward=down if lower else up
        for (u,v),lo_j,hi_j in zip(terms,low_sorted,high_sorted,strict=True):
            term=direction(direction(outward(u*lo_j),outward(u*hi_j)),
                           direction(outward(v*lo_j),outward(v*hi_j)))
            total=outward(total+term)
        return total

    endpoints=[product(terms,False) for terms in coeffs]
    result=[up(np.maximum(np.maximum(a,b),0.)*cap)
            for a,b in zip(endpoints[:-1],endpoints[1:],strict=True)]
    if not MOMENT_TANGENTS:
        return result
    assert len(result)==1
    lower_derivative_upper=product(MOMENT_TANGENTS[0],False)
    upper_derivative_lower=product(MOMENT_TANGENTS[1],True)
    bound=np.where(lower_derivative_upper<=0,np.maximum(endpoints[0],0.),
                   np.where(upper_derivative_lower>=0,np.maximum(endpoints[1],0.),result[0]))
    return [bound]


def panel_bound(r_data,ulo,uhi,Z,core,R,lower_radius=None,coefficient=None,radial_step=None):
    if coefficient is None:
        coefficient = C
    small,l,phase_coeff,radial_zero,W,coeffs=point_quantities(
        r_data,ulo,uhi,Z,core,R=R,lower_radius=lower_radius,coefficient=coefficient,radial_step=radial_step,
    )
    cost=arb_mat(1,ND+N+1,[radial_zero,*W,*coeffs])*GRID_COST_MAT
    if COMMON_CONTRASTS:
        # Keep a common coefficient interval on both entries of a contrast.
        common = [l,*phase_coeff[:4]]
        point = [x.mid() for x in common]
        radius = [arb_up(abs(a-b)) for a,b in zip(common,point,strict=True)]
        response=arb_mat(1,N+1,[*point,*phase_coeff[4:]])*GRID_PRICE_MAT
    else:
        response=arb_mat(1,N+1,[l,*phase_coeff])*GRID_PRICE_MAT

    kmin,kmax=r_data[:2]
    left_x=(kmin*ulo*ulo).lower()
    right_x=(kmax*uhi*uhi).upper()
    if RADIAL_ROW is not None:
        row = normalized_row(ulo, uhi).lower()
    elif uhi<=1 and Q*uhi*uhi < enclose(Fraction(19,100)):
        row=(arb(6)/25*Q.sqrt()).lower()
    else:
        row=(arb(6)/25).lower()
        for left,_,cap in RATIO_ROWS:
            if Q*ulo*ulo >= enclose(left):
                row=max(row,(enclose(cap)/min(uhi.upper(),ONE)).lower())
    fallback_cost=((1-coefficient)*row).lower()
    if left_x>=6:
        assert ulo>=1
        fallback_cost=max(fallback_cost,(1-diagonal_tail(left_x)+radial_zero).lower())

    # Round the actual cost rather than one particular lower approximation
    # to it. Its angular scalar curvature is 2-2K_x(c) <=2(1-K_x(-1)).
    # Curvature control of the true cost lets nodes independently use
    # either the exact lower diagonal row or the truncated positive series.
    Kbound=ONE if ulo>=1 else min(
        (kmax*uhi+(PI*kmax).sqrt()*left_x.sqrt().erfc()).upper(),
        (ONE/ulo).upper() if ulo>0 else kmax*uhi+(PI*kmax).sqrt(),
    )
    cerr=(3*(2*Kbound+6*sum(map(abs,W)))/(8*M**2)).upper()
    perr=((sum(abs(g)*m*PI for m,g in enumerate(phase_coeff,1)))/(8*M**2)).upper()*arb(3).sqrt()
    row_cost=arb_mat(1,ND+N+1,[fallback_cost,*W,*([ZERO]*ND)])*GRID_COST_MAT
    # For the auxiliary row, build complete triples before taking the max:
    # its lower bound for the sum only holds on the centered label plane.
    c_lo=np.array([arb_down(cost[0,j]) for j in range(M+1)])
    row_lo=np.array([arb_down(row_cost[0,j]) for j in range(M+1)])
    p_lo=np.array([arb_down(response[0,j]) for j in range(M+1)])
    p_hi=np.array([arb_up(response[0,j]) for j in range(M+1)])
    alt1=down(down(c_lo[I]+c_lo[J])+c_lo[K])
    alt2=down(down(row_lo[I]+row_lo[J])+row_lo[K])
    Cbig=down(np.maximum(alt1,alt2)-arb_up(cerr))
    if np.min(Cbig)<=0 and (lower_radius is None or RADIAL_SCHEDULE is None):
        fallback_cost+=sum(min(arb(0),w.lower()) for w in W)
        assert fallback_cost>0,(ulo,uhi,np.min(Cbig),fallback_cost)
        bound=((abs(l)+sum(abs(a) for a in phase_coeff))**2/(4*fallback_cost)).upper()
        return [bound]*(len(MOMENT_ARCS[0])-1) if MOMENT_ARCS else bound
    global PRICE_ROW_INTERVALS
    if COMMON_CONTRASTS and PRICE_ROW_INTERVALS is None:
        PRICE_ROW_INTERVALS = [
            (np.array([arb_down(GRID_PRICE_MAT[k,j]) for j in range(M+1)]),
             np.array([arb_up(GRID_PRICE_MAT[k,j]) for j in range(M+1)]))
            for k in range(len(common))
        ]
    sqdiff=[]
    for i,j in [(I,J),(I,K),(J,K)]:
        u=np.maximum(up(p_hi[i]-p_lo[j]),up(p_hi[j]-p_lo[i]))
        if COMMON_CONTRASTS:
            for delta,(lo_row,hi_row) in zip(radius,PRICE_ROW_INTERVALS,strict=True):
                f=np.maximum(up(hi_row[i]-lo_row[j]),up(hi_row[j]-lo_row[i]))
                u=up(u+up(delta*f))
        sqdiff.append(up(u*u))
    norm_squared=up(up(up(sqdiff[0]+sqdiff[1])+sqdiff[2])/3)
    base_response=sqrt_upper(norm_squared)
    directional = width_direction_responses(p_lo,p_hi) if MOMENT_ARCS else [base_response]
    results = []
    for direction_response in directional:
        Pbig=up(np.minimum(base_response,direction_response)+arb_up(perr))
        y0=arb_down(min(ulo.lower(),ONE)/R)
        positive = Cbig > 0
        denominator = np.where(positive, Cbig, 1.)
        vertex=up(Pbig/down(2*denominator))
        peak=up(up(Pbig*Pbig)/down(4*denominator))
        clipped=up(up(Pbig*y0)-down(denominator*down(y0*y0))) if y0>0 else peak
        candidates=np.where(vertex<y0,clipped,peak)
        if lower_radius is not None:
            y1=arb_up(min(uhi.upper(),ONE)/lower_radius)
            vertex_lower=down(Pbig/up(2*denominator))
            square=np.where(positive,down(y1*y1),up(y1*y1))
            clipped_at_upper=up(up(Pbig*y1)-down(Cbig*square))
            candidates=np.where((vertex_lower>y1)|(~positive),clipped_at_upper,candidates)
        maximum=np.max(candidates)
        results.append(max(small,arb(float(maximum))))
    return results if MOMENT_ARCS else results[0]

def tail_bound(r_data):
    kmin,kmax,_,_,_,_=r_data
    # The bounded step profile vanishes for u>=4.
    ulo=uhi=arb(4)
    heights=ZERO if MODE_STEPS is None else [ZERO]*N
    _,_,phase,_,W,_=point_quantities(r_data,ulo,uhi,heights,[-1]*N,False,True)
    assert 16*kmin>6
    if RADIAL_ROW is None:
        assert 16*Q>6
        row = enclose(Fraction(39,50))
    else:
        left, right, row, origin = RADIAL_ROW[-1]
        assert left < 4 and right is None and not origin
    tail_coefficient = C if RADIAL_SCHEDULE is None else RADIAL_SCHEDULE[max(RADIAL_SCHEDULE)]
    Cmin=1-diagonal_tail(16*kmin)-tail_coefficient*row-sum(map(abs,W))
    assert Cmin>0,Cmin
    and_phase=sum(abs(a) for a in phase)
    poly=RADIAL_PRICE_POLY if RADIAL_PRICE_POLY is not None else [GAMMA*c-(XI if k==0 else 0) for k,c in enumerate(PHI_POLY)]
    gaussian_mom=moments(ONE, arb(4), None,4*len(PHI_POLY)-3)
    exact=sum(a*b*gaussian_mom[2*(i+j)+1] for i,a in enumerate(poly) for j,b in enumerate(poly))
    return (exact.sqrt()+and_phase*arb(-8).exp())**2/(4*Cmin)



def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--high",action="store_true",help="verify the high-rate local extension")
    args=parser.parse_args()
    if args.high:
        precision=ctx.prec
        ctx.prec=192
        upper_rate=Fraction(41,50)
        verify(laguerre_gram(24,upper_rate),[(Fraction(801,1000),FIRST)],
               Fraction(22,25),Fraction(881,1000),upper_rate,Fraction(4,5))
        ctx.prec=precision
        path=Path(__file__).with_name("three_cell_radial_angular_price_inner_high.json")
        data=json.loads(path.read_text())
        assert [(d["lower_rate"],d["upper_rate"]) for d in data]==[
            ("0.8","0.82"),("0.82","0.835"),("0.835","0.85")]
        constants=[(".881",".801",".015",".011"),(".866",".681",".015",".090"),
                   (".909",".682",".008",".080")]
        for case, (c,tau,radius,reserve) in zip(data,constants):
            assert tuple(Fraction(case[key]) for key in ("c","tau","radius","reserve")) == tuple(map(Fraction,(c,tau,radius,reserve)))
            lo,hi=(Fraction(case[key]) for key in ("lower_rate","upper_rate"))
            verify_case(lo,hi,Fraction(1,1000),300,case)
    else:
        path=Path(__file__).with_name("three_cell_radial_angular_price_inner.json")
        case=json.loads(path.read_text())
        case.update(c="153/200",tau="6781/10000",gamma="8/5",xi="17/50",eta="1/3",
                    radius="1/50",reserve="69/1000")
        verify_case(Fraction(197,250),Fraction(4,5),Fraction(1,2000),200,case)


def verify_case(lo,hi,step,density,case):
    load_case(lo,hi,case)
    radius=enclose(Fraction(case["radius"]))
    reserve=enclose(Fraction(case["reserve"]))
    while lo<hi:
        up=min(lo+step,hi)
        upper=run_test(enclose(lo),enclose(up),radius,density)
        assert upper < -reserve,(lo,up,radius,upper)
        lo=up

def run_test(lo,hi,radius,density,lower_radius=None):
    R=arb(radius)
    if lower_radius is not None:
        lower_radius=arb(lower_radius)
        assert 0<lower_radius<R
    data=gram_data(arb(lo),arb(hi))
    integ=tail_bound(data)
    if MOMENT_ARCS:
        integ=[integ]*(len(MOMENT_ARCS[0])-1)
    heights=STEPS if MODE_STEPS is None else zip(*MODE_STEPS)
    coefficient = C
    for step,(ul,uh,Z) in enumerate(zip(CUTS[:-1],CUTS[1:],heights)):
        if RADIAL_SCHEDULE is not None:
            coefficient = RADIAL_SCHEDULE.get(ul, coefficient)
        count=max(1,(density*(uh-ul)+99)//100)
        for i in range(count):
            ulo=(arb(ul)+arb(uh-ul)*i/count)/100
            uhi=(arb(ul)+arb(uh-ul)*(i+1)/count)/100
            region = [1 if uh <= core else -1 if GAP_TAIL is None or ul >= GAP_TAIL else 0
                      for core in CORE_STEPS]
            radial_step=RADIAL_TEST[step] if RADIAL_TEST else None
            bound=panel_bound(data,ulo,uhi,Z,region,R,lower_radius,coefficient=coefficient,radial_step=radial_step)
            weight=((uhi.erf()-ulo.erf())*PI.sqrt() if uh<=100 else (-ulo**2).exp()-(-uhi**2).exp())
            if MOMENT_ARCS:
                integ=[a+b*weight for a,b in zip(integ,bound,strict=True)]
            else:
                integ+=bound*weight
    if not MOMENT_ARCS:
        upper=(data[3]+integ).upper()
        print(lo,hi,radius,"upper",upper,flush=True)
        return upper
    upper=[(data[3]+v).upper() for v in integ]
    print(lo,hi,radius,"upper",[float(x) for x in upper],flush=True)
    return max(upper)

if __name__=="__main__":
    main()
