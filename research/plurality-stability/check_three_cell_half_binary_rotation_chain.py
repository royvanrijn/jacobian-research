"""Directed comparison near every half-binary palette, regardless of radius order."""

from flint import arb, ctx, fmpq as Q
from check_three_cell_half_binary_radial_comparison import _verify_radial_ranges


def real(v):
    return arb(Q(v.numerator, v.denominator))


def mask_constraints(eta, epsilon, ranges):
    # Also allow a small mass error of the comparison profile.
    tolerance = Q(1,4000)
    lo = 1 - (Q(1,3)+tolerance) / (Q(1, 2) - eta)
    hi = ((Q(1, 2) + eta) - Q(1, 3) + tolerance) / (Q(1, 2) + eta - epsilon)
    delta = max(Q(1, 3) - lo, hi - Q(1, 3))
    variance = Q(2, 3) - 2*delta**2
    caps = []
    for neg, pos, a, b in ranges:
        x = (neg + abs(a)*delta).upper()
        y = (pos + abs(b)*delta).upper()
        assert x <= 2*y and y <= 2*x
        caps.append((x*x + y*y + (x-y)**2).upper())
    return variance, caps


def switch_lower(u0, u1, variance, caps):
    # For q steps, divide the endpoint disagreement by q*theta.
    # An upper endpoint correlation is cos(u0), since q*theta>=u0.
    x = real(u0).cos()**2
    values = []
    for j in range(1, len(caps)+1):
        v = arb(variance)*(1-x**(j+1))
        v -= sum(caps[k-1]*(x**k-x**(j+1)) for k in range(1,j+1))
        values.append(v)
    return max(v.lower() for v in values)/real(u1)


def theta_switch_lower(lo, hi, variance, caps):
    # On theta <= .02 choose q nearest .9/theta.
    if lo==0:
        return switch_lower(Q(89,100), Q(91,100),variance,caps).lower()
    values=[switch_lower(q*lo,q*hi,variance,caps).lower()
            for q in range(1, 76) if real(q*hi)<arb.pi()/2]
    return max(values)


def angular(theta_positive, hi, coefficient, first, third):
    # Use conditional von Mises coefficient lower bounds on both radii >= sqrt(b*theta).
    # I_1/I_0 and I_3/I_0 increase by the Amos factors used as lower approximants.
    # The series lower bound on I_1/I_0 at the threshold is also valid by its monotonicity.
    # Each chi increment supplies a layer only above the associated radius threshold.
    pi=arb.pi()
    k=real(hi).cos()/real(hi)
    total=arb(0)
    prev1=prev3=arb(0)
    for j in range(1, 61):
        b=Q(j,100)
        t=k*real(b)
        w1=t/(arb(1)/2+(t*t+arb(9)/4).sqrt())
        w3=w1
        for n in (1,2):
            w3*=t/(arb(n)+arb(1)/2+(t*t+(arb(n)+arb(3)/2)**2).sqrt())
        w1=max(w1.lower(),(t*(-t*t/4).exp()/2).lower(),prev1)
        w3=max(w3.lower(),prev3)
        lost=real(b) if theta_positive==0 else 2*(1-(-real(b*theta_positive)/2).exp())/real(theta_positive)
        retained=(coefficient-lost).nonnegative_part()
        total+=(2/pi**2)*retained*(first*(w1-prev1)+third*(w3-prev3)/9)
        prev1,prev3=w1,w3
    return total


def test(eta, epsilon, target, ranges):
    pi=arb.pi()
    var, caps=mask_constraints(eta,epsilon,ranges)
    hi0=Q(47,100)
    assert real(hi0).cos() < real(Q(223,250))
    assert 0<=epsilon<=Q(1,12) and epsilon<Q(1,2)-eta and eta<=Q(1,8)
    f=-real(Q(223,250))/(2**arb(Q(1,2)))
    d=1-f*f
    assert 1/d+f*(pi/2+f.asin())/(d*d.sqrt())<arb(Q(1,2))
    first=((pi*real(eta)).cos()-(pi*real(epsilon)).sin())**2
    third=(3*pi*real(eta)).cos()**2
    assert (pi*real(eta)).cos()>(pi*real(epsilon)).sin() and 3*eta<=Q(1,2)
    s0=real(Q(1,2)-eta-epsilon)**2
    grid=[Q(0)]+[Q(j,2000) for j in range(40,941)]
    least=arb(1)
    worst=None
    for lo,hi in zip(grid[:-1],grid[1:]):
        k=theta_switch_lower(lo,hi,var,caps)
        ag=angular(lo,hi,k,first,third)
        upper=1/(2*pi)-(3/(4*pi*pi)-1/(4*pi*arb(3).sqrt()))*real(lo)+real(hi)**3/(16*pi*pi)+real(hi*eta**2)
        margin=s0*k+ag-upper
        if margin.lower()<least:
            least=margin.lower()
            worst=(lo,hi)
    print(eta,epsilon,least.str(12),worst,flush=True)
    assert least>real(target)


def attained_example():
    from fractions import Fraction
    from check_three_cell_d900_two_end_trace_0920 import (
        A, PACKET, TT_ETA, TT_GATE, TT_HEAD, TT_LAMBDA, gate,
        lower_debit, metrics, step_profile, weights_from_ref,
    )
    ctx.prec = 220
    p = []
    palettes = ((Fraction(1,100), Fraction(49,100), Fraction(1,2)),
                (Fraction(1,50), Fraction(49,100), Fraction(49,100)))
    for j in range(3):
        for k, base in enumerate(palettes):
            widths = tuple(base[(i-j) % 3] for i in range(3))
            p.append((Fraction(2*j+k,6), Fraction(2*j+k+1,6), widths,widths))
    assert all(sum((b-a)*widths[i] for a,b,widths,_ in p)==Fraction(1,3)
               for i in range(3))
    assert all(min(widths) <= Fraction(1,50) and
               all(Fraction(12,25) <= w <= Fraction(13,25) for w in sorted(widths)[1:])
               for a,b,widths,_ in p)
    trace, head = metrics(p)
    x,y = head[:2]
    assert A(Fraction(10002,100000)) < x < A(Fraction(10003,100000))
    assert A(Fraction(14633,100000)) < y < A(Fraction(14634,100000))
    assert gate(trace,head,TT_ETA,TT_LAMBDA,TT_GATE,TT_HEAD) > A(Fraction(109,100))
    for record in PACKET["cases"]:
        ends,widths = step_profile(record["anchor"])
        reference = [(a,b,w,w) for a,b,w in zip(ends[:-1],ends[1:],widths,strict=True)]
        row,kernel = weights_from_ref(reference)
        debit = lower_debit(p,reference,row,kernel)
        score = gate(trace,head,record["head_prices"],record["lambda"],
                     record["trace_threshold"],tuple(map(Fraction,record["head_center"])))
        assert score-debit > A(Fraction(53,100))
    print("Attained alternating palettes outside TT1 and TE1, ordered first head",
          x.str(9),y.str(9),flush=True)


if __name__=="__main__":
    ctx.prec=96
    ranges=_verify_radial_ranges()
    for eta,eps,m in ((Q(1,25),Q(0),Q(1,200)),(Q(3,100),Q(1,100),Q(1,200)),(Q(1,50),Q(1,50),Q(1,200))):
        test(eta,eps,m,ranges)
    attained_example()
