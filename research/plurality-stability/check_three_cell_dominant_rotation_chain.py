"""Directed all-order comparison for a narrow range of dominant widths."""
from flint import arb, ctx, fmpq as Q
from check_three_cell_half_binary_rotation_chain import real, theta_switch_lower
from check_three_cell_half_binary_radial_comparison import _verify_radial_ranges


def mask_constraints(lo,hi,ranges):
    tolerance=Q(1,4000)
    upper=(Q(1,3)+tolerance)/lo
    lower=(Q(1,3)-tolerance-(1-lo))/(hi-(1-lo))
    delta=max(upper-Q(1,3),Q(1,3)-lower)
    var=Q(2,3)-2*delta**2
    caps=[]
    for neg,pos,a,b in ranges:
        x=(neg+abs(a)*delta).upper()
        y=(pos+abs(b)*delta).upper()
        assert x<=2*y and y<=2*x
        caps.append((x*x+y*y+(x-y)**2).upper())
    return var,caps


def angle_tail_coeffs(lo,hi):
    # On a theta interval, replace r*cos(2*pi*x) by its larger endpoint value.
    pi=arb.pi()
    high_r,low_r=real(lo).cos(),real(hi).cos()
    factor=real(hi).sin()**2/real(hi)
    u=arb(0)
    v=arb(0)
    tab={}
    for j in range(499,0,-1):
        a,b=Q(j,1000),Q(j+1,1000)
        cosx=(2*pi*real(a)).cos()
        z=max((high_r*cosx).upper(),(low_r*cosx).upper())
        d=1-z*z
        ell=(factor*(1/d+z*(pi/2+z.asin())/(d*d.sqrt()))).upper()
        u+=ell*real(b*b-a*a)
        v+=ell*real(2*(b-a))
        tab[a]=(u-real(a)*v).upper()
    return tab


def reference_tail_lower(lo,hi):
    pi=arb.pi()
    high_r,low_r=real(lo).cos(),real(hi).cos()
    factor=real(lo).sin()**2/real(lo)
    total=arb(0)
    for j in range(333,500):
        a,b=max(Q(1,3),Q(j,1000)),Q(j+1,1000)
        cosx=(2*pi*real(b)).cos()
        z=min((high_r*cosx).lower(),(low_r*cosx).lower())
        d=1-z*z
        ell=(factor*(1/d+z*(pi/2+z.asin())/(d*d.sqrt()))).lower()
        assert ell>0
        total+=ell*real((b-Q(1,3))**2-(a-Q(1,3))**2)
    return total.lower()


def run(ranges):
    # Test on overlapping amplitude bands. Bands of diameter .03 cover
    # every interval of dominant widths of diameter at most .025.
    bands=[]
    for j in range(160,200):
        a,b=Q(j,200),min(Q(j+6,200),Q(1))
        var,caps=mask_constraints(a,b,ranges)
        bands.append((a,b,var,caps))
    least=arb(1)
    worst=None
    theta_l=Q(1,50)
    # Near one, use the integrable unconditional angular bound FP5.
    for a,b,var,caps in bands:
        t=1-b
        k=theta_switch_lower(Q(0),theta_l,var,caps)
        if t==0:
            up=3/(2*arb.pi())
        else:
            tail=min((1/(2*arb.pi())).upper(),real(2*theta_l/15*(1/(2*t)-2+2*t)).upper())
            up=1/(2*arb.pi())+2*tail
        margin=real((2*a-1)**2)*k-up
        if margin.lower()<least:
            least=margin.lower()
            worst=(a,b,Q(0),theta_l)
    print("Near one",least.str(10),worst,flush=True)
    for j in range(40,940):
        lo,hi=Q(j,2000),Q(j+1,2000)
        tails=angle_tail_coeffs(lo,hi)
        reference=reference_tail_lower(lo,hi)
        for a,b,var,caps in bands:
            t=1-b
            k=theta_switch_lower(lo,hi,var,caps)
            tail=(1/(2*arb.pi())).upper() if t==0 else min((1/(2*arb.pi())).upper(),tails[t])
            up=1/(2*arb.pi())+2*tail-3*reference
            margin=real((2*a-1)**2)*k-up
            if margin.lower()<least:
                least=margin.lower()
                worst=(a,b,lo,hi)
    print("Dominant comparison",least.str(10),worst,flush=True)
    assert least>real(Q(1,1000))


def attained_example():
    from fractions import Fraction
    from check_three_cell_d900_two_end_trace_0920 import (
        A, PACKET, TT_ETA, TT_GATE, TT_HEAD, TT_LAMBDA, gate,
        lower_debit, metrics, step_profile, weights_from_ref,
    )
    ctx.prec = 220
    p = []
    palettes = ((Fraction(4,5), Fraction(1,5), Fraction(0)),
                (Fraction(83,100), Fraction(1,10), Fraction(7,100)))
    for j in range(3):
        for k, base in enumerate(palettes):
            widths = tuple(base[(2-j+i) % 3] for i in range(3))
            p.append((Fraction(2*j+k,6), Fraction(2*j+k+1,6), widths,widths))
    assert all(sum((b-a)*widths[i] for a,b,widths,_ in p)==Fraction(1,3)
               for i in range(3))
    assert all(Fraction(4,5) <= max(widths) <= Fraction(83,100) for a,b,widths,_ in p)
    trace, head = metrics(p)
    x,y = head[:2]
    assert A(Fraction(22866,100000)) < x < A(Fraction(22867,100000))
    assert A(Fraction(9283,100000)) < y < A(Fraction(9284,100000))
    assert gate(trace,head,TT_ETA,TT_LAMBDA,TT_GATE,TT_HEAD) > A(Fraction(155,100))
    for record in PACKET["cases"]:
        ends,widths = step_profile(record["anchor"])
        reference = [(a,b,w,w) for a,b,w in zip(ends[:-1],ends[1:],widths,strict=True)]
        row,kernel = weights_from_ref(reference)
        debit = lower_debit(p,reference,row,kernel)
        score = gate(trace,head,record["head_prices"],record["lambda"],
                     record["trace_threshold"],tuple(map(Fraction,record["head_center"])))
        assert score-debit > A(Fraction(69,100))
    print("Attained alternating dominant widths outside TT1 and TE1, ordered first head",
          x.str(9),y.str(9),flush=True)


if __name__=="__main__":
    ctx.prec=96
    run(_verify_radial_ranges())
    attained_example()
