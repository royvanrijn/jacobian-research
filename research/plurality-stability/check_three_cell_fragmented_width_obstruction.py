"""Directed finite Hermite comparison of a balanced fragmented log ramp."""

from flint import acb, acb_poly, arb, ctx


def balance_radius(slope):
    width = 2 * arb.pi() / slope
    growth = width.exp()
    def volume(t):
        return (t.gamma_upper(arb(0)) - (t*growth).gamma_upper(arb(0))) / width
    lo, hi = arb(1)/2, arb(3)/4
    assert volume(lo)>arb(1)/3 and volume(hi)<arb(1)/3
    for _ in range(ctx.prec // 2):
        mid = (lo + hi)/2
        value = volume(mid)
        if value > arb(1)/3:
            lo = mid
        elif value < arb(1)/3:
            hi = mid
        else:
            assert False, (mid, value)
    return lo.union(hi), growth


def power_interval(s, beta, cutoff, stop, growth, upper_exponential):
    if beta == 0:
        value = acb(stop.gamma_lower(s) - cutoff.gamma_lower(s))
    else:
        z = acb(s,beta)
        value = (acb(stop).gamma_lower(z) - acb(cutoff).gamma_lower(z)) * \
                acb(0,-beta*cutoff.log()).exp()
    return value, acb(stop**s * upper_exponential) * acb(0,beta*growth.log()).exp()


def profile_moments(m, depth, slope, cutoff, growth):
    s = arb(m)/2 + 1
    stop = cutoff*growth
    floor = cutoff**s * (-cutoff).exp()
    inner = cutoff.gamma_lower(s)
    exp_stop = (-stop).exp()
    arc_beta = -arb(m)*slope/2
    path_beta = arc_beta/2
    integral_arc, stop_arc = power_interval(s,arc_beta,cutoff,stop,growth,exp_stop)
    integral_path, stop_path = power_interval(s,path_beta,cutoff,stop,growth,exp_stop)
    integral_plain, stop_plain = power_interval(s,0,cutoff,stop,growth,exp_stop)
    parity = (-1)**m
    arc, path = [], []
    for _ in range(depth+1):
        inside = inner*(1-parity)
        arc.append(inside + integral_arc - parity*integral_plain)
        path.append(inside + integral_path - parity*integral_path.conjugate())
        inner = s*inner-floor
        integral_arc = acb(s,arc_beta)*integral_arc+floor-stop_arc
        integral_path = acb(s,path_beta)*integral_path+floor-stop_path
        integral_plain = s*integral_plain+floor-stop_plain
        floor *= cutoff
        stop_arc *= stop
        stop_path *= stop
        stop_plain *= stop
        s += 1
    return arc, path


def weights(count, slope):
    cutoff,growth=balance_radius(slope)
    base = [arb(0) for _ in range(count+1)]
    path = [arb(0) for _ in range(count+1)]
    factorial=[1]
    for j in range(1,count+1):
        factorial.append(factorial[-1]*j)
    inv_factorial=[1/arb(a) for a in factorial]
    for m in range(1,count+1):
        depth=(count-m)//2
        arc,split=profile_moments(m,depth,slope,cutoff,growth)
        weights=[(-1)**k*inv_factorial[m+k]*inv_factorial[k] for k in range(depth+1)]
        exp_poly=acb_poly(inv_factorial[:depth+1])
        arc_poly=exp_poly*acb_poly([c*v for c,v in zip(weights,arc)])
        split_poly=exp_poly*acb_poly([c*v for c,v in zip(weights,split)])
        scale=2*arb.pi()*m
        for j in range(depth+1):
            va,wu=arc_poly[j],split_poly[j]
            n=m+2*j
            # The normalizing factorials and arc denominator.
            fac=2*arb(factorial[j]*factorial[j+m])/scale**2
            # Multiplication by 1/i exchanges real and imaginary parts.
            base[n] += fac*(6*(va.imag*va.imag)+2*(va.real*va.real))
            path[n] += fac*(6*(wu.imag*wu.imag)+2*(wu.real*wu.real))
    return base,path,cutoff,growth


def main():
    ctx.prec = 2600
    n=700
    base,path,cutoff,growth=weights(n,arb(5))
    print("Balanced scale t0",cutoff.str(25),flush=True)
    panels=1024
    slope=arb(5)
    second=sum(arb(2*j-1)/panels**2*(-cutoff*(2*arb.pi()*arb(j)/(panels*slope)).exp()).exp() for j in range(1,panels+1))
    mass=arb(5)/6-arb(3)/2*second
    remain=(mass-min(sum(base).lower(),sum(path).lower())).upper()
    assert 0 < remain < arb(".019912")
    print("Nonradial tail mass",remain.str(15),flush=True)

    diff=[a-b for a,b in zip(path,base)]
    least=arb(1)
    for j in range(4000,9950):
        lo,hi=arb(j)/10000,arb(j+1)/10000
        band=lo.union(hi)
        head=arb(0)
        for coeff in reversed(diff):
            head=head*band+coeff
        lower=(head-remain*hi**(n+1)).lower()
        assert lower>arb(".0010753"),(j,lower.str(15))
        least=min(least,lower)
    print("Band gain lower",least.str(15),flush=True)
    eps = arb(1) / 10**5
    tolerance = arb(1) / 10**4
    assert least - 16*eps/3 - 6*tolerance > arb(1) / 2500

    assert (2*cutoff).sqrt() < arb(11)/10
    assert (2*cutoff*growth).sqrt() > 2
    velocity = 5*(1-2*eps)
    density_gain = 1+2*(1+velocity**2).sqrt()-2*(4+velocity**2).sqrt()
    assert density_gain > arb(".42")
    perimeter = arb(".9")*arb(".42")*arb(-2).exp()/(2*arb.pi())-3*eps
    assert perimeter > arb(".008")
    print("Positive-width perimeter gap lower",perimeter.str(15),flush=True)




if __name__=="__main__":
    main()
