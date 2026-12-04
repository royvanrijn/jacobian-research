"""Replay the mixed exceptional-width guards on the certified width-cube band."""

from flint import arb, ctx, fmpq as Q

ctx.prec = 100


def check_mixed_row():
    pi = arb.pi()
    alpha = 1 - pi*pi/192
    s = (pi/2).sqrt()
    lo, hi = Q(8985, 10000), Q(9028, 10000)
    eps = Q(1, 4000)
    q0 = Q(4, 10**6)
    a = alpha*lo
    A = 1+a*a
    b = Q(79, 100)
    L = Q(28)
    z = pi*pi/50
    assert Q(51, 100)*(1-z)*(-z).exp() > arb(1)/3
    assert 1-(-arb(4)*lo*lo).exp() > Q(19, 20)
    k = 2*lo
    assert k*k/(1+k*k+k)>Q(49, 100)
    assert (-arb(1)/2).exp() > Q(3, 5)
    assert Q(19, 20)*Q(7, 10)*Q(3, 5)/3 > Q(1, 8)
    assert 2*hi/a < 3 and a*s > 1 and lo*s > 1
    assert arb(3).sqrt()*740*q0 + 3*arb(2).sqrt() < Q(43, 10)
    assert arb(6).sqrt()*740*q0 + 4*arb(2).sqrt() < Q(57, 10)
    assert lo/(4*q0) > 3+6*hi*q0*q0+5*Q(43,10)**2/(8*eps)+4*Q(57,10)**2+Q(740**2,2)*q0*q0
    assert (eps/10)*Q(5,16)>Q(1,200)**2/4
    assert (eps/20)*Q(5,16)>Q(1,300)**2/4
    assert arb(2)*arb(4).exp() < 110
    assert arb(hi*hi*4).exp() < 28
    assert arb(hi*4).exp() < 39
    assert 2*arb(110).sqrt()+arb(28).sqrt() < 27
    assert 27**2*Q(3,10**8) < Q(1,200)**2
    assert 39*Q(3,1000) < Q(1,8)
    k = (1-hi)**2
    assert 8*(-arb(k)*35**2/2).exp()/(k*35) < Q(1,8)
    assert (-pi*pi/32).exp() > Q(7,10)
    assert 1-alpha > Q(1,20)
    assert arb(101).sqrt()*(-arb(5)).exp() < Q(1,10)
    assert lo*b*L*L > 100 and b+1/(L*L) < lo
    assert b*b/(hi*b+1/(L*L)) > Q(81,100)
    assert (1/b-lo)*2 < 1 and lo*b*Q(36,25)>1
    assert Q(6,5)*arb(1).exp() < 4 and 1/(b*L) < 1
    gamma = hi/b-1/(2*b*b)
    assert a*a/2-gamma>Q(21,1000)
    assert (-arb(Q(21,1000))*(b*L)*(b*L)).exp()/(b*L) < eps/100
    assert 3/(lo*s)*arb(2*hi*hi).exp() < 20
    assert 2*hi*hi/(1+hi*hi)-A/2 < Q(1,25)
    assert b-4*lo/(1+hi*hi)**2 < 0
    assert Q(1,2)+hi*b-b*b/2-2*hi*hi/(1+hi*hi) > Q(3,1000)
    g=arb(Q(3,1000))
    assert pi.sqrt()/(4*g*g.sqrt()) < 3000
    assert 20*(28*arb(32).exp()+3000) < 5*10**16
    assert 2*arb(Q(5*10**16,10**23)).sqrt()+arb(Q(20,10**23)).sqrt() < Q(1,300)
    assert Q(20,10**23) < Q(1,8)
    print("EW1–EW3 and strengthened tail-row guards pass")


def check_full_tail():
    hi = Q(9028, 10000)
    X = Q(100)
    eta = Q(3, 1000)
    beta_for_y = Q(79, 100)*hi - Q(79, 100)**2/2

    # First compact-y strip. For y<=28 complete in x. Its center is at
    # most 28, the exponent coefficient in y is <1/25 and 1+r^2>1.8.
    a0 = 560*arb(32).exp()*(-arb(Q(9,10))*(X-28)**2).exp()/(Q(18,10)*(X-28))

    # For y>=28 complete in y. The centered Gaussian factor's zeroth
    # moment is <2 and its variance is <1. Its center is <(11/10)*x.
    # The resulting row is bounded by 3(1+x^2)*exp(-eta*x^2).
    assert 2*hi/(1+2*beta_for_y) < Q(11,10)
    assert (arb.pi()/(arb(Q(89,100)))).sqrt() < 2
    tail_a = (1 + X*X)/(2*eta*X) + 1/(4*eta*eta*X)
    a1 = 60*(-arb(eta)*X*X).exp()*tail_a

    # Add arbitrary exceptional tail to up to 3e-9 length in [q0,2].
    length = Q(3, 10**9)
    M_compact = 3*length
    A2 = arb(110*M_compact) + a0 + a1
    frac = 1-hi*hi
    J2 = arb(28*M_compact) + 20*(-arb(frac)*X*X/2).exp()/(frac*X)
    q = (1-hi)**2
    C = arb(20*length) + 20*(-arb(q)*X*X/2).exp()/(q*X)
    assert C < Q(1,8)
    assert 2*A2.sqrt()+J2.sqrt() < Q(1,300)
    print("Whole outer tail plus compact exceptions", A2, J2, C)


def check_relative_balance():
    rhi = Q(91,100)
    L_max = Q(18,1000)
    A_bound = Q(17,10)
    shift = 2*rhi*L_max

    # Global good probe weight prefactor <1, by the already replayed
    # (a*sqrt(pi/2)) > 1. Complete square and extend y to R.
    yy_integral = 2*(1/A_bound+(shift/A_bound)**2)*arb(shift**2/(2*A_bound)).exp()
    assert yy_integral < Q(6,5)
    assert rhi*rhi*Q(6,5) < 1

    for L, mass_ratio in [(Q(15,1000),Q(1,2500)),(L_max,Q(0))]:
        A = arb(L).sqrt()*L
        Z = L*L*arb(3*L).sqrt()
        C = 3*arb(L)**3+(arb(mass_ratio)+Z)**2
        assert (arb(rhi)*L*L).exp() * rhi < 1
        assert (arb(rhi*rhi)*L*L/2).exp()*rhi*rhi/2 < 1
        assert C < Q(1,8)
        assert 2*A+3*mass_ratio+2*Z < Q(1,200)
        print("relative mass cutoff", float(L), "mixed coefficient", 2*A+3*mass_ratio+2*Z)


if __name__ == "__main__":
    check_mixed_row()
    check_full_tail()
    check_relative_balance()
