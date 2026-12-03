#!/usr/bin/env python3
"""Directed check of the disjoint depth-layer basin and finite price grid."""

from flint import arb, ctx


def check_band(upper, spectral_gap, shallow_depth, middle_depth,
               mismatch_exponent, tail_depth, price_exponent, price_count):
    b, eta, h, H, u = map(arb, (upper, spectral_gap, shallow_depth, middle_depth, tail_depth))
    lower = arb(9) / 10
    phi0 = (2 * arb.pi()).rsqrt()
    D = arb(10)**(-mismatch_exponent)
    assert 0 < h < H and H <= 1 and h <= arb(1)/10000

    # Uniform reflected score lower bound c_H * min(t,H).
    at_H = (lower*H*(2/(1-lower**2)).sqrt()).erf()/4
    c_H = at_H/H
    delta = (1-b)/(1+b)
    p = 1+delta
    K_middle = 3*(b*H**2/(1+b)).exp()*(2*phi0)**(1-delta)
    K_middle /= c_H*(1-b*b).sqrt()*h**delta

    # Compare every far label support to a halfspace of its own mass.
    assert phi0 * (-u**2/2).exp() * u / (1 + u**2) > D
    rare = (1+b)**2 * (2*arb.pi())**(-b/(1+b)) / (1-b*b).sqrt()
    rare *= u**(-b*p) * (1+1/u**2)**p
    K_far = 2*rare/at_H
    deep_squared = (K_middle+K_far)*D**delta

    # Reuse the LW6 shallow strip and alignment estimates in NS6.
    s = (D/lower).sqrt()
    error = (2/h+3)*s + 4*(2/h)**(arb(3)/4)*s.sqrt()
    error += (3+12*h)*s**(arb(1)/3)
    shallow = (2*(1-eta)/(1-20*h)).sqrt()+100*h
    w_shallow = 1-arb(1)/20000
    w_deep = arb(19)/20
    normalized = (shallow**2/w_shallow + deep_squared/w_deep).sqrt()
    normalized += (230*error+18*s**(arb(1)/3))/w_deep.sqrt()
    assert normalized**2 < arb("1.995")
    opposite_endpoint_ratio = arb("0.00015").exp()
    assert normalized**2*opposite_endpoint_ratio < arb("1.996")

    # NS4 needs no explicit local-neighborhood deletion at high prices.
    alpha = b/(2*(1+b))
    K = 2*(2*alpha).exp()/(1-b*b)*120*phi0/(1-4*alpha).sqrt()
    max_price = arb(10)**price_exponent
    assert 102*(K+20)*opposite_endpoint_ratio/(w_deep*max_price**2) < D*D
    assert (arb(53)/50)**price_count/10 > max_price
    print(
        f"Upper rate {upper}, entrance 10^-{mismatch_exponent}, "
        f"weighted ratio {(normalized**2).upper()}, "
        f"price intervals <= {price_count}."
    )


def main():
    ctx.prec = 256
    for case in (
        ("0.91", "0.034", "0.000007", "0.19", 53, "15.3", 57, 2300),
        ("0.95", "0.0194", "0.0000021", "0.181", 108, "22.1", 112, 4470),
    ):
        check_band(*case)


if __name__ == "__main__":
    main()
