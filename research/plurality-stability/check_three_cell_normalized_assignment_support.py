#!/usr/bin/env python3
"""Directed scalar margins for the normalized assignment support reduction."""

from flint import arb, ctx


def a(value):
    return arb(value)


def main():
    ctx.prec = 256
    phi0 = (2 * arb.pi()).rsqrt()
    assert phi0 < a("0.4")
    shallow_weight = 1 - 1 / a(20000)
    deep_weight = a("0.95")
    # Use both endpoints of consecutive price intervals.
    mesh = 1 - (a(3) / 103)**2
    net = (1 - a("0.03")**2 / 2)**2
    tested_ratio = a("1.996")
    assert tested_ratio / (mesh * net) < a("1.999494")

    # Score loss compared pointwise at the two endpoints of a slab.
    assert 5 / (4 * a("0.95") * (1 - a("0.95")**2)) < 15
    slab_ratio = a("0.00015").exp()

    for upper, step, gap, exponent, cutoff in (
        ("0.91", "0.00008", "0.034", 135, 138),
        ("0.95", "0.00005", "0.0194", 260, 264),
    ):
        b, h, eta = map(a, (upper, step, gap))
        d = a(10)**(-exponent)
        s = (d / a("0.9")).sqrt()
        err = (2 / h + 3) * s + 4*(2/h)**(a(3)/4)*s.sqrt()
        err += (3 + 12*h)*s**(1/a(3))
        shallow = (2*(1-eta)/(1-20*h)).sqrt()+100*h
        deep = (5/(2*h))**(1/(1+b))*d**(1/(1+b)-1/a(2))
        normalized = (shallow**2/shallow_weight + deep**2/deep_weight).sqrt()
        normalized += (230*err + 18*s**(1/a(3)))/deep_weight.sqrt()
        local_ratio = normalized**2
        assert local_ratio*slab_ratio < tested_ratio

        # A nonnegative assignment support at penalty lambda implies
        # L# <= (K+20) * slab_ratio / (.95 * lambda^2).
        alpha = b/(2*(1+b))
        K = 2*(2*alpha).exp()/(1-b*b)*120*phi0/(1-4*alpha).sqrt()
        high_penalty = a(10)**cutoff
        assert 102*(K+20)*slab_ratio/(deep_weight*high_penalty**2) < d*d

        # Use the lowest lambda_j >= cutoff or the previous bracket.
        price_ratio = a(53)/50
        count_cap = 5500 if cutoff == 138 else 10480
        assert a("0.1")*price_ratio**count_cap > high_penalty
        hermite_degree = 60 if cutoff == 138 else 110
        residual_compression = b**(hermite_degree + 1)
        assert residual_compression < a("0.0034")
        print("upper", upper, "local weighted ratio", local_ratio.upper(),
              "penalty intervals <=", count_cap, flush=True)

    print("sampled upper bound", (tested_ratio/(mesh*net)).upper(), flush=True)


if __name__ == "__main__":
    main()
