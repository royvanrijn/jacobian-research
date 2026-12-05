"""Directed first-Hermite comparison for the balanced arc-fragmentation example."""

from flint import arb, ctx


def main():
    ctx.prec = 128
    pi = arb.pi()
    split = (arb(19)/15).log()
    root = split.sqrt()
    m0 = pi.sqrt()*root.erf()/2-root*(-split).exp()
    m1 = pi.sqrt()/2-m0
    inner, outer = arb(1)/12, arb(2)/5
    a = m0*inner.sin_pi()/pi
    b = m1*outer.sin_pi()/pi

    def first_energy(inner_offset):
        real = a*inner_offset.cos_pi()+b*outer.cos_pi()
        imag = a*inner_offset.sin_pi()+b*outer.sin_pi()
        return 12*real**2+4*imag**2

    consecutive = first_energy(inner)
    fragmented = first_energy(arb(1)/6)
    assert fragmented-consecutive > arb(7)/5000
    print("Consecutive first energy",consecutive,flush=True)
    print("Fragmented first energy",fragmented,flush=True)
    print("First-energy gain",fragmented-consecutive,"> 7/5000",flush=True)


if __name__=="__main__":
    main()
