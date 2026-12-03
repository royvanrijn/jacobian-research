"""Directed width-lattice local-angular comparison at seven eighths."""

from flint import arb, ctx


def main():
    ctx.prec = 128
    r = arb(7)/8
    pi = arb.pi()
    m = 7
    d = 1-r*r
    if not (pi/m).cos() > r:
        raise ValueError("The chosen local angular kernel misses the radial drift")
    w = (d/r).sqrt()
    inverse_e = (-arb(1)).exp()
    inner = 2*r*(-2*(1+r)).exp()/d**2
    outer = 2*r*inverse_e/(d**2*m**4)
    width = arb(1)/10**13
    loss = arb(1)/10**18
    upper = (
        8*width + 6*(pi*pi*loss/inner)**(arb(1)/3)
        + 2*pi/w*(pi*pi/2*(loss/outer+m*inverse_e*width)).sqrt()
    )
    if not upper < arb(1)/30000:
        raise ValueError("The directed angular upper bound misses the parity reserve")
    print("Parity defect upper", upper)
    print("Margin to joint-head reserve", arb(1)/30000-upper)


if __name__ == "__main__":
    main()
