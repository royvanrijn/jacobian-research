'''Directed radial head floor for the dilation term of the CPQ bound.'''

from fractions import Fraction
from math import comb, factorial

from flint import arb, ctx

from check_three_cell_cyclic_radial_head import gram_at, physical_probes


def lift_coefficients(probes):
    out = []
    for coefficients in probes:
        running = Fraction(0)
        row = []
        for j in range(len(coefficients), 0, -1):
            running += coefficients[j-1]/j
            row.append(running)
        out.append(tuple(reversed(row)))
    return tuple(out)


def lift_gram_at(rate, rows, beginning):
    weights = tuple(rate**(-2*k) for k in range(len(rows[0])))
    return tuple(
        sum(rows[i][k]*rows[j][k]*weights[k]
            for k in range(beginning, len(weights)))
        for i,j in ((0,0),(0,1),(1,1))
    )


def positive(gram):
    a,b,c = gram
    return a > 0 and a*c > b*b


def ball(value):
    return arb(value.numerator)/value.denominator


def inverse_pair(gram, vector):
    a,b,c = (ball(value) for value in gram)
    x,y = vector
    return (c*x*x-2*b*x*y+a*y*y)/(a*c-b*b)


def check_translation_probe(rate, cutoff, rows, beta, conditional):
    """Check the corrected radial and first-chaos floors on the ring probe."""
    r = ball(rate)
    amplitude = arb(15)/100
    flux = 2*amplitude*cutoff
    count = len(rows[0])
    root_two = arb(2).sqrt()
    gamma = [cutoff.gamma_lower(arb(j)+arb(3)/2) for j in range(count)]
    full = [arb.pi().sqrt()/root_two]
    for k in range(1, count):
        full.append(full[-1]*(arb(k)-arb(1)/2)/k)
    inner = [
        root_two*sum(ball(Fraction((-1)**j*comb(k+1, j+1), factorial(j)))*gamma[j]
                     for j in range(k+1))
        for k in range(count)
    ]
    arc_widths = [arb(1)/3+amplitude, arb(1)/3-amplitude/2]
    sine = [(arb.pi()*width).sin()/arb.pi() for width in arc_widths]
    radial_first = [sine[1]*b+(sine[0]-sine[1])*a for a,b in zip(inner,full,strict=True)]
    translation = flux/radial_first[0]
    q = [translation/2*r**k*value for k,value in enumerate(radial_first)]
    assert q[0].overlaps(flux/2)
    shift = [sum(ball(row[k]/rate**k)*q[k] for k in range(1, count)) for row in rows]
    remaining = [value-ball(row[0])*flux/2-(1-r)*change
                 for row,value,change in zip(rows,beta,shift,strict=True)]
    gram = lift_gram_at(rate, rows, 1)
    corrected = 6*(r*(flux/2)**2+inverse_pair(gram,remaining)
                   +r*(1-r)*sum(value**2 for value in q[1:]))
    assert corrected > arb(".03449") and corrected > conditional

    def angular_second(width):
        pi = arb.pi()
        cuts = [-pi*width, pi*width, pi, 2*pi-pi*width]
        return [
            ((hi-lo)/(4*pi)+((2*hi).sin()-(2*lo).sin())/(8*pi),
             ((2*lo).cos()-(2*hi).cos())/(8*pi))
            for lo,hi in zip(cuts[:-1],cuts[1:],strict=True)
        ]

    inner_second = 2*cutoff.gamma_lower(arb(2))
    outer_second = 2-inner_second
    degree_one = arb(0)
    for i,o in zip(*(angular_second(width) for width in arc_widths),strict=True):
        xx = inner_second*i[0]+outer_second*o[0]-arb(1)/3
        xy = inner_second*i[1]+outer_second*o[1]
        degree_one += r*translation**2*(xx*xx+xy*xy)
    improved = corrected+r*(1-r)*degree_one
    assert improved > arb(".03483")
    print("translated radial floor", corrected, "with first-chaos reserve", improved)


def main():
    probes = physical_probes()
    lift = lift_coefficients(probes)
    assert lift[0][-2]*lift[1][-1] != lift[1][-2]*lift[0][-1]
    lo, hi = Fraction(9,10), Fraction(91,100)
    steps = 100
    for j in range(steps):
        left = lo+(hi-lo)*j/steps
        right = lo+(hi-lo)*(j+1)/steps
        original_lower = gram_at(right, probes)
        lift_upper = lift_gram_at(left, lift, 0)
        assert positive(tuple(4*left*x-Fraction(273,100)*y
                              for x,y in zip(original_lower,lift_upper)))
        lift_upper = lift_gram_at(left, lift, 1)
        assert positive(tuple(4*x-7*y for x,y in zip(original_lower,lift_upper)))

    ctx.prec = 340
    rate = Fraction(181,200)
    x = -(arb(2)/3).log()
    laguerres = [arb(1),1-x]
    for j in range(1,len(probes[0])):
        laguerres.append(((2*j+1-x)*laguerres[-1]-j*laguerres[-2])/(j+1))
    h = [arb(15)/100*ball(rate)**j*(laguerres[j-1]-laguerres[j])
         for j in range(1,len(laguerres))]
    beta = [sum(ball(a/rate**j)*h[j-1] for j,a in enumerate(g,1))
            for g in probes]
    constant = h[0]/ball(rate)
    rem = [value-ball(row[0])*constant for row,value in zip(lift,beta)]
    unconditioned = 6*ball(rate)*inverse_pair(lift_gram_at(rate,lift,0),beta)
    conditioned = 6*ball(rate)*(constant**2+inverse_pair(lift_gram_at(rate,lift,1),rem))
    assert unconditioned > arb(".02837")
    assert conditioned > arb(".03191")
    print("uniform unconditioned floor >2.73 CH energy on [.90,.91]")
    print("uniform zero-flux floor >7 CH energy on [.90,.91]")
    print("inner-wide heads before/after flux conditioning",unconditioned,conditioned)
    check_translation_probe(rate, x, lift, beta, conditioned)


if __name__ == "__main__":
    main()
