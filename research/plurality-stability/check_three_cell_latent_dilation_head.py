'''Directed radial head and off-contact probe constants for VM8–VM9.'''

from fractions import Fraction

from flint import arb, ctx

from check_three_cell_cyclic_radial_head import physical_probes


def dot(left, right):
    return sum(a*b for a, b in zip(left, right, strict=True))


def positive_definite(matrix):
    a, b = matrix[0]
    c = matrix[1][1]
    return a > 0 and a*c > b*b


def gram(vectors):
    return [[dot(a, b) for b in vectors] for a in vectors]


def ball(number):
    return arb(number.numerator)/number.denominator


def quadratic_inverse(matrix, vector):
    a, b = matrix[0]
    c = matrix[1][1]
    x, y = vector
    return (c*x*x-2*b*x*y+a*y*y)/(a*c-b*b)


def lifted_probe(coefficients):
    values = [0]*len(coefficients)
    remainder = 0
    for j in range(len(coefficients)-1, -1, -1):
        remainder = coefficients[j]/(j+1)-remainder
        values[j] = remainder
    return values


def verify_band(probes):
    """Check the radial charge on a complete dyadic cover of [.90,.91]."""
    ctx.prec = 220
    coefficients = [[ball(value) for value in probe] for probe in probes]
    lower_coefficient = ball(Fraction(97, 10))

    def visit(lower, upper, depth):
        rate = ball(lower).union(ball(upper))
        inverse_rate = 1/rate
        smoothed_probes = [
            [value*inverse_rate**degree for degree, value in enumerate(probe, 1)]
            for probe in coefficients
        ]
        original = gram(smoothed_probes)
        lifted = gram([lifted_probe(row) for row in smoothed_probes])
        factor = 2*(rate+inverse_rate)
        test = [
            [factor*original[i][j]-lower_coefficient*lifted[i][j] for j in range(2)]
            for i in range(2)
        ]
        if positive_definite(test):
            return 1, depth
        assert depth < 16, (lower, upper)
        middle = (lower+upper)/2
        left_count, left_depth = visit(lower, middle, depth+1)
        right_count, right_depth = visit(middle, upper, depth+1)
        return left_count+right_count, max(left_depth, right_depth)

    count, depth = visit(Fraction(9, 10), Fraction(91, 100), 0)
    print("minimum head charge >9.7 times CH energy throughout [.90,.91]",
          "dyadic intervals", count, "max depth", depth)


def main():
    rate = Fraction(181, 200)
    kappa = rate+1/rate
    probes = physical_probes()
    projections = [
        [value/rate**j for j, value in enumerate(probe, 1)]
        for probe in probes
    ]
    n = len(projections[0])
    original = gram(projections)
    lifted = gram([lifted_probe(row) for row in projections])
    assert positive_definite(lifted)
    assert positive_definite(
        [[2*kappa*original[i][j]-Fraction(995, 100)*lifted[i][j]
          for j in range(2)] for i in range(2)]
    )

    def head_pair(g, h):
        g = [j*value for j, value in enumerate(g, 1)]
        h = [j*value for j, value in enumerate(h, 1)]
        return 8*dot(g, h)-2*kappa*(dot(g[:-1], h[1:])+dot(g[1:], h[:-1]))

    head = [[head_pair(g, h) for h in projections] for g in projections]
    assert positive_definite(
        [[Fraction(373, 100)*original[i][j]-head[i][j]
          for j in range(2)] for i in range(2)]
    )

    ctx.prec = 256
    cutoff = 150
    x = -(arb(2)/3).log()
    laguerres = [arb(1), 1-x]
    for j in range(1, cutoff):
        laguerres.append(((2*j+1-x)*laguerres[-1]-j*laguerres[-2])/(j+1))

    h = [arb(15)/100*ball(rate)**j*(laguerres[j-1]-laguerres[j])
         for j in range(1, cutoff+1)]
    beta = [dot([ball(x) for x in g], h[:n]) for g in projections]
    c = arb(3)/2*quadratic_inverse(
        [[ball(x) for x in row] for row in original], beta)
    charge = 3*ball(kappa)*quadratic_inverse(
        [[ball(x) for x in row] for row in lifted], beta)
    z = [j*value for j, value in enumerate(h, 1)]
    radial = arb(3)/2*(8*dot(z, z)-4*ball(kappa)*dot(z[:-1], z[1:]))
    fast = arb(6)*(2+ball(kappa))*dot(z, z)
    norm_sq = arb("0.016875")
    assert Fraction(cutoff+1, cutoff)*rate < 1

    tail_bound = norm_sq*ball(rate)**(2*cutoff)*(
        4*(2+ball(kappa))*(cutoff+1)**2*ball(rate)**2
        +2*ball(kappa)*(cutoff**2+(cutoff+1)**2*ball(rate)**2)
    )
    assert radial-tail_bound > arb(".02901")
    assert radial+tail_bound < arb(".02903")
    assert charge > arb(".5262")
    assert c > arb(".009028")
    print("minimum all-direction head charge relative to CH energy: >9.95")
    print("maximum signed form on the CH head span: <3.73")
    print("inner-wide radial CH energy", c, "subtracted charge", charge)
    print("radial dilation", radial, "tail error", tail_bound, "crude head", fast)
    verify_band(probes)


if __name__ == "__main__":
    main()
