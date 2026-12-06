
"""Directed comparison of common and label-specific angular extraction."""

from fractions import Fraction

from flint import arb, arb_mat, ctx


def rational(value):
    value = Fraction(value)
    return arb(value.numerator)/value.denominator


def extrema(values, select):
    return select(x.lower() for x in values).union(select(x.upper() for x in values))


def tradeoff(cosine, other):
    interior = extrema((other/cosine*(1-cosine**2),
                        cosine/other*(1-other**2)), max)
    alpha, beta = tuple(extrema((2*(1+x), (1-x**2)/x), min)
                        for x in (cosine, other))
    s, t = (1-cosine)/alpha, (1-other)/beta
    same_side = extrema((alpha*other, beta*cosine, (1-cosine*other)/(s+t-s*t)), max)
    return extrema((interior, same_side), min)


def cap_gram(caps, basis):
    squares = tuple(x**2 for x in caps)
    full = arb_mat([[squares[i] if i == j else
                     (squares[3-i-j]-squares[i]-squares[j])/2
                     for j in range(3)] for i in range(3)])
    return basis*full*basis.transpose()


def cap_coefficients(matrix):
    x, y, z = matrix[0, 0], matrix[0, 1], matrix[1, 1]
    return x+arb(3).sqrt()*y, x-arb(3).sqrt()*y, (3*z-x)/2



def transport(left, right):
    root_det = (left.det()*right.det()).sqrt()
    product = left*right
    value = (product[0, 0]+product[1, 1]+2*root_det).sqrt()
    return value, (right+root_det*left.inv())/value

def pairing(first, second, weights, basis):
    left, right = cap_gram(first, basis), cap_gram(second, basis)
    assert left.det() > 0 and right.det() > 0
    multiplier = basis*arb_mat([[weights[i] if i == j else arb(0)
                                 for j in range(3)] for i in range(3)])*basis.transpose()
    transformed = multiplier*right*multiplier
    value, attainer = transport(left, transformed)
    dual = multiplier*attainer.inv()*multiplier
    coefficients = cap_coefficients(attainer)+cap_coefficients(dual)
    assert all(coefficient > 0 for coefficient in coefficients)
    return value


def shared_gram_path(basis):
    rows = (("5/12", "5/12", "1/6"), ("1/6", "1/3", "1/2"))
    first, second = tuple(tuple(rational(x).sin_pi()/arb.pi() for x in row) for row in rows)
    left, middle = cap_gram(first, basis), cap_gram(second, basis)
    value, X = transport(left, middle)
    identity = arb_mat([[1, 0], [0, 1]])
    assert all(x > 0 for matrix in (X, X.inv()+identity, identity)
               for x in cap_coefficients(matrix))
    partial = (second[0], second[1], rational("4/5").sqrt()*second[2])
    assert abs(partial[0]-partial[1]) < partial[2] < sum(partial[:2])
    reduced = cap_gram(partial, basis)
    assert reduced.det() > 0
    independent, _ = transport(left, reduced)
    gap = independent-value
    assert gap > rational(".0008958")
    print("minimum three-slice loss beyond independent pairings", float(gap.lower()))


def main():
    ctx.prec = 290
    p = tuple(Fraction(x) for x in (".40", ".33", ".27"))
    q = tuple(Fraction(2, 3)-x for x in p)
    assert sum(p) == sum(q) == 1
    assert all(0 < x < Fraction(1, 2) for x in p+q)
    # One cross-ring pair of the balanced radial profile at rate .920.
    rate, inner = map(rational, (".920", ".60"))
    angular_strength = arb(8)
    outer = (angular_strength*(1-rate**2)/(2*rate))**2/inner
    assert inner < arb(2).log() < outer
    first, second = tuple(tuple(rational(x).sin_pi()/arb.pi() for x in row) for row in (p, q))
    ratios = tuple(tradeoff(rational(x).cos_pi(), rational(y).cos_pi())
                   for x, y in zip(p, q, strict=True))
    assert all(0 < x < 4 for x in ratios)
    weights = tuple(angular_strength*(-angular_strength*x/4).exp() for x in ratios)
    basis = arb_mat([[1/arb(2).sqrt(), -1/arb(2).sqrt(), arb(0)],
                     [1/arb(6).sqrt(), 1/arb(6).sqrt(), -2/arb(6).sqrt()]])
    common_weight = extrema(weights, min)
    uniform = common_weight*(sum(x*y for x, y in zip(first, second, strict=True))-
                             pairing(first, second, (arb(1),)*3, basis))
    separate = (sum(w*x*y for w, x, y in zip(weights, first, second, strict=True))-
                pairing(first, second, weights, basis))
    assert rational(".00099515") < uniform < rational(".00099516")
    assert rational(".00226296") < separate < rational(".00226297")
    assert separate > rational("2.2739")*uniform
    print("common loss", float(uniform), "label-specific loss", float(separate),
          "ratio", float(separate/uniform))
    shared_gram_path(basis)


if __name__ == "__main__":
    main()
