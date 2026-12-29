"""Exact controls for adjacent faces at two. CPython 3.12.3, python-flint 0.9.0."""
from fractions import Fraction
from math import comb, inf

from flint import fmpq_poly as Poly, fmpz_mat


def require(ok, *data):
    if not ok:
        raise AssertionError(data)


def v(x):
    a = abs(int(x))
    return (a & -a).bit_length() - 1 if a else inf


def ghost(n, center, depth2):
    """Twice the Gauss heights from the original tents, in the e=1 chart."""
    last = 4*(n+2)
    heights = [0]*(last+1)
    for a in range(2, 6*last+2):
        t, e = divmod(a, 2)
        d = (t-e)//3
        cost = 6 if e == 0 else 8+min(depth2, 2*v(center-t))
        for j in range(d+1, min(last+1, t-1-d)):
            heights[j] += cost*min(j-d, t-1-d-j)
    return heights


def support(heights, left, right):
    delta = heights[right]-heights[left]
    width = right-left
    # Beyond the list, twice the height is at least j(j+1)*3.
    require(3*(len(heights)+1)*width > delta, "ghost tail")
    losses = [width*(h-heights[left])-delta*(j-left)
              for j, h in enumerate(heights)]
    require(min(losses) == 0 and losses.index(0) == left and
            len(losses)-1-losses[::-1].index(0) == right, "cut", left, right)
    return delta  # twice the slope for a singleton


def adjacent(n):
    t = 2*n+1
    depth = 1+v(n*(n+1)*(n+2))
    for s in (2, 2*depth-1):
        h = ghost(n, t, s)
        gap = support(h, n, n+1)-support(h, n-1, n)
        require(gap > 0 and (s == 2 or gap == 2), "gap", n)
    for center, s in [(t, 2*depth), (t, 2*depth+1), (t+2**depth, 2*depth+1)]:
        support(ghost(n, center, s), n-1, n+1)
    return depth


def choose(a, d):
    if d < 0:
        return 0
    return comb(a, d) if a >= 0 else (-1)**d*comb(d-a-1, d)


def core(z, size):
    def entry(i, j):
        a, d = i+j-1-z, 2*i-j
        return 4**(i+j)*(choose(a, d)+2*choose(a, d-1))
    return fmpz_mat([[entry(i, j) for j in range(1, size+1)]
                     for i in range(1, size+1)]).charpoly()


def interpolate(values):
    diffs = []
    while values:
        diffs.append(values[0])
        values = [b-a for a, b in zip(values, values[1:])]
    p = Poly([diffs[-1]])
    for i in range(len(diffs)-2, -1, -1):
        p = diffs[i]+p*Poly([-i, 1])/(i+1)
    return p


def determinant(size):
    # A size-j principal permutation uses degrees at most sum of its indices.
    samples = [core(z, size) for z in range(size*(size+1)//2+1)]
    polys = []
    for j in range(size+1):
        degree = j*(2*size-j+1)//2
        polys.append(interpolate([p[size-j] for p in samples[:degree+1]]))
    control = core(-1, size)
    require(all(p(-1) == control[size-j] for j, p in enumerate(polys)), "interpolation")
    return polys


def initial(p):
    orders = [v(c.numerator)-v(c.denominator) for c in p.coeffs()]
    h = min(orders, default=inf)
    return h, Poly([int(a == h) for a in orders])


def quadratic(a, b, c):
    # Over F2[U] check U^2*a*c = b^2 after Gauss normalization.
    diff = a*c*Poly([0, 0, 1])-b*b
    return bool(a and b and c) and all(int(x) % 2 == 0 for x in diff.coeffs())


def face(n, depth, polys):
    size = len(polys)-1
    z = Poly([2*n+1, 2**depth])
    data = [initial(p(z)) for p in polys]
    heights = [d[0] for d in data]
    m, rem = divmod(heights[n+1]-heights[n-1], 2)
    intercept = heights[n]-m*n
    require(not rem and [j for j, h in enumerate(heights) if h-m*j <= intercept]
            == [n-1, n, n+1] and heights[n-1]-m*(n-1) == intercept,
            "matrix face", n)

    def margin(j):
        return Fraction(15, 4)*(j*(j-1)//2+size+1)-m*j-intercept

    # At depth >= 2 the binomial loss is at most (2i-j)/4.
    # Every omitted minor uses an index > size. First difference is 15j/4-m.
    low = min(margin(j) for j in range(1, (4*m)//15+3))
    require(low > 0, "matrix tail", n, low)
    a, b, c = [row[1] for row in data[n-1:n+2]]
    require(quadratic(a, b, c) and not quadratic(a, b, c+1), "residue", n)
    print(f"n={n}, depth={depth}, slope={m}, tail margin={low}")


if __name__ == "__main__":
    depths = {n: adjacent(n) for n in range(1, 65)}
    print("Ghost cuts at 5 discs per pair for n=1,...,64")
    series = determinant(24)
    for n in range(1, 9):
        face(n, depths[n], series)
