"""Finite controls for EM2 and EM3. CPython 3.12.3, python-flint 0.9.0."""
from fractions import Fraction

from check_buzzard_fields import fourier_square
from check_spectral_two import Poly, determinant, ghost, initial, require, support, v


def edges(n, chart, depth):
    return [h for h in range(2-chart, n, 2) if 1+v(h+chart) == depth]


def cuts(n, chart, limit):
    center = 1-2*chart
    for s in range(-2, 2*limit+1):
        heights = ghost(n, center, s, chart)
        slopes = [b-a for a, b in zip(heights, heights[1:])]
        for h in range(1, n+1):
            gap = slopes[h]-slopes[h-1]
            contact = h % 2 == chart and s >= 2*(1+v(h+chart))
            require(gap >= 0 and (gap == 0) == contact, "pattern", n, chart, s, h)
        paired = slopes[n-1] == slopes[n-2]
        support(heights, n-1-int(paired), n)
        if n % 2 == 0:
            require(paired == (chart == 1 and s == 2*limit), "last rank", n, chart, s)


def generators(n, limits):
    # Check that conjugating a single transposition gives a connected edge graph.
    permutations = []
    seed = None
    for chart, limit in enumerate(limits):
        for depth in range(2, limit+1):
            p = list(range(n+1))
            starts = edges(n, chart, depth)
            for h in starts:
                p[h], p[h+1] = h+1, h
            if len(starts) == 1:
                seed = (starts[0], starts[0]+1)
            permutations.append(p)
    require(seed, "no transposition", n)
    todo, orbit = [seed], {seed}
    while todo:
        a, b = todo.pop()
        for p in permutations:
            edge = tuple(sorted((p[a], p[b])))
            if edge not in orbit:
                todo.append(edge)
                orbit.add(edge)
    require(len(orbit) == n*(n-1)//2, "edge orbit", n)
    return len(orbit)


def residue(a, b, c, new):
    # With Z = center + 2^depth U, the pole of a new pair is at U = 1.
    scale = Poly([1, 0, 1]) if new else Poly([1])
    return bool(a and b and c) and all(int(x) % 2 == 0 for x in (scale*a*c-b*b).coeffs())


def faces(chart, limit):
    size = 24
    polys = determinant(size, chart)
    for depth in range(2, limit+1):
        z = Poly([1-2*chart, 2**depth])
        data = [initial(p(z)) for p in polys]
        heights = [x[0] for x in data]
        for h in range(2-chart, 8, 2):
            first = 1+v(h+chart)
            if first > depth:
                continue
            slope = heights[h]-heights[h-1]
            intercept = heights[h]-slope*h
            require(heights[h+1]-heights[h] == slope and
                    [i for i, t in enumerate(heights) if t <= slope*i+intercept]
                    == [h-1, h, h+1], "face", chart, depth, h)
            # Omitted principal minors, as in EL2. The first difference becomes
            # positive after j = 4*(slope + 1 - chart)/15.
            cost = slope+1-chart
            margin = min(Fraction(15, 4)*(j*(j-1)//2+size+1)-cost*j-intercept
                         for j in range(1, (4*cost)//15+3))
            require(margin > 0, "tail", chart, depth, h, margin)
            a, b, c = [x[1] for x in data[h-1:h+2]]
            new = depth == first
            require(residue(a, b, c, new) and not residue(a, b, c, not new),
                    "wrong quadratic", chart, depth, h)
            print(f"chart={chart} depth={depth} h={h} new={new} margin={margin}")
    return polys


def extension(m, chart, polys=None):
    """Test the extra annulus and compare the entire classical T_2 polynomial."""
    power = 2**m
    n, t, h = power-chart, power+1-2*chart, power//2-chart
    k = 12*n+4+6*chart
    bound = 4*n+chart
    d = (t-chart)//3
    tent = [max(0, min(j-d, t-1-d-j)) for j in range(n+1)]
    base = ghost(n, t, 2*m, chart)
    for depth in (0, 1, 2):
        data = ghost(n, t, 2*m+depth, chart)
        require(data[:n+1] == [x+depth*y for x, y in zip(base, tent)], "tent", k)
        require(support(data, n-1, n) == 2*bound, "last slope", k)
        require(all(y >= data[n]+2*(bound+2)*(j-n)
                    for j, y in enumerate(data) if j > n), "tail", k)
        for i in range(2-chart, n, 2):
            support(data, i-1, i+1)
            require(data[i]*2-data[i-1]-data[i+1] == (2*depth if i == h else 0),
                    "pair", k, i)

    heights = [x//2 for x in data[:n+1]]
    require([2*x for x in heights] == data[:n+1], "integrality", k)
    # precision=k retains the full 2^(k-1) correction. No matrix truncation.
    classical = fourier_square(k, n, k).charpoly()
    coeffs = classical.coeffs()[::-1]
    require([v(c) for c in coeffs] == heights, "classical heights", k)
    if m >= 2:
        # The normalized middle term is twice an odd unit. At x=1 the
        # remaining two terms must cancel mod 4, with higher terms invisible.
        mu = (heights[h+1]-heights[h-1])//2
        orders = [a-mu*i for i, a in enumerate(heights)]
        require([i for i, x in enumerate(orders) if x < min(orders)+2]
                == [h-1, h, h+1] and orders[h] == min(orders)+1, "isolation", k)
        units = [(int(c) >> a) % 4 for c, a in zip(coeffs, heights)]
        require((units[h-1]+units[h+1]) % 4 == 0, "ramified pair", k)
        require((units[h-1]-units[h+1]) % 4 != 0, "wrong sign", k)
        require(heights[h+1]-heights[h-1] == 2*mu, "central slope", k)
    if n <= 16:
        # Only the exceptional middle ordinate is one above the lower hull.
        expected = 2*sum(heights[1:n])+int(m >= 2)
        actual = v(classical.resultant(classical.derivative()))
        require(actual == expected, "discriminant", k, actual, expected)
        print(f"k={k} discriminant valuation={actual}")
    print(f"k={k} N={n} upper slope={bound} classical coefficients passed")

    if polys is None:
        return
    size = len(polys)-1
    # Compare omitted size-j minors with each individual coefficient height.
    margin = min(Fraction(15, 4)*(j*(j-1)//2+size+1)-(1-chart)*j-heights[j]
                 for j in range(1, n+1))
    require(margin >= 2, "mod four tail", k, margin)
    z = Poly([t, 2*power])
    scaled = [p(z)/2**a for p, a in zip(polys, heights)]
    for j, p in enumerate(scaled):
        order, reduction = initial(p)
        require(order == 0 and reduction == Poly([0]*tent[j]+[1]),
                "Gauss monomial", k, j)
    if m >= 2:
        a, b, c = scaled[h-1:h+2]
        require(initial(c+a)[0] >= 2 and initial(c-a)[0] == 1, "determinant", k)
        require(initial(b-Poly([0, 1])*a)[0] >= 1, "trace", k)
    print(f"k={k} Gauss coefficients passed, tail margin={margin}")


if __name__ == "__main__":
    for m in range(1, 8):
        for n in (2**m, 2**m-1):
            if n == 1:
                continue
            limits = (m, m+int(n % 2 == 0))
            for e, end in enumerate(limits):
                cuts(n, e, end)
            print(f"N={n} cuts passed, transposition orbit size={generators(n, limits)}")
    for e in (0, 1):
        coefficients = faces(e, 3+e)
        for m in range(1+e, 8):
            extension(m, e, coefficients if m <= 3 else None)
