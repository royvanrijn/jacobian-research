"""Finite controls for EM2. CPython 3.12.3, python-flint 0.9.0."""
from fractions import Fraction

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


if __name__ == "__main__":
    for m in range(1, 8):
        for n in (2**m, 2**m-1):
            if n == 1:
                continue
            limits = (m, m+int(n % 2 == 0))
            for e, end in enumerate(limits):
                cuts(n, e, end)
            print(f"N={n} cuts passed, transposition orbit size={generators(n, limits)}")
    faces(0, 3)
    faces(1, 4)
