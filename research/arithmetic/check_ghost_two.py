"""Finite slope checks for the tame-level-one ghost at 2. CPython 3.12, python-flint 0.9.0."""
from fractions import Fraction as Q
from math import factorial, inf

from flint import fmpq, fmpq_mat, fmpq_poly as Poly


def check(ok, *data):
    if not ok:
        raise AssertionError(data)


def v(n):
    n = abs(int(n))
    return (n & -n).bit_length() - 1 if n else inf


def order(x):
    return v(x.numerator) - v(x.denominator)


# The generator is omega (a primitive cube root of unity) or pi (sqrt 2).
omega, pi = Poly([1, 1, 1]), Poly([-2, 0, 1])


def val(x, f):
    return min(order(x[0]), order(x[1]) + (Q(1, 2) if f == pi else 0))


def ghost(y, f, n):
    # Direct tent multiplicities from the two dimensions, independent of ratios.
    height = 0
    for a in range(2, 6*n + 2):  # k = 2a, larger weights have d >= n
        t, e = divmod(a, 2)
        d = (t-e)//3
        new = t-1-2*d
        mult = min(n-d, d+new-n)
        if mult > 0:
            height += mult * (3 + val(y-a, f))
    return height


def entry(i, j, z, e, f=None):
    # In the basis scaled by x = 4F. For e=0 use the published u_ij
    # (Buzzard-Calegari, math/0503362, section 3, 3S=-z, r=1/6).
    def reduce_poly(p):
        return p % f if f is not None else p

    d = 2*i-j
    if d < 0:
        return Poly(0)
    if not d:
        return Poly(4**i)
    if e == 0:
        p = 3*j-2*z
        for b in range(1, d):
            p = reduce_poly(p*(2*j-i+b-z))
        return p * 2**(6*i-2*j-1) / factorial(d)
    p = Poly(1)
    for b in range(1, d):
        p = reduce_poly(p*(i+j-b-z))
    return reduce_poly(p*(i+j-d-z+2*d)) * 2**(6*i-2*j) / factorial(d)


def charts(h):
    # Multiplication by sqrt(1+16x) in the x=4F basis, over Q[Z].
    root = [fmpq(1)]
    for n in range(1, 2*h):
        root.append(root[-1]*8*(3-2*n)/n)
    z = Poly([0, 1])
    first = {(i, j): entry(i, j, z+fmpq(1, 2), 0)
             for i in range(1, h+1) for j in range(1, 2*i+1)}
    second = {(i, j): entry(i, j, z, 1)
              for i in range(1, h+1) for j in range(1, 2*i+1)}
    for i, j in first:
        left = sum(first[i, k]*root[k-j] for k in range(j, 2*i+1))
        right = sum(second[k, j]*root[i-k] for k in range((j+1)//2, i+1))
        check(left == right, "chart identity", i, j)
    check(first[1, 1] != second[1, 1], "missing basis change")
    print(f"Chart change through {h} rows and {2*h} columns over Q[Z]")


def norm_heights(z, e, f, size):
    # Restrict scalars to Q. Each slope occurs twice, by conjugation.
    m = fmpq_mat(2*size, 2*size)
    for i in range(1, size+1):
        for j in range(1, min(2*i, size)+1):
            u = entry(i, j, z, e, f)
            a, b = 2*i-2, 2*j-2
            m[a, b], m[a+1, b] = u[0], u[1]
            m[a, b+1], m[a+1, b+1] = -f[0]*u[1], u[0]-f[1]*u[1]
    poly = m.charpoly()
    return [order(poly[2*size-i]) for i in range(2*size+1)]


def slopes(heights, bound):
    vertices = []
    for i, h in enumerate(heights):
        if h == inf:
            continue
        while len(vertices) > 1:
            a, u = vertices[-2]
            b, w = vertices[-1]
            if (w-u)*(i-b) < (h-w)*(b-a):
                break
            vertices.pop()
        vertices.append((i, h))
    result = []
    for (a, u), (b, w) in zip(vertices, vertices[1:]):
        slope = Q(w-u, b-a)
        if slope > bound:
            break
        result += [slope]*(b-a)
    return result


def certify(z, e, f, size, bound):
    y = 2*z+e
    check(val(y, f) >= 0, "weight chart")
    # Ghost terms past this range are strictly above bound*n by degree.
    heights = [ghost(y, f, n) for n in range(bound+1)]
    wanted = slopes(heights, bound)
    # Every omitted minor includes an index > size. Check its support
    # inequality at every relevant segment slope and at the cutoff.
    if val(z, f) < 0:
        c, loss = 2, 0
    else:
        p = min(16, int(val(z-z[0], f)) if z[1] else 16)
        check(order(z[0]) >= 0, "center")
        c, loss = 4-Q(1, 2**p), 1

    actual = norm_heights(z, e, f, size)
    doubled = [s for s in wanted for _ in range(2)]
    check(wanted and slopes(actual, bound) == doubled, "slope mismatch", z, e)
    extra = inf
    for slope in sorted(set(wanted + [bound])):
        m = min(h-slope*n for n, h in enumerate(heights))
        check(min(h-slope*n for n, h in enumerate(actual)) == 2*m, "support", z, e)

        def margin(n):
            return c*(n*(n-1)//2+size+1)-(slope+loss)*n-m

        check(margin(bound+2) > margin(bound+1), "tail derivative")
        extra = min(extra, *(margin(n) for n in range(1, bound+2)))
    check(extra > 0, "insufficient truncation", z, extra)
    broken = actual.copy()
    broken[len(doubled)] += 1
    check(slopes(broken, bound) != doubled, "damaged vertex")
    name = "pi" if f == pi else "omega"
    print(f"x={name}, Z={z}, e={e}, H={size}, slopes <= {bound}: {len(wanted)}, margin {extra}")
    return wanted


if __name__ == "__main__":
    charts(16)
    for z, e, f in [(Poly([0, 1])/2, 0, omega), (Poly([0, 1])/2, 1, pi),
                    (Poly([0, 1]), 0, omega), (Poly([1, 1]), 1, pi),
                    (Poly([3, 2]), 1, omega), (Poly([5, 16]), 0, pi),
                    (Poly(3), 1, omega), (Poly(-3), 0, omega)]:
        out = certify(z, e, f, 30, 14)
        if z == Poly(3):
            check(out[:2] == [6, 6], "weight 14")
        if z == Poly(-3):
            check(out[0] == 3, "weight -12")
    for f, exp in [(pi, 18), (omega, 19), (pi, 19)]:
        out = certify(Poly([29, 2**exp]), 0, f, 40, 58)
        middle = [57]*10 if exp == 19 else [Q(113, 2)]*2+[57]*6+[Q(115, 2)]*2
        check(len(out) == 19 and out[9:] == middle, "nested merger", out)
    for f, exp in [(pi, 19), (omega, 20)]:
        out = certify(Poly([29, 2**exp]), 1, f, 40, 59)
        middle = [58]*10 if exp == 20 else [Q(115, 2)]+[58]*8+[Q(117, 2)]
        check(len(out) == 19 and out[9:] == middle, "second chart", out)
