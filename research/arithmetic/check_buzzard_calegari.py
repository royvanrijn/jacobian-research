"""Finite controls for BC1. Run with CPython 3.12 and python-flint 0.9.0."""

from math import comb, factorial, prod

from flint import fmpq as Q, fmpq_mat as Matrix, fmpz_mat, fmpz_poly

from check_maeda_projectors import forms, require, valuation


def v(x):
    return valuation(x.numerator)-valuation(x.denominator) if x else float("inf")


def hull(heights):
    vertices = []
    for i, y in enumerate(heights):
        if y == float("inf"):
            continue
        while len(vertices) >= 2:
            a, u = vertices[-2]
            b, w = vertices[-1]
            if (w-u)*(i-b) < (y-w)*(b-a):
                break
            vertices.pop()
        vertices.append((i, y))
    return vertices


def factor(k, i):
    return (2*i+v(factorial(k-8*i))+v(factorial(k-8*i-3))+v(k-12*i-2)
            -v(factorial(k-12*i))-v(factorial(k-6*i-1)))


def predicted(K, e, n):
    heights = [0]
    for i in range(1, n+1):
        increment = (4*i-1+e-(i-1+e)//2
                     + sum(v(K-h) for h in range(2*i+1, 3*i+e))
                     - sum(v(K-h) for h in range((3*i-e)//2+1, 2*i)))
        if K < 1000:
            require(increment == factor(4*K+2*e, i), ("factorial", K, e, i))
        heights.append(heights[-1]+increment)
    return hull(heights)


def choose(a, b):
    if b < 0:
        return 0
    return comb(a, b) if a >= 0 else (-1)**b*comb(b-a-1, b)


def matrix(n, m, entry):
    return Matrix([[entry(i, j) for j in range(1, m+1)] for i in range(1, n+1)])


def core(K, e, n, m):
    def entry(i, j):
        a, b = i+j-K-1, 2*i-j
        return 4**(i+j)//2*(2*choose(a, b)+(1+3*e)*choose(a, b-1))
    return matrix(n, m, entry)


def classical(k):
    K, e = k//4, k//2 % 2
    d = (K-e)//3
    if not d:
        require(k == 14, k)
        return
    fs = forms(4*(K-e), 2*d)
    if e:
        sigma = [0]*(2*d+1)
        for i in range(1, 2*d+1):
            for j in range(i, 2*d+1, i):
                sigma[j] += i**5
        e6 = fmpz_poly([1]+[-504*x for x in sigma[1:]])
        fs = [(f*e6).truncate(2*d+1) for f in fs]
    basis = fmpz_mat([[f[i] for f in fs] for i in range(1, d+1)])
    inv = basis.inv(integer=True)
    U = inv*fmpz_mat([[f[2*i] for f in fs] for i in range(1, d+1)])
    old = inv*fmpz_mat([[0 if i % 2 else f[i//2] for f in fs] for i in range(1, d+1)])
    T = U+2**(k-1)*old
    if k == 12:
        require(T[0, 0] == -24, "Delta")
    actual = hull([v(x) for x in reversed((T.charpoly()).coeffs())])
    require(actual == predicted(K, e, d), ("polygon", k))
    if k == 148:
        require(actual[1:3] == [(1, 3), (3, 21)], "joined slopes")
        corrupt = [int(x) for x in reversed(T.charpoly().coeffs())]
        corrupt[3] *= 2
        require(hull([v(x) for x in corrupt]) != actual, "damaged vertex")
    def columns(i, j):
        a, r = K-e-3*j, i-j
        return Q(4)**r*(choose(a, r)-2*e*choose(a, r-1))
    V = matrix(2*d, d, columns)
    scaled = matrix(d, d, lambda i, j: Q(64)**(j-i)*U[i-1, j-1])
    require(core(K, e, d, 2*d)*V == Matrix(V.tolist()[:d])*scaled, ("U", k))


def rising(a, r, step=1):
    return prod(a+i*step for i in range(r))


def blocks(K, e, n=21):
    """Test a fixed prefix, including all upper columns through 2n."""
    def triangular(i, j, upper):
        r = j-i
        if r <= 0 or (upper and r > i):
            return int(r == 0)
        z = 2*K if upper else K
        h = i if upper else i-K
        end = j if upper != bool(e) else i
        return Q(2**r*rising(h-r+1, 2*r)*rising(3*i+1-z, r-1)*(3*end-z),
                 factorial(r)*rising(2*i+1-K, r)*rising(2*i+1-2*K*upper, r, 2))

    def pivot(i, j):
        if i != j:
            return 0
        return Q(2**(5*i+e-1)*factorial(i)*rising(2*i+1-2*K, i, 2)*
                 rising(2*i+1-K, i-1+e),
                 factorial(2*i)*rising(3*i+1-e-2*K, i-1+e))

    L = matrix(n, n, lambda i, j: triangular(j, i, False))
    R = matrix(n, 2*n, lambda i, j: triangular(i, j, True))
    D = matrix(n, n, pivot)
    C = core(K, e, n, 2*n)
    require(L*D*R == C, ("rational identity", K, e))
    vertices = predicted(K, e, n)
    if K == 2**19+29 and e == 0:
        require((9, 19, 57) in [(a, b, (y-x)//(b-a))
                                for (a, x), (b, y) in zip(vertices, vertices[1:])],
                "nested merger")
    for (a, x), (b, y) in zip(vertices, vertices[1:]):
        slope, rem = divmod(y-x, b-a)
        require(not rem, "integral slope")
        def square(M):
            return Matrix([row[a:b] for row in M.tolist()[a:b]])
        block = square(L)*square(D)*square(R)
        require(v(block.det()) == y-x and min(map(v, block.entries())) >= slope,
                ("block", K, e, a, b))
        for N in (L, R.transpose()):
            below = Matrix([row[a:b] for row in N.tolist()[b:]])
            if below.nrows():
                require(min(map(v, (below*square(N).inv()).entries())) > 0,
                        ("outside", K, e, a, b))


if __name__ == "__main__":
    weights = sorted(set(range(12, 258, 2)) | {260, 264, 384, 386, 512, 516, 520, 576})
    for k in weights:
        classical(k)
    print(f"{len(weights)} classical weights including the empty space at 14")
    for e in (0, 1):
        for t in range(3, 33):
            C = core(t, e, t-1, t-1)
            J = matrix(t-1, t-1, lambda i, j: int(i+j == t))
            require((C+(-1)**e*2**(2*t-1+e)*J).rank() <= (t-e)//3, ("trace", t, e))
        for p in (8, 12, 16, 19, 20):
            for t in (13, 17, 29, 30):
                blocks(2**p+t, e)
    print("60 trace ranks and 40 rational 21-by-42 factorizations with block bounds")
