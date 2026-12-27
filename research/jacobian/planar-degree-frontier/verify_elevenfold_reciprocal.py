"""Five lifts and their second moments for the elevenfold (15,45) face."""

from sympy import Poly, Symbol, isprime
from sympy.polys.agca.extensions import MonogenicFiniteExtension

P = 1_000_003
x = Symbol("x")
F = MonogenicFiniteExtension(Poly(x**2 - 77961 * x - 173623, x, modulus=P))


def representatives():
    """The entries are a_2 through a_7, with a_0=a_1=b_0=1."""
    yield (468856, 134906, -251495, -249423, -193427, -87861)
    yield (-408782, -442722, 332056, -405959, 97036, -226205)
    yield (-232645, -147903, 317967, 33190, -337815, 262338)
    for h in (F.generator, 77961 - F.generator):
        yield (
            313359 - 98891 * h,
            470735 * h + 152769,
            139908 * h + 457165,
            69619 - 393629 * h,
            350793 * h - 200202,
            59255 * h + 434805,
        )


def determinant(rows):
    a = [row.copy() for row in rows]
    det = F.one
    for i in range(len(a)):
        j = next((k for k in range(i, len(a)) if a[k][i]), None)
        if j is None:
            return F.zero
        if j != i:
            a[i], a[j] = a[j], a[i]
            det = -det
        det *= a[i][i]
        for j in range(i + 1, len(a)):
            q = a[j][i] / a[i][i]
            for k in range(i, len(a)):
                a[j][k] -= q * a[i][k]
    return det


def leading(row):
    """Solve for B. Test all equations and their full 17 by 17 Jacobian."""
    a = [F.one, F.one] + [F.convert(v) for v in row]
    b = [F.one]
    for k in range(1, 12):
        b.append(
            sum((5 * i - 2 * k + 1) * a[i] * b[k - i] for i in range(1, min(7, k) + 1))
            / (2 * k - 1)
        )
    assert a[7] and b[11]
    matrix = []
    for k in range(1, 19):
        deriv = [F.zero] * 17
        total = F.zero
        for i in range(max(0, k - 11), min(k, 7) + 1):
            j = k - i
            c = 3 * i - 2 * j + 1
            total += c * a[i] * b[j]
            if i >= 2:
                deriv[i - 2] = c * b[j]
            if j:
                deriv[j + 5] = c * a[i]
        assert total == F.zero
        if k <= 17:
            matrix.append(deriv)
        else:
            assert not any(deriv)
    assert determinant(matrix)
    return a, b


def moment(a, b):
    """Trace multiplication by B^2 using monomial reductions modulo A."""

    def shift(v):
        q = v[-1] / a[-1]
        return [t - q * c for t, c in zip([F.zero] + v[:-1], a[:-1], strict=True)]

    degree = len(a) - 1
    v = [F.one] + [F.zero] * (degree - 1)
    columns = []
    for i in range(degree):
        w = [F.zero] * degree
        for c in reversed(b):
            w = [u + c * t for u, t in zip(shift(w), v, strict=True)]
        columns.append(w)
        v = shift(v)
    return 1 + 3 * sum(
        columns[i][j] * columns[j][i] for i in range(degree) for j in range(degree)
    )


def five_lifts():
    assert isprime(P) and F.modulus.is_irreducible
    assert moment([F.one, F.one], [F.one, F.one]) == F.one
    assert moment([F.one, F.zero, F.one], [F.one, F.one]) == F.one
    assert determinant([[F.one, F.one], [F.one, F.one]]) == F.zero
    seen = []
    for row in representatives():
        a, b = leading(row)
        assert a[-1] not in seen
        seen.append(a[-1])
        m = moment(a, b)
        assert m
        print("a7 =", a[-1], "second moment =", m)
    assert len(seen) == 5


if __name__ == "__main__":
    five_lifts()
