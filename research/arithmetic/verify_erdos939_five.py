"""Exact curve checks for ERDOS_939_FIVE_FULL.md. Requires SymPy and Singular."""
from itertools import combinations, permutations, product
from math import comb
import subprocess

import sympy as sp


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def cost(point):
    return max((0, 24, 20, 15, 15)[m] if m < 5 else 0 for m in point)


def saving(point):
    orders = [m for m in point if m]
    if len(orders) == 1:
        return min(orders[0], 2)
    a, b = orders
    return 3 - (a == b)


def patterns(d):
    """All nonincreasing lists of local rows, up to coordinate permutation."""
    output = set()

    def visit(left, rows, budget, need):
        if sum(left) < need:
            return
        if not any(left):
            output.add(min(tuple(sorted(tuple(row[i] for i in perm) for row in rows))
                           for perm in permutations(range(4))))
            return
        # The highest priority unfinished column must occur in the next row.
        i = next(i for i, t in enumerate(left) if t)
        for a in range(1, left[i]+1):
            for j in range(i, 4):
                for b in ([0] if j == i else range(1, left[j]+1)):
                    row = tuple(a*(k == i) + b*(k == j) for k in range(4))
                    if (rows and row > rows[-1]) or cost(row) > budget:
                        continue
                    visit(tuple(u-v for u, v in zip(left, row)), rows + [row],
                          budget-cost(row), need-saving(row))

    visit((d,)*4, [], 60, d+6)
    return sorted(output, key=lambda a: (len(a), a))


def rank_test(d, model):
    # First three points at infinity, zero and one. Others have parameters p0,p1,...
    pts = sorted(model, key=lambda row: (-sum(row), -max(row)))
    check(len(pts) >= 3, "too few support points")
    params = [f"p{i}" for i in range(len(pts)-3)]
    factors = ["y", "x", "x-y"] + [f"x-{p}*y" for p in params]
    variables = ",".join(params + ["x", "y"])
    code = ['LIB "elim.lib";', f"ring R=0,({variables}),dp;", "option(redSB);",
            f"matrix M[{d+1}][4];"]
    for j in range(4):
        product = "*".join(f"({f})^{r[j]}" for f, r in zip(factors, pts) if r[j])
        g = f"g{j}"
        code += [f"poly {g}={product};"]
        for i in range(d+1):
            code += [f"M[{i+1},{j+1}]=subst(subst({g},x,0),y,1);",
                     f"{g}=({g}-subst({g},x,0))/x;"]
        code += [f'if({g}!=0){{print("coefficient extraction failed");}}']
    code += ["ideal I=std(minor(M,4));"]
    for a, b in combinations(params + ["0", "1"], 2):
        if a != "0":
            code += [f"if(I[1]!=1){{I=sat(I,ideal({a}-{b}));}}"]
    code += ["I=std(I);", "I;", "quit;"]
    proc = subprocess.run(["Singular", "-q"], input="\n".join(code)+"\n",
                          capture_output=True, text=True, check=True)
    check(not proc.stderr, proc.stderr)
    return tuple("".join(map(str, row)) for row in pts), proc.stdout.strip()


def rational_models():
    special = {
        ("0600", "6000", "0003", "0003", "0030", "0030"):
            "I[1]=p0+p1+p2+1\nI[2]=p1*p2+p1+p2+1\nI[3]=p1^2+p2^2-3*p1-3*p2-3\n"
            "I[4]=p2^3-2*p2^2-2*p2+1",
        ("0005", "0050", "0500", "5000", "0011", "1100"):
            "I[1]=p1+p2\nI[2]=p0+3*p2+1\nI[3]=p2^2+3*p2+1",
    }
    for d, total in enumerate((0, 0, 0, 0, 5, 18, 66), start=1):
        choices = patterns(d)
        check(len(choices) == total, (d, len(choices)))
        for model in choices:
            key, result = rank_test(d, model)
            check(result == special.pop(key, "I[1]=1"), (key, result))
    check(not special, "missing special configuration")
    print("Rational contacts through degree 7: 89 patterns, 87 unit ideals, 2 exceptional.")


def weak_orbits(n, sizes):
    # Keep only entries below five at the marked orbits. Bound every other
    # zero separately by two, even when it shares a point with a weak zero.
    rows = [r for r in product(range(5), repeat=4) if 1 <= sum(m > 0 for m in r) <= 2]
    allowed = set()
    for chosen in product(rows, repeat=len(sizes)):
        if sum(l*cost(r) for l, r in zip(sizes, chosen)) > 60:
            continue
        left = [n-sum(l*r[i] for l, r in zip(sizes, chosen)) for i in range(4)]
        if any(m < 5 and m != 0 for m in left):
            continue
        bound = sum(l*saving(r) for l, r in zip(sizes, chosen)) + sum(2*(m//5) for m in left)
        if bound >= n+6:
            allowed.add(tuple(30//(30-cost(r)) for r in chosen))
    return sorted(allowed)


def orbit_table():
    expected = [
        [[], [], [], []],
        [[], [], [], [(2, 2)]],
        [[(2,), (3,)], [], [], []],
        [[(5,)], [(3,)], [], []],
        [[(3,), (5,)], [(2,), (3,)], [(2,)], [(2, 2)]],
        [[(3,), (5,)], [(3,)], [], [(2, 2)]],
        [[], [(2,), (3,)], [], [(2, 2)]],
        [[(2,), (3,), (5,)], [(2,), (3,)], [], [(2, 2)]],
    ]
    for sizes in [(2,), (2, 1), (2, 2)]:
        check(not weak_orbits(8, sizes), sizes)
    for n, result in enumerate(expected, 8):
        got = [weak_orbits(n, sizes) for sizes in [(1,), (3,), (4,), (3, 1)]]
        check(got == result, (n, got))
    print("Weak orbit bounds passed for degrees 8 through 15.")


def degree_ten():
    a, t, A, B, u, v, w = sp.symbols("a t A B u v w")
    cubic = a**3-u*a*a+v*a-w
    power = (1+a*t+(A+B*a-2*a*a)*t*t)**5
    remainder = sp.rem(power, cubic, a)
    coeff = sp.Poly(remainder.expand().coeff(a, 2), t)
    for m in (6, 7, 8):
        ideal = sp.groebner([coeff.nth(i) for i in range(3, 11) if i != m],
                            w, v, u, A, B, order="grevlex", domain=sp.QQ)
        check(ideal.reduce(sp.discriminant(cubic, a))[1] == 0, m)
    print("Degree 10 with one weak point: cubic discriminant vanishes for m=6,7,8.")


def degree_fifteen():
    # Coefficient of a^2 after reduction by a^3-u*a^2+v*a-w.
    a, A, B, C, D, E, u, v, w = sp.symbols("a A B C D E u v w")
    powers = [0, 0, 1]
    for i in range(3, 16):
        powers.append(sp.expand(u*powers[i-1] - v*powers[i-2] + w*powers[i-3]))

    def coefficient(degree):
        form = 0
        for i in range(6):
            for j in range(6-i):
                k, rem = divmod(degree-i-2*j, 3)
                if rem or not 0 <= k <= 5-i-j:
                    continue
                count = comb(5, i)*comb(5-i, j)*comb(5-i-j, k)
                form += count*a**i*(A+B*a-2*a*a)**j*(C+D*a+E*a*a)**k
        return sp.expand(sum(c*powers[l] for (l,), c in sp.Poly(form, a).terms())/5)

    def eliminate(degree, var, slope):
        poly = sp.Poly(coefficient(degree), var)
        check(poly.degree() == 1 and poly.nth(1) == slope, (degree, var))
        return -poly.nth(0)/slope

    E = eliminate(3, E, 1)
    D = eliminate(4, D, 4)
    C = eliminate(5, C, -2)
    equations = {i: sp.Poly(coefficient(i)).clear_denoms()[1].as_expr() for i in range(6, 16)}
    delta = sp.discriminant(a**3-u*a**2+v*a-w, a)
    for m in (8, 9):
        eq = ",".join(str(f) for i, f in equations.items() if i != m)
        code = ['LIB "elim.lib";', 'ring R=0,(w,A,v,u,B),wp(3,2,2,1,1);', 'option(redSB);',
                f"poly delta={delta};", f"ideal I={eq};", "I=std(I);",
                "I=sat(I,ideal(delta));", "I=std(I);", "I;", "quit;"]
        proc = subprocess.run(["Singular", "-q"], input="\n".join(code).replace("**", "^")+"\n",
                              capture_output=True, text=True, check=True)
        check(not proc.stderr and proc.stdout.strip() == "I[1]=1", (m, proc.stdout, proc.stderr))
    print("Degree 15 with one mixed column: both saturated ideals are unit.")


def elliptic_six():
    u = sp.symbols("u")
    # Scaled by 1+u so all coefficients are polynomials.
    roots = [1+u, u*(u+1), -u]
    a, b = -sum(roots), sp.prod(roots)
    bad = b * sp.prod(x-y for x, y in combinations(roots, 2))
    check(sp.expand(sum(x*y for x, y in combinations(roots, 2))) == 0, "root sum")
    cols = {}
    for i, t in enumerate(roots, 1):
        cols[str(i)] = [3*t**4, 3*t**2, 1, 0, 0]
    for i, r in enumerate([0] + [t+a for t in roots]):
        for sign in (-1, 1):
            cols[("+" if sign == 1 else "-")+str(i)] = [
                4*a*b-6*r*b+8*r**3*a, 2*a*a-6*r*a+12*r*r, 1,
                sign*(-2*b+8*r**3), sign*(-2*a+6*r)]
    cols = {k: [sp.Poly(c, u, domain=sp.QQ) for c in col] for k, col in cols.items()}
    survivors = 0
    for keys in combinations(cols, 3):
        v, w, z = (cols[c] for c in keys)
        g = sp.Poly(0, u, domain=sp.QQ)
        for i, j, k in combinations(range(5), 3):
            det = (v[i]*(w[j]*z[k]-w[k]*z[j]) + v[j]*(w[k]*z[i]-w[i]*z[k])
                   + v[k]*(w[i]*z[j]-w[j]*z[i]))
            g = g.gcd(det)
            if g.degree() == 0:
                break
        check(not g.is_zero, keys)
        while (h := g.gcd(sp.Poly(bad, u, domain=sp.QQ))).degree() > 0:
            g = g.exquo(h)
        if g.degree() > 0:
            survivors += 1
            q, f, h = keys
            check(q in {"1", "2", "3"} and f in {"-0", "+0"} and h == f[0]+q, keys)
            t = roots[int(q)-1]
            check(g.degree() == 2 and sp.Poly(2*a-t, u, domain=sp.QQ).rem(g).is_zero, keys)
    check(survivors == 6 and comb(len(cols), 3) == 165, "elliptic configurations")
    print("Elliptic degree 6: 165 triples, 6 exceptional, all give a/t = 1/2.")


if __name__ == "__main__":
    rational_models()
    degree_ten()
    orbit_table()
    degree_fifteen()
    elliptic_six()
