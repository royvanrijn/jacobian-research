"""Integer checks for the marked cyclic cubic example in Section 11."""

import argparse
import json
from math import isqrt, prod

from verify import HERE, batch_records, require


def cubic(x):
    return x**3 - x*x - 14*x - 8


def discriminant(a, b, c):
    return a*a*b*b - 4*b**3 - 4*a**3*c - 27*c*c + 18*a*b*c


def multiply(a, b):
    """Multiply in Z[x]/(x^3-x^2-14x-8), constant coefficient first."""
    t = [0]*5
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            t[i+j] += ai*bj
    for i in (4, 3):
        for j, value in enumerate((8, 14, 1)):
            t[i-3+j] += value*t[i]
    return t[:3]


def evaluate(y, coefficients):
    value = [1, 0, 0]
    for c in coefficients:
        value = multiply(value, y)
        value[0] += c
    return value


def legendre(a, p):
    s = pow(a, (p-1)//2, p)
    require(s in (1, p-1), (a, p))
    return 1 if s == 1 else -1


def equations(row, target):
    require(row["lmfdb_label"] == "1849.c1", "label")
    a1, a2, a3, a4, a6 = row["ainvs"]
    b2, b4, b6 = a1*a1 + 4*a2, a1*a3 + 2*a4, a3*a3 + 4*a6
    require((b2, 2*b4, b6) == (1, -154, -107), "division polynomial")
    require(discriminant(-1, -14, -8) == 4*43**2, "cubic discriminant")
    # Clear denominators before testing the two primitive elements.
    require(not any(evaluate((28, 2, -3), (b2, 8*b4, 16*b6))), "division field")
    require(not any(evaluate((6, 5, 1), (-52, 156, 16))), "integral element")
    # The fixed determinant source y^2+y=x^3-x^2 has b2=-4, b4=0, b6=1.
    require(target["lmfdb_label"] == "11.a3" and target["ainvs"] == [0, -1, 1, 0, 0],
            "fixed determinant source")
    a1, a2, a3, a4, a6 = target["ainvs"]
    b2, b4, b6 = a1*a1 + 4*a2, a1*a3 + 2*a4, a3*a3 + 4*a6
    b8 = (b2*b6 - b4*b4)//4
    require(all((4*x**3 + b2*x*x + 2*b4*x + b6) % 3 for x in range(3)), "target cubic")
    require(-b2*b2*b8 - 8*b4**3 - 27*b6**2 + 9*b2*b4*b6 == -11, "target discriminant")
    require(b2*b2 - 24*b4 == 16, "target c4")
    # Sign changes in three disjoint intervals locate all real roots.
    require([cubic(x) > 0 for x in (-5, -2, 0, 3, 5)] ==
            [False, True, False, False, True], "real embeddings")
    a, b = [3, 0, 1], [1, 1, 0]
    terms = zip(multiply(a, a), multiply(a, b), multiply(b, b))
    require([u+v-22*w for u, v, w in terms] == [6, -5, 1], "relative norm")
    require(cubic(2)*cubic(3) == 1024, "absolute norm")


def odd_primes():
    ell, q, r = 65537, 89, 274817
    for p in (q, ell, r):
        require(all(p % j for j in range(2, isqrt(p)+1)), p)
    for p in (3, 5, 7, q, ell):
        require(all(cubic(x) % p for x in range(p)), ("inert", p))
    for p, sign in ((ell, -1), (r, 1)):
        require(p % 128 == 1 and pow(2, (p-1)//64, p) == 1, ("split", p))
        require(all(legendre(a, p) == sign for a in (11, 43)), ("Frobenius", p))
    require(q % 8 == 1 and legendre(q, r) == -1, "quadratic field")
    roots = [x for x in range(r) if cubic(x) % r == 0]
    require(roots == [134717, 189659, 225259], "roots at r")
    signs = [legendre((x-2)*(x-3), r) for x in roots]
    require(signs == [-1, 1, -1], "nonconstant cubic orbit")
    u = sum(2 if legendre(q, p) == 1 else 1 for p in (11, 43, r))
    d_a, d = 2*2**3, 2*2**6
    m = d // d_a
    require(u == 4 and d_a > u+4 and m > u+2 and d > 2*m+u+2, "dimensions")
    print("r roots", roots, "signs", signs, "degrees", d_a, d, "marks", m, "odd", u)


def hensel_residues(f, df, reps):
    # v(f(a)) >= 10 + v(f'(a)) with v(f'(a)) < 10 gives a root mod 1024.
    require(len(set(reps)) == len(reps), "repeated residue")
    for a in reps:
        h = df(a) & -df(a)
        require(0 <= a < 1024 and 0 < h < 1024 and f(a) % (1024*h) == 0, a)
    return reps


def dyadic():
    xs = hensel_residues(cubic, lambda x: 3*x*x-2*x-14, (76, 210, 739))
    ss = hensel_residues(lambda s: s*s-89, lambda s: 2*s, (91, 933))
    rows = []
    for s in ss:
        cells = []
        for x in xs:
            z = (x*x + 3 + (1+x)*((1-s)//2)) % 512
            h = z & -z
            require(h and 8*h <= 512, "precision")
            cells.append((h.bit_length()-1, z//h % 8))
        rows.append(cells)
    require(prod(2**v for row in rows for v, _ in row) == 1024, "all dyadic factors")
    require(all(v % 2 == 0 and b == 1 for v, b in rows[1]), "split at w2")
    out = [r"$\sqrt{89}\bmod 1024$ & " +
           " & ".join(f"$x={x}$" for x in xs) + r"\\\midrule"]
    for s, row in zip(ss, rows):
        out.append(str(s) + " & " + " & ".join(f"$({v},{b})$" for v, b in row) + r"\\")
    return "\n".join(out) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--live", action="store_true")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = json.loads((HERE / "fields.json").read_text())
    row, = batch_records(data, 1, 1, False, 2 if args.live else None)
    batch = json.loads((HERE / "differences.json").read_text())[0]
    target, = (r for r in batch_records(batch, 8, 60, False, None)
               if r["lmfdb_label"] == "11.a3")
    equations(row, target)
    odd_primes()
    table = dyadic()
    path = HERE / "fields.tex"
    if args.write:
        path.write_text(table)
    require(path.read_text() == table, "dyadic table")
    print(row["lmfdb_label"], "dyadic roots, Kummer class and conductor tests passed")


if __name__ == "__main__":
    main()
