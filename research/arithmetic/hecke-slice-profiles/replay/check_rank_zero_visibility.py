"""Finite examples for HECKE_RANK_ZERO_VISIBILITY. Run without -O."""

from itertools import product
from math import isqrt
from subprocess import run

from check_visibility import legendre, trace


# q, coefficients of z in 1,y,y^2, linear root, a_q(E), plus depth
RAISES = [
    (13, (-7, 1, 1), 4, -2, 4),
    (31, (17, 3, -5), 8, 4, 2),
    (83, (-3, -5, 3), 72, 12, 3),
    (577, (13, 9, -7), 21, -6, 3),
    (1663, (1, 11, -5), -772, 16, 4),
]


def check_prime(q, coeffs, r, aq, depth):
    assert q > 2 and all(q % k for k in range(2, isqrt(q) + 1))
    assert legendre(-431, q) == -1 and (r**3 - r - 8) % q == 0
    # The quadratic factor y^2+r*y+r^2-1 and the norm of 6y-13 on it.
    assert legendre(4 - 3*r*r, q) == -1
    assert legendre(36*(r*r - 1) + 78*r + 169, q) == -1
    a, b, c = coeffs

    def z(y):
        return a + b*y + c*y*y

    # Determinant of multiplication in the power basis.
    d, e = a+c, b+8*c
    norm = a*(d*d-b*e) - 8*c*(b*d-c*e) + 8*b*(b*b-c*d)
    assert abs(norm) == q and z(r) % q == 0
    assert ((-12)**3 + 12 - 8) % 431 == (3*12**2 - 1) % 431 == 0
    assert legendre(z(-12), 431) == 1
    roots = (24, 13, 27)
    assert all((y**3-y-8) % 32 == 0 for y in roots)
    assert [((6*y-13) % 8) for y in roots] == [3, 1, 5]
    u, v, w = [z(y) % 8 for y in roots]
    assert {u, w} == {1, 5} and v in (3, 7)
    assert trace(q) == aq and (q+1-aq) % (2 << depth) == 1 << depth


def check_twist():
    gp = r"""
setrand(1);
E=elltwist(ellinit([1,-1,1,-9,-8]),205);
print(version());print(ellrootno(E));print(ellrank(E));
v=ell2cover(E);print(#v);
for(i=1,#v,print(Vec(v[i][1]));print(poldisc(v[i][1]));print(ellisoncurve(E,Mod(v[i][2],y^2-v[i][1]))))
"""
    proc = run(["gp", "-fq"], input=gp, text=True, capture_output=True, check=True)
    assert not proc.stderr, proc.stderr
    lines = proc.stdout.splitlines()
    assert lines[0] in ("[2, 15, 4]", "[2, 17, 3]")
    assert lines[1:4] == ["1", "[0, 0, 2, []]", "2"] and len(lines) == 10
    assert 205 == 5*41 and 205 % 4 == 1
    assert all(legendre(205, p) == 1 for p in (13, 31, 431))
    quartics = [[-595, 290, 2115, -270, -1795], [5, 710, -3705, -1790, -255]]
    assert sum(quartics[0]) == quartics[1][-1] == -255
    assert 205*(-255) == -2091*5**2 and -2091 == -3*17*41
    assert 10455 == 3*5*17*41
    expected = [[[], [25, 28]], [[10, 11], []]]
    for i, f in enumerate(quartics):
        coeffs, disc, on_curve = lines[4+3*i:7+3*i]
        # The GP versions differ by x -> -x.
        assert coeffs in (str(f), str([(-1)**k*a for k, a in enumerate(f)]))
        assert int(disc) == -8189179711484000000 and on_curve == "1"
        for j, p in enumerate((13, 31)):
            assert f[0] % p and int(disc) % p
            roots = [x for x in range(p)
                     if sum(a*x**k for k, a in enumerate(reversed(f))) % p == 0]
            assert roots == expected[i][j]
    assert 431*13*31*205**2 == 7299448325
    print("GP", lines[0], "d=205, rank bounds 0 0, s=2, localization matrix I_2, common value -255")


def matrix(n, pairs):
    rows = [0]*n
    for i, j in pairs:
        assert i != j
        rows[i] ^= 1 << j
        rows[j] ^= 1 << i
    return rows


def check_tail(n, start, stop, links):
    # Coordinates start,...,n-1 span the tail. The drop is start,...,stop-1.
    rows = matrix(n, links + [(i, i+1) for i in range(start, stop, 2)])
    rows = [(row >> start) for row in rows[start:]]
    # Enumerate vectors and their pairing functionals on the full tail.
    images = [0]
    for row in rows:
        images += [x ^ row for x in images]
    if images.count(0) != 1:
        return False
    for i in range(stop - start):
        selector = rows[i]
        # A functional vanishes on the hyperplane iff zero or its defining row.
        radical = [x for x, y in enumerate(images)
                   if (x & selector).bit_count() % 2 == 0 and y in (0, selector)]
        assert radical == [0, 1 << i]
    return True


def check_forms():
    count = 0
    for m in range(1, 7):
        n = 2*m
        links = []
        for i in range(n % 4, n, 4):
            links.extend([(i, i+1), (i, i+3), (i+2, i+1)])
        for cuts in product((False, True), repeat=m-1):
            stops = [2*i for i, cut in enumerate(cuts, 1) if cut] + [n]
            for a, b in zip([0] + stops[:-1], stops, strict=True):
                assert check_tail(n, a, b, links)
            count += 1
    assert count == 63 and not check_tail(4, 0, 2, [])
    assert sum(a*d != b*c for a, b, c, d in product((0, 1), repeat=4)) == 6
    print("63 ordered partitions, all required radicals, singular control, 6/16 plane bases")


def radical(rows):
    return [v for v in range(1 << len(rows))
            if all((v & row).bit_count() % 2 == 0 for row in rows)]


def check_later_steps():
    # L=0. Restrict b_1 to x,u,v, omitting the mate y of x.
    first = matrix(4, [(0, 1)])
    restricted = [(first[i] & 1) | ((first[i] >> 2) << 1) for i in (0, 2, 3)]
    assert radical(restricted) == list(range(8))
    # In compatible unramified coordinates y adds 2 in Z/4.
    for u, v in product((0, 2), repeat=2):
        assert sum((u + 2*i) % 4 == (v + 2*j) % 4 == 0
                   for i, j in product(range(2), repeat=2)) == 1
    assert all((2 + 4*i) % 8 for i in range(2))  # Larger gap.
    for a, b in product(range(2), repeat=2):
        second = matrix(3, [(1, 2)] + [(0, 1)]*a + [(0, 2)]*b)
        assert radical(second) == [0, 1 + 2*b + 4*a]

    # Four localization rows on x,y,u,v. The last two are tested only on u,v.
    successes = sum(0 < a < 4 and 0 < b < 4 and a != b
                    and c >> 2 and d >> 2 and c >> 2 != d >> 2
                    for a, b, c, d in product(range(16), repeat=4))
    assert successes == 576 and successes * 1024 == 9 * 16**4

    # Each step has coordinates (surviving vector, active planes, later planes).
    # Propagate the original coordinates of every possible surviving lift.
    histories = 0

    def advance(planes, survivor, offset):
        nonlocal histories
        if not planes:
            assert survivor & 1 and radical([0]) == [0, 1]
            histories += 1
            return
        n = 1 + 2*sum(planes)
        active = 2*planes[0]
        pairs = [(i, i+1) for i in range(1, active+1, 2)]
        for cross in range(1 << active):
            links = [(0, i+1) for i in range(active) if cross >> i & 1]
            kernel = radical(matrix(n, pairs + links))
            future = list(range(0, 1 << n, 2 << active))
            assert [v for v in kernel if not v & 1] == future
            lift, = [v for v in kernel if v & 1 and v < 2 << active]
            assert [v for v in kernel if v & 1] == [v | lift for v in future]
            advance(planes[1:], survivor ^ ((lift >> 1) << offset), offset + active)

    # All ordered partitions of 1..4 later planes. Include a missing exponent.
    for m in range(1, 5):
        for cuts in product((False, True), repeat=m-1):
            stops = [2*i for i, cut in enumerate(cuts, 1) if cut] + [2*m]
            planes = [(b-a)//2 for a, b in zip([0]+stops[:-1], stops, strict=True)]
            advance([0] + planes, 1, 1)
    assert histories == 2340
    # Without the next strict lifts, a cross term on a future plane can
    # destroy the projection even though the restriction to the tail agrees.
    assert radical(matrix(5, [(1, 2), (0, 3)])) == [0, 16]
    print("L=0: four short-line radicals, 576/65536 rows, "
          "2340 later histories, missing-lift control")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    for data in RAISES:
        check_prime(*data)
    print("Plus depths", [(q, depth) for q, _, _, _, depth in RAISES])
    check_forms()
    check_later_steps()
    check_twist()
