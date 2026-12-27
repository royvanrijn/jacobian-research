#!/usr/bin/env python3
"""Check the five scalar classes at 17 and the contact and moment tables."""

from argparse import ArgumentParser
from itertools import combinations, product
from math import lcm

from flint import fmpq_poly, fq_default_ctx, fq_default_poly_ctx, nmod_poly

P = 17
X = nmod_poly([0, 1], P)


def multiply(a, b, modulus):
    values = [fmpq_poly([]) for _ in range(len(a)+len(b)-1)]
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            values[i+j] += u*v
    return [v % modulus for v in values]


def reduce_poly(f, modulus):
    return nmod_poly([int(v.numerator)*pow(int(v.denominator), -1, modulus) % modulus
                      for v in f], modulus)


def scalars():
    # The variable in the number field is the constant coefficient of E.
    t = fmpq_poly([0, 1])
    one = fmpq_poly([1])
    g = fmpq_poly(list(QUINTIC))
    assert nmod_poly(list(QUINTIC), 67).degree() == 5
    g67 = nmod_poly(list(QUINTIC), 67)
    t67 = nmod_poly([0, 1], 67)
    assert pow(t67, 67**5, g67) == t67 and (t67**67-t67).gcd(g67).degree() == 0
    e = [t, *(fmpq_poly(list(row))/d for d, row in EVEN), one, one]
    assert len(e) == 8
    # F is monic here. Recover it from the ten highest nontrivial rows.
    f = [None]*10+[one]
    for j in reversed(range(10)):
        f[j] = (sum((1+2*(j+7)-5*k)*e[k]*f[j+7-k]
                    for k in range(7) if j+7-k <= 10) % g)/(20-2*j)
    b = (t*f[0]) % g
    for i in range(18):
        lhs = sum((1+2*i-5*k)*e[k]*f[i-k] for k in range(8) if 0 <= i-k <= 10)
        assert lhs % g == (b if i == 0 else 0)
    # Twice the degree-six coefficient of X F^2 E' modulo E.
    v = multiply([one*0]+multiply(f, f, g), [j*e[j] for j in range(1, 8)], g)
    while len(v) > 7:
        h = v.pop()
        for i in range(7):
            v[len(v)-7+i] = (v[len(v)-7+i]-h*e[i]) % g
    m = 2*v[-1]
    assert reduce_poly(g, P) == 16*X*(X-10)**4
    y = nmod_poly([0, 1], P**2)
    g2, b2 = reduce_poly(g, P**2), reduce_poly(b/P, P**2)
    m1 = reduce_poly(m/P, P)
    assert g2(-P) == 0 and b2(-P) == 203 and m1(0) == 16
    assert g2(y+10) == nmod_poly([136, 153, 170, 153, 228, 101], P**2)
    assert b2(y+10) == nmod_poly([107, 187, 238, 204, 228], P**2)
    assert m1(10) == 4 and (107-136) % (P**2) == 260
    assert pow(203*pow(260, -1, P**2), 16, P**2) == 52
    assert (4*pow(16, -1, P)*pow(203*pow(260, -1, P), 21, P)) % P == 10


def partitions(k):
    # A residue class of roots with a roots of A and u roots of U.
    pairs = [(a, u) for a in range(2*k+1) for u in range(5*k+1)
             if a+u >= 2 and (2*u-5*a) % P == 0]

    def visit(a, u, start):
        if a == u == 0:
            yield ()
        for j in range(start, len(pairs)):
            x, y = pairs[j]
            if x <= a and y <= u:
                for rest in visit(a-x, u-y, j):
                    yield ((x, y), *rest)

    for groups in visit(2*k, 5*k, 0):
        weights = [(2*u-5*a)//P for a, u in groups if 2*u != 5*a]
        if weights:
            assert sum(weights) == 0 and all(w % P for w in weights)
            yield groups, P*min(len(weights)-1, sum(w for w in weights if w > 0))


def contact():
    table = []
    survivors = []
    for k in range(1, 11):
        entries = list(partitions(k))
        table.append(max((m for _, m in entries), default=0))
        survivors.extend(g for g, m in entries
                         if (k >= 7 and m >= 7*k-1) or m > 7*k-1)
    assert table == [0, 0, 17, 17, 34, 34, 51, 51, 68, 68]
    assert sorted(survivors) == sorted([
        ((0, 17), (1, 11), (5, 4), (8, 3)),
        ((1, 11), (1, 11), (1, 11), (11, 2)),
        ((0, 17), (0, 17), (5, 4), (5, 4), (8, 3)),
        ((0, 17), (1, 11), (1, 11), (5, 4), (11, 2)),
        ((0, 17), (1, 11), (1, 11), (8, 3), (8, 3)),
        ((1, 11), (1, 11), (1, 11), (1, 11), (14, 1)),
    ])


def eleven():
    a = X**11+3*X**9+6*X**7+10*X**5+15*X**3+4*X
    u = X**2-1
    assert 2*a*u.derivative()-5*a.derivative()*u == 3
    g = X**4+8*X**3+12*X**2+11*X+12
    assert pow(X, P**4, g) == X and (X**(P**2)-X).gcd(g).degree() == 0
    assert a == X*(X-5)*(X+5)*g*g(-X)
    assert pow(u, (P**4-1)//5, g) == 8*X**3+16*X**2+9*X+2


def half_sums(rows):
    return {tuple(sum(column) for column in zip(*choice)) for choice in product(*rows)}


def eight(all_splits=False):
    for a, b in ((1, 0), (3, 3)):
        u = X**3+a*X+b
        h = (X**8-3*a*X**6-3*b*X**5+6*a*a*X**4-5*a*b*X**3
             +(7*a**3+6*b**2)*X**2+4*a*a*b*X-2*a**4+4*a*b*b)
        assert 2*h*u.derivative()-5*h.derivative()*u == -4*a**5+5*a*a*b*b
        assert h.gcd(h.derivative()).degree() == 0
        degree = lcm(4, *(g.degree() for g, _ in h.factor()[1]))
        assert degree == (4 if b == 0 else 12)
        field = fq_default_ctx(P, degree)
        ring = fq_default_poly_ctx(field)
        z = ring.gen()
        roots = [r for r, _ in ring([int(v) for v in h.coeffs()]).roots()]
        phases = [t for t, _ in (z**5-1).roots()]
        assert len(roots) == 8 and len(phases) == 5
        rows = []
        for r in roots:
            value = r**3+a*r+b
            y = (z**5-value).roots()[0][0]
            assert y**5 == value and value != 0
            rows.append([tuple(t*e*y**6*r**j for j in range(3))
                         for t in (1, 10) for e in phases])
        assert all(len(row) == 10 for row in rows)
        # One split tests every assignment. Fix root zero on the left when
        # replaying all unordered splits to avoid repeating complements.
        splits = combinations(range(1, 8), 3) if all_splits else [(1, 2, 3)]
        for rest in splits:
            indices = (0, *rest)
            left = half_sums([rows[i] for i in indices])
            right = half_sums([rows[i] for i in range(8) if i not in indices])
            assert left.isdisjoint(tuple(-x for x in v) for v in right)


def fourteen():
    # The six starting exponents generate every nonzero frequency by 17^4.
    assert {i*pow(P, 4*j, 14) % 14 for i in range(4, 10) for j in range(3)} == set(range(1, 14))
    # Work to degree ten in characteristic 17.
    B = 1-X**4
    E = pow(B, (-7*pow(2, -1, P)) % P, X**11)
    C = nmod_poly([int(E[i])*14*pow(14-i, -1, P) % P for i in range(11)], P)
    assert C == 1+10*X**4+12*X**8
    a = (3*14+10-14)*pow(14, -1, P) % P
    T = pow(B, (-pow(2, -1, P)) % P, X**11)*pow(C, a, X**11)
    assert T[10-6] == 7


# Ascending powers of T, then (denominator, numerator coefficients) for E_1,...,E_5.
QUINTIC = (
    9374377445732,
    62410476400737833472,
    265472843532245531128968765,
    591414847960503971284831143987840,
    586529490054134032292876680565455306752,
    -1888043347611739526396142670327809715470336,
)

EVEN = (
    (237844482544307223147340074387138180994066678717819884927502162629155299520, (
        -506074848302148520561643127156310159396476767441937857741588716713237,
        -10833797555501509507068205167750725980380130733556206544730646210065542553984,
        -104221822548102203967828719714337731847320976608342272060800464537184369741701259264,
        -221320952817513606312129212707546991313702127117173398390347292054928321360317010677858304,
        711206665446257710782881960509160232113621795606295969613331599616814768581254432205228212224,
    )),
    (10048929387496980177975118142856588146999317175827890138186966371081811404720, (
        2684924442585715779776049019695899047271558187084345668365140590453160651,
        -9696255986378317864302710461103632206801029083308311135232488131898497131120768,
        -66317595027498811502484686196010043663945897693572851755875960529825021682991782739968,
        -168917596563895370110867540550692663859178042298634702823778764104654758711961896688587112448,
        542674215496900653047062949849562298989210970980252748524099444485850767631785117405822538743808,
    )),
    (130636082037460742313676535857135645910991123285762571796430562824063548261360, (
        935042674244485175440382924200787987522702015299454628356316910426355585313,
        -1130216186946339053848845421663615321844637235278103334822630241142030566821816064,
        -5052165633425878473557662806865391685206396756511126979087859574539270107006847311140864,
        -14953082514604411453660831154580252077361644269103470190821074853009849092552879815490350874624,
        48030699396466316651559264390356617575458851705406193426383095362691840747581115546320574070390784,
    )),
    (212283633310873706259724370767845424605360575339364179169199664589103265924710, (
        15865714720801668433093359248943361826910058132874447270631704224781087305917,
        -8039102924954350653084601658824524769530021776227016400559513960962617435508427296,
        -24270096393625958728596192318630853926047151343457674249867356492811993246118522927702016,
        -78773827639546441467341189472570238615377000430015912005063264822034333174406211216705806401536,
        253004823808254671499375985861258186692901436942327728550990734032048139981568901648083718720454656,
    )),
    (5519374466082716362752833639963981039739374958823468658399191279316684914042460, (
        2148634263623914150884143734801133411997936797614291627682297013458255654101473,
        -349201106241740047951466568634771962876078975534434412383481595155209505188352814464,
        -853651055495249093413922661317197689741590210538335001401785185165785892902955245271220224,
        -2729924383214902526089776410327330650038091146444834913695625389707232958233971169543471910354944,
        8768069722408509209621839721087426690214456944908909388251914951984426799954684866682578381123354624,
    )),
)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--all-splits", action="store_true",
                        help="repeat the eight-root test for all 35 partitions per cubic")
    args = parser.parse_args()
    scalars()
    contact()
    eleven()
    eight(args.all_splits)
    if args.all_splits:
        print("All 35 partitions into halves verified for each cubic.")
    fourteen()
    print("Scalar field, contact bounds, six partitions and all three local tests verified.")
