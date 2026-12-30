"""Exact invariant for ternary projective planes joined at points, Python 3.12. See PROJECTIVE_TRIFFERENT.md."""
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations, product
from math import gcd, prod

# Each triple represents (A, B, C)/(d beta^e), beta=sqrt(5)/3.
VERTICES = (
    ((1, 1, 1), 1, 0), ((1, 0, 1), 1, 1), ((7, 6, 3), 5, 1),
    ((63, 0, 27), 25, 0), ((1, 0, 2), 1, 0), ((9, 0, 0), 1, 0),
)
ABC = [v for v, _, _ in VERTICES]
Z = range(9)
REPS = (0, 1, 3)


def ge(a, b):
    """Test a + b beta >= 0 over the integers."""
    if a >= 0:
        return b >= 0 or 9*a*a >= 5*b*b
    return b > 0 and 5*b*b >= 9*a*a


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def det(rows):
    (a,b,c), (d,e,f), (g,h,i) = rows
    return a*(e*i-f*h) + b*(f*g-d*i) + c*(d*h-e*g)


def facets():
    """Vertices of {q >= 0 : q.v >= 1 for every listed vertex v}."""
    rows = list(VERTICES) + [((1,0,0),0,0), ((0,1,0),0,0), ((0,0,1),0,0)]
    found = set()
    for active in combinations(rows, 3):
        cols = list(zip(*(v for v, _, _ in active)))
        den = det(cols)
        if not den:
            continue
        def cramer(e):
            rhs = tuple(d if i == e else 0 for _, d, i in active)
            return tuple(det(cols[:j]+[rhs]+cols[j+1:]) for j in range(3))
        x, y = cramer(0), cramer(1)
        if den < 0:
            den, x, y = -den, tuple(-t for t in x), tuple(-t for t in y)
        if all(ge(dot(v,x) - (1-e)*d*den, dot(v,y) - e*d*den) for v,d,e in rows):
            g = gcd(den,*x,*y)
            found.add(tuple(t//g for t in (*x,*y,den)))
    assert len(found) == 7
    return sorted(found)


FACETS = facets()


def inside(a, b, c, d, e):
    """Test (a,b,c)/(d beta^e) using every dual vertex."""
    pow9 = 9**(e//2)
    pow5 = d*5**(e//2)
    u, v = (0, pow5) if e%2 else (pow5, 0)
    for x,y,z,l,m,n,h in FACETS:
        if not ge(pow9*(x*a+y*b+z*c)-u*h, pow9*(l*a+m*b+n*c)-v*h):
            return False
    return True


def add(i,j):
    return 3*((i//3+j//3)%3)+(i+j)%3


def cls(i):
    return 0 if i == 0 else 1 if i < 3 else 2


def scale(ids, count):
    return count*prod(VERTICES[i][1] for i in ids), sum(VERTICES[i][2] for i in ids)


@cache
def ray(t, z, w):
    """Values at w, w+z, w-z for one ray in the plane."""
    i,j,k = t
    return ABC[i][cls(w)]*ABC[j][cls(add(w,z))]*ABC[k][cls(add(w,add(z,z)))]


def basic():
    assert not inside(1,1,1,2,0)
    for (a,b,c),d,e in VERTICES:
        assert inside(a,b,c,d,e) and ge(a+2*b+6*c - 9*d*(1-e), -9*d*e)
    for i,j in product(range(6), repeat=2):
        assert inside(*(x*y for x,y in zip(ABC[i],ABC[j])), *scale((i,j),1))
    for t in product(range(6), repeat=3):
        assert inside(*(sum(ray(t,z,w) for w in Z) for z in REPS), *scale(t,9))


@cache
def pair(t,u,z,last):
    def entry(x,y):
        if last:
            x,y = add(x,y),add(x,add(y,y))
        return ray(t,z,x)*ray(u,z,y)
    return tuple(entry(x,y) for x,y in product(Z,repeat=2))


def plane():
    # A vertex (9,0,0) forces its argument to zero. This contracts
    # a nonroot direction, leaving a line with parallel products.
    triples = list(combinations_with_replacement(range(5), 3))
    orders = {t: sorted(set(permutations(t))) for t in triples}
    shifts = {t: [r for r in orders[t] if r==min(r,r[1:]+r[:1],r[2:]+r[:2])] for t in triples}
    checked = 0
    for i,j,k,l in combinations_with_replacement(triples,4):
        # The four directions can be permuted. The first two shifts are free.
        d,e = scale(i+j+k+l,81)
        a = dot(pair(i,j,0,False),pair(k,l,0,True))
        if inside(a,0,0,d,e):
            continue
        for p,q,r,s in product(shifts[i], shifts[j], orders[k], orders[l]):
            c = dot(pair(p,q,3,False),pair(r,s,3,True))
            checked += 1
            if inside(a,0,c,d,e):
                continue
            b = dot(pair(p,q,1,False),pair(r,s,1,True))
            assert inside(a,b,c,d,e), (p,q,r,s,a,b,c,d,e)
    return checked


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O')
    basic()
    print('dual vertices', len(FACETS), 'products', 6**2, 'lines', 6**3)
    print('plane orientations after first-coordinate pruning', plane())
