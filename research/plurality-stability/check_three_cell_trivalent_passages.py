"""Six-vertex systems and directed estimates for the long two-tag comparison."""
from collections import Counter
from itertools import permutations, product

from flint import arb as A, ctx

from check_three_cell_nested_passages import Q, X, f, g, k

ctx.prec = 144
V = tuple(range(6))


def matchings(v):
    if not v:
        yield ()
        return
    for j in v[1:]:
        for suffix in matchings(tuple(i for i in v[1:] if i != j)):
            yield ((v[0], j),) + suffix


def change(m, p):
    return tuple(sorted(tuple(sorted((p[i], p[j]))) for i, j in m))


def connected(edges):
    u = {0}
    for _ in V:
        for i, j in edges:
            if i in u or j in u:
                u.update([i, j])
    return len(u) == 6


def rotations(edges):
    pair = {}
    for t, m in enumerate(edges):
        for i, j in m:
            pair[i, t], pair[j, t] = j, i
    for signs in product([-1, 1], repeat=6):
        darts = set(pair)
        faces = []
        while darts:
            v, t = next(iter(darts))
            corners = set()
            while (v, t) in darts:
                darts.remove((v, t))
                v = pair[v, t]
                out = (t + signs[v]) % 3
                corners.add(3 - t - out)
                t = out
            faces.append(len(corners))
        if len(faces) == 5 and max(faces) == 1:
            yield signs


def six():
    matches = list(matchings(V))
    ij = matches[0]
    sym = [p for p in permutations(V) if set(p[:2]) == {0, 1} and change(ij, p) == ij]
    assert len(matches) == 15 and len(sym) == 16
    counts = Counter()
    for a, b in product(matches, repeat=2):
        es = ij[1:] + a + b
        if not all(connected(es[:j] + es[j+1:]) for j in range(len(es))):
            continue
        embeddings = list(rotations([ij, a, b]))
        if not embeddings:
            continue
        assert len(embeddings) == 2 and sum(embeddings[0]) == 0
        assert embeddings[1] == tuple(-x for x in embeddings[0])
        rep = min(tuple(sorted([change(a, p), change(b, p)])) for p in sym)
        counts[tuple(''.join(str(i) for edge in m for i in edge) for m in rep)] += 1
    assert counts == {('012345', '021435'): 16, ('012435', '021345'): 16,
                      ('012435', '021435'): 16, ('021345', '041523'): 8}
    print("Pairs of matchings by orbit", counts)


def check_length():
    P = f + k*(k*k/2).exp()*Q(-k)
    # The cross term C is increasing and saturates at a=9/4.
    a = A(9)/4
    worst = A(1)
    for j in range(90):
        x, y = A(j)/20, A(j+1)/20
        t = x.min(a)
        C = (f - f*g(t)*(-k*t).exp()
             - k*(k*k/2).exp()*(Q(k)-Q(k+t))
             + t*(k*k/2).exp()*(Q(k+t)-Q(k+a)))
        R = f*g(y)-y*Q(y)
        margin = A('.4')*X(9-y) + A('2.4')*C + A('1.008')*R - A('3.04')*P
        assert margin > A('.049'), (j, margin)
        worst = worst.min(margin)
    assert A("1.008")*f*g(A("4.5")) < A(".001")
    h = A(".008")
    assert 2*(A(".1")-A("5.2")*h/(1-h*h).sqrt()-A(".00002")) > 14*h
    assert A('.4')*X(A(50)) > A('3.04')*P
    assert A('1.2')*X(A(5), A('.089')) > A('1.92')*P
    print("Per-end surplus lower bound", worst)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    six()
    check_length()
