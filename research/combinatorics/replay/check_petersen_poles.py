"""Ordered Petersen traces for Figures 6, 8 and 9 of arXiv:2608.10028v4."""
from collections import defaultdict
from itertools import permutations, product

if not __debug__:
    raise RuntimeError('Enable assertions')


# Perimeters clockwise from upper left. Midpoints connected across the square.
def square(b):
    return [(b+i, b+(i+1)%8) for i in range(8)] + [(b+1,b+5), (b+3,b+7)]


W = (square(0), (6,0,2,4))  # i1, i2, o1, o2 as in Fig. 9
both = square(0) + square(8)
M1 = (both + [(2,8), (4,14)], (6,0,12,10))
M2 = (both + [(0,12), (4,17), (17,14), (16,17), (16,10)], (6,16,2,8))
M3 = (both + [(2,16), (16,17), (17,8), (4,18), (18,19), (19,14),
              (16,12), (18,10)], (6,0,17,19))
# In the left square of M4 the vertical crossbar is absent.
M4 = ([e for e in both if e != (1,5)] +
      [(1,16), (16,17), (17,18), (18,2), (18,19), (19,4),
       (19,20), (20,21), (21,5), (21,16), (17,8), (20,12)], (14,0,10,6))


def stars(pole):
    edges, ports = pole
    s = defaultdict(list)
    for i, (a,b) in enumerate(edges):
        s[a].append(i)
        s[b].append(i)
    for i, a in enumerate(ports, len(edges)):
        s[a].append(i)
    assert all(len(t) == 3 for t in s.values())
    return s


P = (square(0) + [(6,8), (2,8), (0,9), (4,9), (8,9)], ())


def traces(pole):
    # Assign all as yet unlabelled edges of one star at a time.
    s = stars(pole)
    labels = [None]*(len(pole[0])+4)
    options = defaultdict(list)
    for t in stars(P).values():
        for p in permutations(t):
            for i in range(4):
                options[p[:i]].append(p[i:])
    order = []
    used = set()
    while s:
        v = max(s, key=lambda x: len(used.intersection(s[x])))
        old = [i for i in s[v] if i in used]
        new = [i for i in s[v] if i not in used]
        order.append((old,new))
        used.update(s.pop(v))

    def search(pos):
        if pos == len(order):
            yield tuple(labels[-4:])
            return
        old, new = order[pos]
        for row in options[tuple(labels[i] for i in old)]:
            for i,c in zip(new,row):
                labels[i]=c
            yield from search(pos+1)

    return set(search(0))


def check_blocks(rows):
    # F joins o2(top) with i1(bottom). The other two inner ports share
    # a star with the green label. Forget order within each external pair.
    third = {(i,j): k for star in stars(P).values() for i,j,k in permutations(star)}
    move = defaultdict(set)
    for (a,b,c,d),(u,v,x,y) in product(rows, repeat=2):
        if d == u and (c,v) in third:
            move[tuple(sorted((a,y)))].add((tuple(sorted((b,x))), third[c,v]))
    assert sum(map(len, move.values())) == 630
    for start in move:
        for mid,p in move[start]:
            for end,q in move.get(mid, ()):
                if (p,q) in third:
                    assert (start,third[p,q]) not in move.get(end, ())


def check_fold(pole, labels, sizes):
    assert len(labels) == len(pole[0])+4 and labels[-4:] == (10,11,12,13)
    # Each source edge has just one label shared by both incident stars.
    images = [sorted(labels[i] for i in star) for star in stars(pole).values()]
    counts = [images.count(sorted(star)) for star in stars(W).values()]
    assert sum(counts) == len(images) and sorted(counts) == sizes
    assert all(v % 2 for v in counts)


if __name__ == '__main__':
    rows = traces(W)
    assert len(rows) == 315
    check_blocks(rows)
    for m in (M1,M2,M3,M4):
        assert traces(m) == rows
    print('315 ordered traces on each pole, 630 block transitions, no admissible triple')

    # W labels 0..7 around the rim, 8 and 9 on crossbars, 10..13 at ports.
    rim = tuple(range(10))
    ports = (10,11,12,13)
    check_fold(M3, rim + (3,9,2,9,3,9,2,9,2,3) +
               (12,1,2,13,4,3,2,3) + ports, [1]*5+[3,3,9])

    # Substitute M1 for the right square in M1 with the Fig. 9 orientation.
    triple = (both + square(16) + [(2,8),(4,14),(10,16),(12,22)], (6,0,18,20))
    reflected = (1,0,7,6,5,4,3,2,8,9)
    check_fold(triple, rim + reflected + rim + (12,13,11,10) + ports, [3]*8)
    print('M3 and the triple square both fold onto W with all ports fixed')
