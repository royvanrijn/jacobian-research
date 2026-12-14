#!/usr/bin/env python3
"""Exact strands, Wirtinger input and F_7 obstruction for the interleaved 8-plat."""

import argparse
from collections import Counter, defaultdict
from math import gcd


def twist_rows():
    changes = {
        1: {2: 3, 6: 3},
        2: {3: 3},
        4: {3: 3},
        6: {3: 3},
        7: {4: -3},
        8: {3: 3},
        10: {5: 3},
        11: {4: 3},
        12: {5: 3},
        33: {2: 3, 6: 3},
    }
    return [
        [(i, changes.get(row, {}).get(i, 4)) for i in range(2 if row % 2 else 1, 8, 2)]
        for row in range(1, 34)
    ]


def trace_components(rows):
    colors = 'AABBAABB'
    labels = list(range(8))
    subwords = defaultdict(list)
    column_exponents = defaultdict(list)
    for row in rows:
        for i, exponent in row:
            column_exponents[i].append(exponent)
            left, right = labels[i - 1:i + 1]
            color = colors[left]
            if color == colors[right]:
                j = 1 + sum(colors[k] == color for k in labels[:i - 1])
                subwords[color].append((j, exponent))
            if exponent % 2:
                labels[i - 1:i + 1] = right, left

    adjacent = [{i ^ 1} for i in range(8)]
    for i in range(0, 8, 2):
        a, b = labels[i:i + 2]
        adjacent[a].add(b)
        adjacent[b].add(a)
    unseen = set(range(8))
    components = []
    while unseen:
        stack = [min(unseen)]
        component = set()
        while stack:
            vertex = stack.pop()
            if vertex not in unseen:
                continue
            unseen.remove(vertex)
            component.add(vertex + 1)
            stack.extend(adjacent[vertex])
        components.append(sorted(component))
    return components, dict(subwords), [gcd(*column_exponents[i]) for i in (2, 4, 6)]


def wirtinger_relators(rows):
    """Signed letters for the disk-meridian presentation from the oriented height."""
    labels = [1, -1, 2, -2, 3, -3, 4, -4]
    n = 4
    relators = []
    for row in rows:
        for i, exponent in row:
            for _ in range(abs(exponent)):
                a, b = labels[i - 1:i + 1]
                n += 1
                if exponent > 0:
                    relators.append([-n, a, b, -a])
                    labels[i - 1:i + 1] = n, a
                else:
                    relators.append([-n, -b, a, b])
                    labels[i - 1:i + 1] = b, n
    relators.extend(labels[i:i + 2] for i in range(0, 8, 2))
    return n, relators


# Matrices act on column vectors over F_7. The rows below specify four
# rank-one changes of the identity, one per top cap.
FORM = ((2, 0, 3, 1),
        (0, 2, 0, 1),
        (3, 0, 2, 1),
        (1, 1, 1, 2))
UNIT = tuple(tuple(int(i == j) for j in range(4)) for i in range(4))


def require(condition, label):
    if not condition:
        raise AssertionError(label)


def multiply(a, b):
    return tuple(tuple(sum(x*y for x, y in zip(row, col)) % 7
                       for col in zip(*b)) for row in a)


def cap_matrices(form):
    return [tuple(tuple((UNIT[i][j] - UNIT[i][s]*form[s][j]) % 7
                        for j in range(4)) for i in range(4)) for s in range(4)]


def check_presentation(n, relators, caps):
    # Evaluate the signed presentation directly. Every matrix is its own
    # inverse, including those newly assigned at underpasses.
    images = [None] + caps
    for s, m in enumerate(caps):
        require([i for i in range(4) if m[i] != UNIT[i]] == [s],
                "independent displacement directions")
        require(multiply(m, m) == UNIT, "top involution")
    for word in relators:
        if len(word) == 4:
            z, a, b, c = word
            require(-z == len(images) and a == -c, "underpass presentation order")
            x, y = images[abs(a)], images[abs(b)]
            m = multiply(multiply(x, y), x)
            require(multiply(m, m) == UNIT, "underpass involution")
            images.append(m)
        else:
            require(len(word) == 2, "bottom relation")
        value = UNIT
        for letter in word:
            value = multiply(value, images[abs(letter)])
        require(value == UNIT, "nontrivial relator")
    require(len(images) == n + 1, "all generators assigned")
    return images


def periods(rows, caps):
    """Least positive periods on ordered pairs at the actual box inputs."""
    labels = [m for m in caps for _ in range(2)]
    result = []
    for row in rows:
        line = []
        for i, exponent in row:
            a, b = labels[i-1:i+1]
            orbit = [(a, b)]
            for p in range(1, 8):
                a, b = multiply(multiply(a, b), a), a
                if (a, b) == orbit[0]:
                    break
                orbit.append((a, b))
            else:
                raise AssertionError("period exceeds seven")
            line.append(p)
            labels[i-1:i+1] = orbit[exponent % p]
        result.append(line)
    require(labels[::2] == labels[1::2], "bottom caps from box orbits")
    return result


def verify_reflections(rows, n, relators):
    require(n == len(relators) == 452, "base presentation size")
    caps = cap_matrices(FORM)
    images = check_presentation(n, relators, caps)
    expected = [caps[0], caps[1], caps[3], multiply(multiply(caps[2], caps[3]), caps[2])]
    require([images[abs(w[0])] for w in relators[-4:]] == expected, "bottom matrices")
    table = periods(rows, caps)
    require(table[0] == [2, 2, 3], "first row")
    histogram = Counter(p for line in table for p in line)
    require(histogram == {1: 15, 2: 30, 3: 59, 4: 5, 7: 6}, "115 box periods")

    # Test the induction with both positive and negative changes at once.
    varied = [[(i, z + (-1 if r % 2 else 1)*2*p)
               for (i, z), p in zip(row, line, strict=True)]
              for r, (row, line) in enumerate(zip(rows, table, strict=True))]
    check_presentation(*wirtinger_relators(varied), caps)
    require(periods(varied, caps) == table, "same inputs after period shifts")
    # Off-period changes need not preserve this specific representation.
    changed = [list(row) for row in rows]
    changed[0][-1] = (6, 4)
    try:
        check_presentation(*wirtinger_relators(changed), caps)
    except AssertionError as error:
        require(str(error) == "nontrivial relator", "negative control failure mode")
    else:
        raise AssertionError("negative control also closed")
    return table


def write_gap_trial(n, relators):
    print(f'F:=FreeGroup({n});; U:=GeneratorsOfGroup(F);;')
    print(f'w:={relators};;')
    print('R:=List(w, w0 -> Product(List(w0, x -> U[AbsInt(x)]^SignInt(x))));;')
    print(r'''
Print("GAP ", GAPInfo.Version, "\n");
for s in [[1,2,4],[2,3,4],[1,2,3,4]] do
    C:=CosetTableFromGensAndRels(U,R,U{s}:silent:=true,max:=20000);;
    if C=fail then
        Print(s," cap reached\n");
    else
        Print(s," index ",Length(C[1]),"\n");
    fi;
od;
QUIT;
''')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--gap-input', action='store_true', help='print the bounded GAP trial')
    parser.add_argument('--periods', action='store_true', help='print each row of least box periods')
    args = parser.parse_args()
    rows = twist_rows()
    assert len(rows) == 33
    assert all(abs(e) >= 3 for row in rows for _, e in row)
    components, subwords, even_gcds = trace_components(rows)
    assert components == [[1, 2, 5, 6], [3, 4, 7, 8]]
    assert subwords == {'A': [(2, 4), (2, -3), (3, 4)], 'B': [(1, 4), (1, 4), (2, 3)]}
    assert even_gcds == [1, 1, 1]
    n, relators = wirtinger_relators(rows)
    table = verify_reflections(rows, n, relators)
    if args.periods:
        for i, line in enumerate(table, 1):
            print(i, *line)
    elif args.gap_input:
        write_gap_trial(n, relators)
    else:
        print(f'components={components}; subbraids={subwords}; even-column gcds={even_gcds}')
        print(f'{len(rows)} twist rows; Wirtinger input {n} generators and {len(relators)} relators')
        print('PASS F_7 rank four, 452 relations, 115 twist periods and controls')
