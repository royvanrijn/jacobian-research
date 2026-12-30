"""Contraction comparisons at private fives. CPython 3.12, standard library."""
from collections import Counter

from check_kempe_adjacent import projected_basis, signatures
from check_kempe_charge import disk, failures, screen


def word(digits):
    return tuple(map(int, digits))


def check_tips(live, groups):
    stars = [w for w in live if len(set(w[::2])) == 1]
    assert stars == list(map(word, ('0101010102', '0101020203', '0102020102')))
    for left, right, h in [('0120232013', '0120231323', 3),
                           ('0123212013', '0121030231', 2)]:
        smaller = groups[word(left), h]
        larger = groups[word(right), h]
        assert len(smaller) == 2 and smaller <= larger
    return stars


def check(link, expected):
    s = word(link)
    n, adj, rim = disk(s)
    (_, live), = screen(n, [s])
    assert all(max(w) >= 2 for w in live)
    allowed = set(live)
    groups = {(w, h): {col for col in signatures(w, h)
                       if all(u in allowed for u, t in col)}
              for w in live for h in (1, 2, 3)}
    size, basis = projected_basis(live, groups)
    result = (n, len(live), *size, len(basis))
    print(link, result, flush=True)
    assert result == expected
    if link == '66667':
        assert rim == [11, 12, 13, 14, 9]
        stars = check_tips(live, groups)
    counts = [Counter() for row in basis]
    for w in live:
        if any(row[w] for row in basis):
            for e in failures(adj, w):
                for counter, row in zip(counts, basis, strict=True):
                    counter[e] += row[w]

    for row, counter in zip(basis, counts, strict=True):
        def weight(i, j):
            return counter[max(i, j), min(i, j)]

        y = rim[-1]
        spoke = weight(n, y)
        assert all(weight(n, i) == spoke for i in rim)
        delta = weight(y, rim[0]) + weight(y, rim[-2]) - 2*spoke
        if link in ('55667', '65567'):
            assert delta == spoke
        elif link == '56667':
            assert delta == spoke + 12*row[word('010102013')]
        elif link == '65667':
            assert delta == spoke + 24*row[word('010120123')]
        else:
            assert link == '66667'
            positive = ['0102102012', '0102320103', '0120121323', '0121021012',
                        '0120231323', '0121030231']
            negative = ['0120232013', '0123212013']
            total = sum(row[w] for w in stars)
            total += sum(row[word(p)] for p in positive)
            total -= sum(row[word(p)] for p in negative)
            assert delta == 24*total


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    check('55667', (8, 116, 348, 272, 262, 1))
    check('65567', (8, 112, 336, 267, 258, 1))
    check('56667', (9, 459, 1377, 1223, 1061, 2))
    check('65667', (9, 484, 1452, 1346, 1138, 3))
    check('66667', (10, 1804, 5412, 5884, 4308, 18))
