"""Finite integer checks for COLLATZ_TERNARY_DELAY.md, with no bound on w."""
from itertools import count


def cut(root, odds):
    """Minimum inverse length for the given number of odd inverses."""
    layer = {(root, 0)}
    for d in count():
        if any(q == odds for _, q in layer):
            return d
        layer = {(2*x, q) for x, q in layer} | {
            ((2*x-1)//3, q+1) for x, q in layer if x % 3 == 2
        }


def prediction(root, m, k, r):
    delta = cut(root, k+r) - m
    assert 2**delta > 3**r
    for a in count(1):
        if 3**(r+a) > 2**(delta+a):
            return delta+a


def inverse_rows(y, step, w, stride):
    # Current source y + step*z and multiplier w + stride*z, z >= 0.
    yield 2*y, 2*step, w, stride
    if step % 3 == 0:
        if y % 3 == 2:
            yield (2*y-1)//3, 2*step//3, w, stride
    else:
        i = (2-y)*step % 3  # step is its own inverse modulo 3
        yield (2*(y+i*step)-1)//3, 2*step, w+i*stride, 3*stride


def first_lag(b, root, m, k, r, bound):
    scale = 2**m * 3**r
    layer = [(root+3**(k+r), 3**(k+r), 1, 1)]
    for j in range(m+bound+1):
        for y, step, w, stride in layer:
            diff = y-b-scale*w
            gain = scale*stride-step
            if diff < 0 or gain > 0:
                z = 0 if diff < 0 else diff//gain+1
                source = y+step*z
                mult = w+stride*z
                assert 0 < source < b+scale*mult
                x = source
                for _ in range(j):
                    x = (3*x+1)//2 if x % 2 else x//2
                assert x == root+3**(k+r)*mult
                return j-m
        layer = [row for arm in layer for row in inverse_rows(*arm)]
    raise AssertionError("no witness up to predicted clock")


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for b, root, m, k in [(1, 1, 0, 0), (7, 7, 0, 0), (7, 11, 1, 1)]:
        results = []
        for r in range(1, 8):
            predicted = prediction(root, m, k, r)
            actual = first_lag(b, root, m, k, r, predicted)
            assert actual == predicted, (b, m, r, predicted, actual)
            results.append(actual)
        print(b, m, results)


if __name__ == "__main__":
    main()
