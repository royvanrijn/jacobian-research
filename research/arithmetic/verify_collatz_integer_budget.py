"""Exact integer Collatz budgets. No dependencies. Use --start N --units K."""
import argparse


def transition(x, threshold):
    """Return next state, next record threshold and the local ratio n/d."""
    assert x > 1 and x < threshold
    odd = x % 2
    y = (3*x+1)//2 if odd else x//2
    b, c = 30*x+1, 30*y+1
    n = (1+2*odd)*b**4*(c**3-31**3)
    d = 2*c**4*(b**3-31**3)
    if y >= threshold:
        d *= 5
        threshold *= 5
    assert y < threshold and 0 <= n < d
    return y, threshold, n, d


def initial_threshold(x):
    power = 5
    while power <= x:
        power *= 5
    return power


def try_budget(start, units, finish=False):
    """Return (success, steps, last state, units left). Allow zero on arrival."""
    x = start
    threshold = initial_threshold(x)
    spent_steps = 0
    while x > (1 if finish else start-1):
        if units == 0:
            return False, spent_steps, x, 0
        x, threshold, n, d = transition(x, threshold)
        units = units*n//d
        spent_steps += 1
    return True, spent_steps, x, units


def least_on_path(start, cap, finish=False):
    """Analyze the observed path, returning None if the endpoint is not seen."""
    x = peak = start
    threshold = initial = initial_threshold(x)
    records = 0
    weight = 0
    edges = []
    for _ in range(cap):
        weight += threshold//initial
        old = threshold
        x, threshold, n, d = transition(x, threshold)
        records += threshold != old
        peak = max(peak, x)
        edges.append((n, d))
        if x == 1 or (not finish and x < start):
            break
    else:
        return None
    k = 1
    for n, d in reversed(edges[:-1]):
        k = (k*d+n-1)//n
    assert 5*weight <= 6*k and 5*k <= 8*weight
    return k, len(edges), peak, weight, records


def audit():
    for finish in (False, True):
        total = 0
        worst = (0, 0)
        for start in range(2, 4097):
            info = least_on_path(start, 1024, finish)
            assert info
            k, length, peak, weight, records = info
            assert try_budget(start, k, finish)[:2] == (True, length)
            assert not try_budget(start, k-1, finish)[0]
            total += k
            worst = max(worst, (k, start))
        print("to 1" if finish else "first descent", "total", total,
              "largest (cost, start)", worst)
    for start in (7, 27, 97, 871):
        print(start, "first descent", least_on_path(start, 1024),
              "to 1", least_on_path(start, 1024, True))
    # Exact parity distribution over whole dyadic intervals.
    for b in range(2, 14):
        masks = set()
        for start in range(1 << b, 2 << b):
            x = start
            word = 0
            gain = 1
            for i in range(b):
                odd = x % 2
                word = 2*word+odd
                x = (3*x+1)//2 if odd else x//2
                gain *= 1+2*odd
                assert gain*start <= (x << (i+1)) <= 2*gain*start
            masks.add(word)
        assert len(masks) == 1 << b
    # Compare clipped sums found by a single forward cutoff per input
    # with a direct count of failures for each smaller allowance.
    for b in (6, 8, 10):
        cap = 32
        clipped = by_tail = 0
        for start in range(1 << b, 2 << b):
            info = least_on_path(start, cap)
            clipped += min(info[0], cap) if info else cap
            by_tail += sum(not try_budget(start, k)[0] for k in range(cap))
        assert clipped == by_tail
        print("dyadic exponent", b, "total clipped at 32", clipped)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--start", type=int)
    parser.add_argument("--units", type=int)
    parser.add_argument("--to-one", action="store_true")
    args = parser.parse_args()
    if args.start is None and args.units is None:
        audit()
    elif args.start is None or args.units is None or args.start < 2 or args.units < 0:
        parser.error("Provide a start >= 2 and a budget >= 0.")
    else:
        success, steps, last, left = try_budget(args.start, args.units, args.to_one)
        print("reached target" if success else "exhausted", "steps", steps,
              "last state", last, "units left", left)
        if success:
            print("minimum units", least_on_path(args.start, steps, args.to_one)[0])
