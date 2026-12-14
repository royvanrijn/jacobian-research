"""Finite tests of exact powers-of-five costs for shortcut Collatz."""
from verify_collatz_integer_budget import transition, initial_threshold


def prefix(a, limit):
    """Compare every prefix against the independently evaluated reverse recursion."""
    x = a
    threshold = base = initial_threshold(a)
    edges = []
    charge = 0
    deadline = None
    first = None
    trace = []
    for i in range(limit):
        weight = threshold//base
        trace.append((x % 2, threshold, weight))
        x, new, n, d = transition(x, threshold)
        # q = n/d and U_next/U_now = (new/threshold)*q.
        factor = new//threshold
        bound = charge + weight*(d//(d-factor*n))
        deadline = bound if deadline is None else min(deadline, bound)
        charge += weight
        exact = 1
        for num, den in reversed(edges):
            exact = (den*exact+num-1)//num
        assert exact >= charge
        assert (exact == charge) == (charge <= deadline)
        if exact != charge and first is None:
            first = (i+1, charge, deadline, exact)
        edges.append((n, d))
        threshold = new
        if x < a:
            break
    return x, exact, charge, first, trace


def audit():
    count = prefixes = excess = unpaid = 0
    for b in range(2, 8193):
        x = b
        total = weights = steps = running = 0
        while 2*x > b:
            y, c, w, first, trace = prefix(x, 1024)
            assert y < x
            if x == b:
                count += 1
                prefixes += len(trace)
                excess += first is not None
                if b in (3, 27, 79, 871):
                    print("start, cost, sum, first excess", b, c, w, first)
            total += c
            weights += w
            x = y
            for _, _, weight in trace:
                steps += 1
                running += weight
                if 120*3**steps <= (120+b)*2**steps:
                    assert running <= b//6
            assert running == weights
            if weights <= b//6:
                assert total == weights
        assert (total <= b//6) == (weights <= b//6)
        unpaid += total > b//6
    print("first legs", count, "prefixes", prefixes, "final excesses", excess,
          "unpaid phases", unpaid)


def lifted_traces():
    # Compare nearby lifts of every parity word, away from record boundaries.
    h = 12
    words = set()
    for b in range(1 << 60, (1 << 60)+(1 << h)):
        def collect(x):
            rows = []
            while len(rows) < h:
                x, cost, w, first, trace = prefix(x, h-len(rows))
                assert first is None and cost == w
                rows.extend((j == 0, *r) for j, r in enumerate(trace))
            return rows

        one = collect(b)
        two = collect(b+(1 << h))
        assert one == two
        words.add(tuple(bit for _, bit, _, _ in one))
    assert len(words) == 1 << h
    print("paired complete parity words", len(words))


if __name__ == "__main__":
    audit()
    lifted_traces()
