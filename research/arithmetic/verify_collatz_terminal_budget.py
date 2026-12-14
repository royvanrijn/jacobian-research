"""Exact finite checks for the Collatz budget to the minimum. Python 3."""
from verify_collatz_pooled_budget import leg


def step(x):
    return (3*x+1)//2 if x & 1 else x//2


def checks():
    # Build the exact total and an independent path of new minima.
    costs = [0, 0]
    legs = [None, None]
    splits = 0
    peak = 0
    for b in range(2, 8193):
        y, cost = leg(b, 1024)
        legs.append((y, cost))
        costs.append(cost + costs[y])
        if b % 2 == 0:
            assert costs[b] == 1 + costs[b//2]
            continue
        x = minimum = b
        charge = 0
        # Every odd record is a first odd landing for a range of barriers.
        for _ in range(1024):
            x = step(x)
            if x < minimum:
                assert legs[minimum][0] == x
                charge += legs[minimum][1]
                minimum = x
                if x & 1:
                    splits += 1
                    assert costs[b] == charge + costs[x]
            if x == 1:
                break
        assert x == 1 and charge == costs[b]
        peak = max(peak, charge)
    print("first odd landing splits", splits, "maximum total", peak)
    print("total costs", [(b, costs[b]) for b in (27, 79, 123, 871)])
    assert costs[79] == 72 and costs[27] > 26

    # First hit at or below bit length. Count costs strictly over the cap.
    for d in (8, 10, 12):
        hist = []
        for b in range(1 << d, 2 << d):
            y, total = b, 0
            while y > d:
                y, c = legs[y]
                total += c
            assert total+costs[y] == costs[b]
            hist.append(total)
        print("d", d, "costs over 32,128,512",
              [sum(c > k for c in hist) for k in (32, 128, 512)])


def forced_climbs():
    # Exhaust all 15-bit parity words. Test the direction of the crossing
    # estimate without assumptions about any later parity bits.
    from fractions import Fraction
    length, height = 15, 4
    words = set()
    charged = 0
    starts = set()
    for b in range(1 << 40, (1 << 40)+(1 << length)):
        x, gain, record = b, Fraction(1), Fraction(1)
        word = 0
        start = b
        crossed = False
        for i in range(1, length+1):
            bit = x % 2
            word = (word << 1) + bit
            x = step(x)
            gain *= Fraction(1+2*bit, 2)
            assert (gain < record) == (x < start)
            if gain < record:
                start, record, crossed = x, gain, False
            if not crossed and gain >= height*record:
                crossed = True
                assert x >= height*start
                y, c = leg(start, 1024)
                assert 6*c >= height*(height.bit_length()-1)
                assert y < start
                charged += 1
                starts.add(b)
        words.add(word)
    assert len(words) == 1 << length
    print("parity words", len(words), "crossings", charged, "distinct starts", len(starts))


if __name__ == "__main__":
    checks()
    forced_climbs()
