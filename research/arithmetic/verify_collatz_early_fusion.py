"""Finite checks for the range and early fusion arguments. CPython 3.12."""
from collections import Counter

from verify_collatz_variations import run, shortcut


def aligned(steps=22):
    """Count complete aligned blocks exactly via a meet-in-the-middle grid."""
    low = steps//2
    table = [run(x, low) for x in range(1 << low)]
    high = steps-low
    second = [run(x, high) for x in range(1 << high)]
    powers = [3**j for j in range(steps+1)]
    counts = [0]*5
    first = [None]*5
    for v in range(1 << high):
        row = []
        for y, q in table:
            u, x = divmod(y+powers[q]*v, 1 << high)
            z, r = second[x]
            row.append((z+powers[r]*u, q+r))
        for k in range(1, len(counts)):
            row = [a if a == b else None for a, b in zip(row[::2], row[1::2])]
            counts[k] += len(row)-row.count(None)
            if first[k] is None:
                for i, label in enumerate(row):
                    if label is not None:
                        first[k] = (v << low)+(i << k)
                        assert len({run(first[k]+j, steps) for j in range(1 << k)}) == 1
                        break
    print("Aligned, horizon", steps)
    for k in range(1, len(counts)):
        print(1 << k, counts[k], "of", 1 << (steps-k), "first", first[k])
    return counts[1:]


def walk_visits():
    # Green kernel for the embedded walk with absorbing endpoints.
    for B in range(2, 45):
        for j in range(1, B):
            green = [2*min(i, j)*(B-max(i, j)) for i in range(B+1)]
            for i in range(1, B):
                assert 2*green[i]-green[i-1]-green[i+1] == 2*B*(i == j)
                assert green[i] <= 2*i*B
    for d in range(2, 301):
        for k in range(1, d//2+1):
            js = range(d-k+1, d+k)
            holds = sum(((3**j-1) & -(3**j-1)).bit_length()+1 for j in js)
            assert holds <= 5*len(js)+(d+k).bit_length()


def stopped_lists():
    # At time 5, select a sorted list, stop based on the two extremes.
    # Average the variation and the actual departures over all fresh bits.
    totals = Counter()
    for width in (2, 3, 5, 8, 13, 16, 24, 32):
        for prefix in range(32):
            labels = {}
            for a in range(width):
                y, q = run(prefix+a, 5)
                labels.setdefault((q, y), a)
            order = sorted(labels, key=lambda key: (key[0], labels[key]))
            g = order[-1][0]-order[0][0]
            neg = departures = signed = 0
            for suffix in range(256):
                paths = [(y+3**q*suffix, q) for q, y in order]
                for step in range(9):
                    if step == 8 or paths[-1][1]-paths[0][1] != g:
                        break
                    departures += sum(p == q and (x-y) % 2
                                      for (x, p), (y, q) in zip(paths, paths[1:]))
                    paths = [(shortcut(x), q+(x & 1)) for x, q in paths]
                counts = [q for x, q in paths]
                loss = sum(max(0, p-q) for p, q in zip(counts, counts[1:]))
                endgap = counts[-1]-counts[0]
                assert max(counts)-min(counts) <= endgap+2*loss
                # Check both boundary corrections on overlapping sublists.
                split = len(paths)//2
                lo, hi = counts[:split+1], counts[split:]
                low_loss = sum(max(0, p-q) for p, q in zip(lo, lo[1:]))
                high_loss = sum(max(0, p-q) for p, q in zip(hi, hi[1:]))
                assert min(lo) >= counts[0]-low_loss
                assert max(hi) <= counts[-1]+high_loss
                signed += endgap
                neg += loss
                totals['tests'] += 1
                totals['inversions'] += loss > 0
                totals['drops'] += endgap < g
            assert signed == 256*g
            assert 2*neg == departures
    print("Stopped tests", dict(totals))
    assert totals['inversions'] and totals['drops']


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    walk_visits()
    stopped_lists()
    assert aligned() == [1168973, 74340, 3296, 1]
