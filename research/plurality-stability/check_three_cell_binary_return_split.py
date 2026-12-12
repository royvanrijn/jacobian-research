"""Exact overlap enumeration for BR2 and optional floating point controls."""

import argparse
from itertools import permutations, product


def opposite(word, order):
    if len(set(word)) != 3:
        return False
    return word[1] == order[(order.index(word[0]) - 1) % 3]


def verify():
    if not __debug__:
        raise RuntimeError("Run without -O")
    cases = 0
    for order in permutations(range(3)):
        for ref in product(range(3), repeat=3):
            ranks = tuple(map(order.index, ref))
            if ranks != tuple(sorted(ranks)):
                continue
            for actual in product(range(3), repeat=3):
                changed = [j for j in range(3) if ref[j] != actual[j]]
                count = len(changed)
                hits = []
                for j in changed:
                    trial = list(ref)
                    trial[j] = actual[j]
                    if opposite(trial, order):
                        hits.append(j)
                assert len(hits) <= 1
                event = opposite(actual, order)
                for keep in product((False, True), repeat=count):
                    chosen = [k for k, yes in zip(changed, keep) if yes]
                    direct = sum(j in chosen for j in hits) * (2-count)
                    old = sum(j in chosen for j in hits) - len(chosen)*(count-1)
                    assert old <= direct <= int(event)
                    if chosen == changed:
                        assert direct == int(event and count == 1) - int(hits != [] and count == 3)
                    cases += 1
    assert cases == 7500
    print("BR2 order, assignment and selector cases:", cases)


def pilot():
    """Scrambled Sobol pilot in three cyclic pairs of sectors. No error bounds."""
    import numpy as np
    from scipy.special import ndtri
    from scipy.stats import qmc

    # For |X| < h and angular distance < .2 from the nearest sector
    # edge, change to the spectator of that edge. Keep all other labels.
    for r in (.899, .95, .99):
        h = np.sqrt(1-r*r)
        step = 2*np.pi/3
        summed = np.zeros(7)
        for block in range(32):
            seq = qmc.Sobol(4, scramble=True, seed=123+13*block)
            x, y, a, b = ndtri(seq.random_base2(17)).T
            u = np.array([r*x-h*a, x, r*x+h*a])
            v = np.array([r*y-h*b, y, r*y+h*b])
            phase = np.arctan2(v, u)/step + .5
            ref = np.floor(phase).astype(int) % 3
            changed = np.hypot(u, v) < h
            up = changed & (phase % 1 < .2/step)
            down = changed & (phase % 1 > 1-.2/step)
            actual = (ref + up - down) % 3
            count = (actual != ref).sum(axis=0)
            # Scores in direction Z are proportional to 2a, -a+sqrt(3)b, -a-sqrt(3)b.
            sign = np.where(b*(3*a*a-b*b) > 0, -1, 1)

            def event(i, j, k):
                return (i != j) & (i != k) & (j != k) & ((i+sign-j) % 3 != 0)

            def steps(labels):
                return (labels[0] != labels[1]).sum() + (labels[1] != labels[2]).sum()

            assert not event(*ref).any()
            deficit = (steps(actual)-steps(ref))/2
            ret = ((actual[0] == actual[2]) & (actual[0] != actual[1])).sum()
            missed = event(*actual).sum()
            raw = deficit-ret-missed
            hits = np.zeros_like(count)
            for j in range(3):
                trial = list(ref)
                trial[j] = actual[j]
                hits += event(*trial)
            old = (hits-count*(count-1)).sum()
            direct = (hits*(2-count)).sum()
            summed += [count.sum()/3, deficit, ret, missed, raw, old, direct]
        print(r, "changed, D, R, O, F, old allowance, BR2 allowance")
        print(summed / 2**22)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilot", action="store_true", help="also run the nonrigorous overlap pilot")
    args = parser.parse_args()
    verify()
    if args.pilot:
        pilot()
