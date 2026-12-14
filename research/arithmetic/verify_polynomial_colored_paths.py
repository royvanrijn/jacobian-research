#!/usr/bin/env python3
"""Exhaust the small word graphs in the colored path proof."""
from itertools import permutations


def connected(t, d):
    alphabet = set(range(2 * t))
    start = tuple(2 * (i % t) + i // t for i in range(d + 1))
    seen = {start}
    queue = [start]
    for word in queue:
        neighbors = [word[::-1]]
        # Drop only after adding. Neither endpoint can be reused immediately.
        for x in alphabet.difference(word):
            if x // 2 != word[-1] // 2:
                neighbors.append(word[1:] + (x,))
            if x // 2 != word[0] // 2:
                neighbors.append((x,) + word[:-1])
        for v in neighbors:
            if v not in seen:
                seen.add(v)
                queue.append(v)
    # Independent domain test, including every ordering of both copies.
    size = 0
    for word in permutations(range(2 * t), d + 1):
        if all(x // 2 != y // 2 for x, y in zip(word, word[1:])):
            size += 1
            if word not in seen:
                raise ArithmeticError(("unreached", t, d, word))
    if size != len(seen):
        raise ArithmeticError(("illegal vertex", t, d, size, len(seen)))
    return size


if __name__ == "__main__":
    for colors in range(3, 6):
        print(colors, [connected(colors, d) for d in range(1, colors + 1)])
