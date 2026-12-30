"""Finite tests for the first-pairing construction in Section 3.3."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import subprocess


def dot(a, b):
    return (a & b).bit_count() & 1


def extend(span, x):
    return span | {v ^ x for v in span}


def coordinates(vectors):
    coords = {0: 0}
    for v in vectors:
        if v not in coords:
            bit = len(coords)
            coords.update({w ^ v: i | bit for w, i in coords.items()})
    return coords


def wedge(a, b, d):
    return sum(((((a >> i) & (b >> j)) ^ ((b >> i) & (a >> j))) & 1) << k
               for k, (i, j) in enumerate(combinations(range(d), 2)))


def check_binary(h):
    # Bits 0 and 1 are x,p. The remaining h bits represent W.
    size = 1 << h
    columns = range(1, size)

    def T(w):
        # Multiplication by t modulo t^h + t + 1 in these dimensions.
        return (w << 1) ^ ((size + 3) if w & (size >> 1) else 0)

    toggles = []
    for w in columns:
        assert T(w) not in (0, w)
        forms, span = [], {0}
        for f in columns:
            if not dot(f, w) and f not in span:
                forms.append(f)
                span = extend(span, f)
        assert len(forms) == h - 1
        assert [v for v in columns if not any(dot(f, v) for f in forms)] == [w]
        f = next(f for f in forms if dot(f, T(w)))
        toggles.append(sum(dot(f, T(1 << i)) << (i + 2) for i in range(h)))

    code = {sum(dot(u, w) << j for j, w in enumerate(columns)) for u in range(size)}
    pairs = 0
    for z in range(4 * size):
        if not z & 3:
            continue
        coords = coordinates(v for v in range(4 * size) if not dot(z, v))
        assert len(coords) == 2 * size
        masks = []
        for w, mu in zip(columns, toggles):
            # Recover the plane directly and use whatever basis is found.
            plane = [v for v in range(1, 4 * size) if v >> 2 in (0, w) and v in coords]
            a, b, c = plane
            assert a ^ b == c
            masks.append(wedge(coords[a], coords[b], h + 1))
            shift = (dot(1, a) & dot(mu, b)) ^ (dot(1, b) & dot(mu, a))
            assert shift == dot(z, 2)
        # Each coordinate can be toggled separately, including repeated columns.
        copies = masks + [masks[0]]
        offset = sum(1 << i for i in range(1, len(copies), 2))
        translated = {((v | ((v & 1) << len(masks))) ^ (offset if z & 2 else 0))
                      for v in code}
        law = Counter()
        for form in range(1 << (h * (h + 1) // 2)):
            word = sum((dot(form, mask) ^ (dot(z, 2) & (i % 2))) << i
                       for i, mask in enumerate(copies))
            law[word] += 1
        assert law.keys() == translated and len(set(law.values())) == 1
        pairs += sum(law.values())
    print("height", h, "selected row and alternating form pairs", pairs)


def check_twists():
    run = subprocess.run(["gp", "-q", "-f", "-s", "256M", "bridge.gp"],
                         cwd=Path(__file__).parent, capture_output=True, text=True, check=True)
    if run.stderr or run.stdout.splitlines() != [
            "79 [0, 0, 0, 1]", "487 [0, 1, 1, 0]",
            "3659 [1, 0, 1, 1]", "7 [1, 1, 0, 0]",
            "38 pair dimensions and 16 full twists verified."]:
        raise RuntimeError(run.stderr + run.stdout)
    print(run.stdout, end="")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for h in (2, 3, 4):
        check_binary(h)
    check_twists()
