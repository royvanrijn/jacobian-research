from collections import Counter
from pathlib import Path
from pair import intersections, canon


def change(row, k):
    a, b, c, d, e, f = row
    return [
        a + k * b + k * k * c + k**2 * d + k**3 * e + k**4 * f,
        b + 2 * k * d + k**2 * e,
        c + k * e + 2 * k * k * f,
        d,
        e,
        f,
    ]


def crossings(qs):
    if not qs:
        return {}
    k = 0
    while not all(change(q, k)[0] for q in qs):
        k += 1
    pts = intersections([change(q, k) for q in qs])
    print(len(pts), Counter(pts.values()), "coordinate", k, flush=True)
    return {canon(a, b + k * a, c + k * k * a): n for (a, b, c), n in pts.items()}


if __name__ == "__main__":
    qs = [tuple(map(int, l.split())) for l in Path("qf").read_text().splitlines()]
    out = crossings(qs)
    with open("allpts", "w") as f:
        for p, n in sorted(out.items()):
            print(*p, n, file=f)
