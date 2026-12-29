"""Nonsquarefree curves with rational two-torsion in the pinned conductor range."""
import argparse
import json
import re
from concurrent.futures import ThreadPoolExecutor
from itertools import product

from pathlib import Path

from verify import batch_records
from squarefree import HERE, descent, label, prime_powers, records, require


def bound(N):
    powers = dict(prime_powers(N))
    f = min(powers.pop(2, 0), 3)
    additive = [p for p, e in powers.items() if e > 1]
    require(all(powers[p] == 2 for p in additive), N)
    mult = [p for p, e in powers.items() if e == 1]
    a, m = len(additive), len(mult)
    j = (0, 1, 0, 2)[f]
    # Enlarge R in (Des) to every odd additive prime. This only increases h.
    values = [1]
    for p in additive:
        star = p if p % 4 == 1 else -p
        values += [x * star for x in values]
    size = sum(D > 0 and (not j or D % 8 == 1)
               and all(pow(D, (q-1)//2, q) == 1 for q in mult) for D in values)
    require(size and size & (size-1) == 0, (N, size))
    h = size.bit_length()-1
    return f, a, a+m+j-1+h, h


def test(rows, jobs):
    blocks = [rows[i:i+200] for i in range(0, len(rows), 200)]
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        for block, data in zip(blocks, pool.map(descent, blocks)):
            for x, (N, order, t, lo, hi, z, points) in zip(block, data):
                require(N == x["conductor"] and order == x["torsion"], label(x))
                require(t in (1, 2) and len(points) == 2**t - 1, label(x))
                require(lo <= x["rank"] <= hi, label(x))
                f, a, upper, h = bound(N)
                if f == 2:
                    require(t == 1 and not points[0][0] and 2 not in points[0][1], label(x))
                u, degree = hi + z, x["degree"]
                v = (degree & -degree).bit_length() - 1
                require(x["rank"] <= u <= min(upper, v), (label(x), upper, u, v))
                x.update(u=u, f=f, a=a, h=h, v=v, upper=upper)


def table(rows):
    for f, group in product(range(4), range(2)):
        part = [x for x in rows if x["f"] == f and int(x["a"] >= 2) == group]
        extra = [x for x in part if x["u"] > x["rank"]]
        first = min(extra, key=lambda x: (x["v"]-x["u"], x["conductor"], label(x)))
        link = re.sub(r"^(\d+)\.([a-z]+)(\d+)$", r"\\curve{\1}{\2}{\3}", label(first))
        fields = [str(f) if f < 3 else r"\(\ge3\)", r"\(\ge2\)" if group else r"\(<2\)",
                  len(part), len(extra), sum(x["h"] > 0 for x in part),
                  sum(x["u"] == x["upper"] for x in part),
                  sum(x["v"] == x["u"] for x in part), link, first["u"], first["v"]]
        yield " & ".join(map(str, fields)) + r" \\"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", nargs="?", type=Path, help="recompute the full table from ecdata")
    parser.add_argument("--live", action="store_true", help="repeat the eight-label LMFDB query")
    parser.add_argument("--jobs", type=int, default=2)
    args = parser.parse_args()
    fixture = json.loads((HERE / "nonsquarefree.json").read_text())
    examples = batch_records(fixture, 1, 8, False, 2 if args.live else None)
    reference = (HERE / "nonsquarefree.tex").read_text()
    expected = {}
    for line in reference.splitlines():
        a, b, c = re.search(r"\\curve\{(\d+)\}\{([a-z]+)\}\{(\d+)\}", line).groups()
        expected[f"{a}.{b}{c}"] = tuple(map(int, line.rstrip(" \\").split(" & ")[-2:]))
    require(set(expected) == set(map(label, examples)), "LMFDB example labels")
    if args.cache is None:
        test(examples, args.jobs)
        for x in examples:
            require((x["u"], x["v"]) == expected[label(x)] and x["u"] > x["rank"], label(x))
            print(label(x), "rank", x["rank"], "u", x["u"], "v", x["v"])
        return
    args.cache.mkdir(exist_ok=True, parents=True)
    rows = [x for x in records(args.cache) if not x["torsion"] % 2
            and any(e > 1 for p, e in prime_powers(x["conductor"]))]
    require(len(rows) == 71310, "nonsquarefree population")
    direct = {label(x): x for x in examples}
    require({label(x): x for x in rows if label(x) in direct} == direct, "LMFDB versus ecdata")
    test(rows, args.jobs)
    tex = "\n".join(table(rows)) + "\n"
    print(tex, end="")
    print("Rank zero and a < 2", sum(not x["rank"] and x["a"] < 2 for x in rows))
    print("Equalities u = v(m)", sum(x["u"] == x["v"] for x in rows))
    print("Observed u > v(m)", sum(x["u"] > x["v"] for x in rows))
    # The stronger comparison to m alone loses one at level 24 (§14.7).
    dyadic = [x for x in rows if x["f"] == 3 and x["a"] == 0]
    failures = [label(x) for x in dyadic
                if x["v"] < sum(p != 2 and e == 1 for p, e in prime_powers(x["conductor"]))]
    require(len(dyadic) == 22810 and failures == ["24.a4"], "level-24 control")
    print("Dyadic comparison to m", len(dyadic), "failures", failures)
    require(tex == reference, "table mismatch")


if __name__ == "__main__":
    main()
