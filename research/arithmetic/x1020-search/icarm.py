"""Compare the X1020 roster with ICARM's overall rank-at-least fields."""

import argparse
import csv
import json
import sys
from hashlib import sha256
from math import log, prod
from pathlib import Path

from score import fibre, pari
from verify import HERE, records

FIELDS = ("log_N", "log_abs_D", "Faltings", "naive")
pari.set_real_precision(80)
minimal = pari("x->ellminimalmodel(ellinit(x))")
invariants = pari("e->[e.c4,e.c6,e.disc,-log(abs(imag(conj(e.omega[1])*e.omega[2])))/2]")


def measure(pair, primes):
    e = minimal(list(fibre(*pair)))
    c4, c6, delta, height = invariants(e)
    c4, c6, delta = int(c4), int(c6), abs(int(delta))
    N = None
    if primes:
        support = set(map(int, primes))
        rest = delta
        for p in support:
            if p < 2 or not pari(p).isprime() or rest % p:
                raise ArithmeticError("bad prime")
            while rest % p == 0:
                rest //= p
        if rest != 1:
            raise ArithmeticError("incomplete support")
        N = prod(p ** int(e.elllocalred(p)[0]) for p in support)
    return (c4, c6), [N, delta, float(height), max(abs(c4) ** 3, c6**2)]


def board_entry(d):
    c4, c6 = map(int, d["curve_key"].split(":"))
    return (
        d["id"],
        d["rank_lower_bound"],
        (c4, c6),
        [
            int(d["conductor"]) if d["conductor"] else None,
            abs(int(d["discriminant"])),
            float(d["faltings_height"]),
            max(abs(c4) ** 3, c6**2),
        ],
    )


def compare(live_rows, observations):
    """Use actual database values, with integers for all fields except the period height."""
    for d in live_rows:
        if d["id"] in {8519, 9086, 8953, 8180}:
            E = pari.ellinit([int(x) for x in d["ainvs"]])
            c4, c6, delta, F = invariants(E)
            if (
                abs(int(delta)) != abs(int(d["discriminant"]))
                or abs(float(F) - float(d["faltings_height"])) > 1e-8
                or abs(log(max(abs(int(c4)) ** 3, int(c6) ** 2)) - float(d["naive_height"])) > 1e-8
                or prod(int(p) ** int(E.elllocalred(int(p))[0]) for p in d["bad_primes"])
                != int(d["conductor"])
            ):
                raise ArithmeticError("ICARM convention mismatch")
    db = [board_entry(d) for d in live_rows]
    cohorts = {}
    for rank in sorted({r for r, _, _ in observations.values()}):
        group = [d for d in db if d[1] >= rank]
        winners = []
        for i in range(4):
            record = min((x for x in group if x[3][i] is not None), key=lambda x: x[3][i])
            winners.append([record[0], record[3][i]])
        cohorts[str(rank)] = {"size": len(group), "minima": winners}
    index = {row["curve_key"]: row["id"] for row in live_rows}
    matches = {}
    places = {}
    for r, (rank, (c4, c6), values) in observations.items():
        key = f"{c4}:{c6}"
        if key in index:
            matches[r] = index[key]
        if rank >= 26:
            places[r] = [
                1 + sum(x[1] >= rank and x[3][i] is not None and x[3][i] < value for x in db)
                for i, value in enumerate(values)
            ]
    return {"count": len(live_rows), "cohorts": cohorts, "places": places, "matches": matches}


def roster(additional):
    support = {
        "/".join(map(str, d["r"])): [p for p, _, _ in d["bad"]]
        for f in ("signs.json", "promotion.json")
        for d in json.loads((HERE / f).read_text())
        if d.get("bad")
    }
    support.update(additional)
    result = {}
    for d in records():
        key = "/".join(map(str, d["r"]))
        result[key] = (d["lower_bound"], *measure(d["r"], support.get(key)))
    return result


def display(i, value):
    if value is None:
        return ""
    return f"{(value if i == 2 else log(value)):.8f}"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--database",
        type=Path,
        help="Compare to a full ICARM database.json instead of the saved minima.",
    )
    args = parser.parse_args()
    saved = json.loads((HERE / "icarm.json").read_text())
    rows = roster(saved["additional_support"])
    comparison = saved["comparison"]
    if args.database:
        data = args.database.read_bytes()
        comparison = compare(json.loads(data)["curves"], rows)
        digest = sha256(data).hexdigest()
        if digest == saved["sha256"] and comparison != saved["comparison"]:
            raise ArithmeticError("comparison changed on identical input")
        print("database SHA-256", digest, file=sys.stderr)
    output = csv.writer(sys.stdout, lineterminator="\n")
    output.writerow(
        [
            "numerator",
            "denominator",
            "rank_lower_bound",
            *FIELDS,
            *["best_" + f for f in FIELDS],
            *["best_id_" + f for f in FIELDS],
        ]
    )
    counts = [0] * 4
    for r, (rank, _, values) in rows.items():
        minima = comparison["cohorts"][str(rank)]["minima"]
        for i, v in enumerate(values):
            if v is None:
                continue
            counts[i] += 1
            if v <= minima[i][1]:
                print("match or improvement", r, FIELDS[i], file=sys.stderr)
        output.writerow(
            [
                *r.split("/"),
                rank,
                *[display(i, x) for i, x in enumerate(values)],
                *[display(i, x[1]) for i, x in enumerate(minima)],
                *[x[0] for x in minima],
            ]
        )
    print(
        "counts",
        dict(zip(FIELDS, counts)),
        "places",
        comparison["places"],
        "matches",
        comparison["matches"],
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
