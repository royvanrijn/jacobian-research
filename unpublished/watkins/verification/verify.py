#!/usr/bin/env python3
"""Regenerate the Watkins tables using Cremona's LMFDB source and PARI/GP."""

import argparse
import csv
import hashlib
import json
import re
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor
from functools import cache
from math import gcd, isqrt
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent
REV = "6fedd3ab463a70e52061ebc0b04832ad19fd2e01"
HASHES = {
    "allcurves.00000-09999": "259f3846329395b371e8079c77a6f1097adaebc98a054974573e241416efa968",
    "allcurves.10000-19999": "8cb6f95c0a42e8ae575350e761b80870a64d3b9bb3bab698341b03b4b0cac1db",
    "allcurves.20000-29999": "3a2863d2b9a9f7e422dd237d265f203c6bfe4b0a9bfb61610248b31447a86378",
    "alldegphi.00000-09999": "89f4c055d668d7e7e55936bd5d391aaaa60df3133be8effc03394abcbc6ab7d5",
    "alldegphi.10000-19999": "e5ea90600f87e461b3c817e8154ac4f50003a1bb988c8209ea72c2443c0a433d",
    "alldegphi.20000-29999": "1452821e9e52a55c6451563516d9d37568508e780e5d08d1df57e661716c21d9",
    "alllabels.00000-09999": "bc06d9bd10dbba36ddb84ad2fc407d2a71c8c89f22361befae8eda08aa18a377",
    "alllabels.10000-19999": "d79a3deb15d35c7e4dd3480ea18452798b5c8e5662f8205427e5d985f8ded133",
    "alllabels.20000-29999": "0876b2a7cfd874a575af96cc02ea554fafd75fec8860e0bdb11cd4a6793f34ce",
}


def require(test, error):
    if not test:
        raise ValueError(error)


def records(cache):
    files = {k: {} for k in ["allcurves", "alldegphi", "alllabels"]}
    for name, checksum in HASHES.items():
        family, _block = name.split(".")
        path = cache / name
        if not path.exists():
            url = f"https://raw.githubusercontent.com/JohnCremona/ecdata/{REV}/{family}/{name}"
            with urlopen(url, timeout=120) as response:
                data = response.read()
            require(hashlib.sha256(data).hexdigest() == checksum, url)
            path.write_bytes(data)
        data = path.read_bytes()
        require(hashlib.sha256(data).hexdigest() == checksum, name)
        lines = [row.split() for row in data.decode().splitlines()]
        before = len(files[family])
        files[family].update({tuple(t[:3]): t[3:] for t in lines})
        require(len(files[family]) - before == len(lines), name)
    curves, degrees, labels = files.values()
    require(len(curves) == 199530, "population")
    require(curves.keys() == degrees.keys() == labels.keys(), "join")
    rows = []
    for k, (a, r, t) in curves.items():
        b, m = degrees[k]
        N, iso, i = labels[k]
        require(N == k[0] and a == b and 0 < int(N) < 30000 and int(m) > 0, k)
        rows.append(
            {
                "lmfdb_label": f"{N}.{iso}{i}",
                "conductor": int(N),
                "ainvs": json.loads(a),
                "rank": int(r),
                "torsion": int(t),
                "degree": int(m),
            }
        )
    require(len({x["lmfdb_label"] for x in rows}) == len(rows), "duplicate")
    return rows


def gp(part):
    script = (HERE / "curve.gp").read_text() + "\n"
    script += "".join(f"checkcurve({r['ainvs']});\n" for r in part)
    p = subprocess.run(
        ["gp", "-fq", "-s", "128M"], input=script, text=True, capture_output=True, check=True
    )
    require("***" not in p.stderr, p.stderr[:1000])
    result = list(map(json.loads, p.stdout.splitlines()))
    require(len(result) == len(part), "GP length")
    return result


def compute(rows, cache, jobs):
    path = cache / (
        "descent-"
        + hashlib.sha256((HERE / "curve.gp").read_bytes() + str(HASHES).encode()).hexdigest()
        + ".json"
    )
    if not path.exists():
        parts = [rows[i : i + 500] for i in range(0, len(rows), 500)]
        out = []
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            for i, block in enumerate(pool.map(gp, parts)):
                out.extend(block)
                if i % 10 == 0:
                    print("GP", len(out), flush=True)
        path.write_text(json.dumps(out))
    data = json.loads(path.read_text())
    return attach(rows, data)


def attach(rows, data):
    require(len(rows) == len(data), "GP rows")
    for x, (N, t, G, al, n, g, e, lo, hi, s, w, b, vodd) in zip(rows, data):
        require((N, t) == (x["conductor"], x["torsion"]) and lo <= x["rank"] <= hi, x)
        v = (x["degree"] & -x["degree"]).bit_length() - 1
        x.update(
            G=G,
            allen=al,
            n=n,
            g=g,
            e=e,
            s=s,
            w=w,
            v=v,
            b=b,
            extra_two=vodd,
            bound=s + b - 1 + vodd if G else x["rank"],
        )
    return rows


def grouping(x):
    if not x["G"]:
        return "Rational two-torsion"
    if x["G"] == 3:
        return "Cyclic cubic"
    if x["allen"]:
        return "Allen"
    return {0: "Good at two", 1: "Other multiplicative at two"}.get(x["n"], "Additive at two")


def label(x):
    return x["lmfdb_label"]


def sample_records(online):
    """Check all six inputs before sending the integer coefficients to GP."""
    fields = "lmfdb_label,ainvs,rank,degree,torsion,conductor"
    selected = json.loads((HERE / "selected.json").read_text())
    batches = json.loads((HERE / "extrapolation.json").read_text())
    rows, boundary, queried = {}, set(), set()
    for i, batch in enumerate([selected, *batches]):
        data = batch["data"]
        names = sorted({label(x) for x in data})
        require(len(names) == len(data) == (76 if i else 39), "LMFDB batch size")
        params = {
            "lmfdb_label": "py" + str({"$in": names}),
            "_fields": fields,
            "_format": "json",
        }
        url = "https://www.lmfdb.org/api/ec_curvedata/?" + urlencode(params)
        require(batch["url"] == url, "LMFDB query")
        if i:
            origin = "LMFDB ec_curvedata" if batch["timestamp"] else "JohnCremona/ecdata " + REV
            require(batch["source"] == origin, "sample provenance")
        if online:
            if i:
                time.sleep(15)
            with urlopen(url, timeout=60) as response:
                try:
                    raw = json.load(response)
                except json.JSONDecodeError as error:
                    raise ValueError("LMFDB returned a non-JSON page. Retry later or omit --live.") from error
            live = [{f: x[f] for f in fields.split(",")} for x in raw["data"]]
            require(sorted(live, key=label) == data, "live LMFDB discrepancy")
            print("LMFDB live fields agree:", len(data), raw["timestamp"], flush=True)
        for x in data:
            name = label(x)
            require(set(x) == set(fields.split(",")), name)
            require(re.fullmatch(r"\d+\.[a-z]+\d+", name), name)
            require(len(x["ainvs"]) == 5 and all(type(a) is int for a in x["ainvs"]), name)
            require(int(name.split(".")[0]) == x["conductor"] and x["degree"] > 0, name)
            require(rows.setdefault(name, x) == x, "conflicting LMFDB row")
            if batch["timestamp"]:
                queried.add(name)
            if i:
                boundary.add(name)
    require(len(rows) == 492 and len(boundary) == 456, "sample union")
    print("Frozen sample", len(rows), "direct LMFDB records", len(queried))
    return rows, {label(x) for x in selected["data"]}, boundary


def odd_discriminant_depth(a):
    a1, a2, a3, a4, a6 = a
    b2 = a1 * a1 + 4 * a2
    b4 = a1 * a3 + 2 * a4
    b6 = a3 * a3 + 4 * a6
    b8 = (b2 * b6 - b4 * b4) // 4
    d = abs(-b2 * b2 * b8 - 8 * b4**3 - 27 * b6**2 + 9 * b2 * b4 * b6)
    return ((d & -d).bit_length() - 1) % 2


def has_dyadic_root(a, b, c, d):
    """Test a primitive cubic on Z_2 by subdividing multiple-root disks."""
    for r in (0, 1):
        value = ((a * r + b) * r + c) * r + d
        if value % 2:
            continue
        derivative = (3 * a * r + 2 * b) * r + c
        if derivative % 2:
            return True
        if value % 4:
            continue  # The entire disk has value 2 mod 4.
        # Substitute r + 2y and discard the largest common power of two.
        t = 8 * a, 4 * (3 * a * r + b), 2 * derivative, value
        content = gcd(*t)
        if has_dyadic_root(*(u // (content & -content) for u in t)):
            return True
    return False


@cache
def prime_powers(n):
    factors = []
    p = 2
    while p * p <= n:
        if n % p == 0:
            power = 0
            while n % p == 0:
                n //= p
                power += 1
            factors.append((p, power))
        p += 1
    if n > 1:
        factors.append((n, 1))
    return factors


def check_image_and_allen(x):
    a1, a2, a3, a4, a6 = x["ainvs"]
    b2 = a1 * a1 + 4 * a2
    b4 = a1 * a3 + 2 * a4
    b6 = a3 * a3 + 4 * a6
    b8 = (b2 * b6 - b4 * b4) // 4
    D = -b2 * b2 * b8 - 8 * b4**3 - 27 * b6**2 + 9 * b2 * b4 * b6
    require(D != 0, x)
    factors = prime_powers(x["conductor"])
    n = dict(factors).get(2, 0)
    require(n == x["n"] and len(factors) == x["w"], x)
    G = 0 if x["torsion"] % 2 == 0 else (3 if D > 0 and isqrt(D) ** 2 == D else 6)
    require(x["G"] == G, x)
    allen = bool(G and n == 1)
    for p, power in factors:
        depth, unit = 0, D
        while unit % p == 0:
            depth += 1
            unit //= p
        require(depth > 0, x)
        if power == 1 and depth % 2 == 0:
            allen = False
    require(allen == x["allen"], x)
    if not G or n < 2:
        require(x["g"] == x["e"] == 0, x)
        return
    v = (D & -D).bit_length() - 1
    u = (D >> v) % 8
    square = v % 2 == 0 and u == 1
    # y = 4*x_E is integral for a local root of this monic polynomial.
    if has_dyadic_root(1, b2, 8 * b4, 16 * b6):
        g = 1 if square else (2 if v % 2 == 0 and u == 5 else 4)
    else:
        g = 3 if square else 6
    require(x["g"] == g, x)
    if n in (7, 8):
        require(g == 4 and (n == 7 or v % 2 == 1), x)
    if x["e"] == 8:
        require(g != 3, x)
    if x["e"] in (3, 6):
        require(g != 1, x)


def degree_checks(rows):
    # ellmoddegree returns m/c^2. Equality is a diagnostic on these examples only.
    inputs = "".join(f"print(ellmoddegree(ellinit({x['ainvs']})));\n" for x in rows)
    p = subprocess.run(
        ["gp", "-fq", "-s", "256M"], input=inputs, text=True, capture_output=True, check=True
    )
    require(not p.stderr, p.stderr[:1000])
    for x, value in zip(rows, p.stdout.splitlines(), strict=True):
        require(str(x["degree"]) == value, (x["lmfdb_label"], value))
    print("PARI degree quotients agree", len(rows))


def tables(rows, out, database, small):
    direct, examples, boundary = database
    witnesses = []

    def best(xs, bound):
        return min(
            xs, key=lambda x: (x["rank"] == 0, x["v"] - bound(x), x["conductor"], x["lmfdb_label"])
        )

    def basic(x):
        return x["s"] if x["G"] else x["rank"]

    def allen(x):
        return x["s"] + x["w"] - 1

    def emit_tex(name, cells):
        (out / name).write_text("".join(" & ".join(map(str, row)) + r" \\" + "\n" for row in cells))

    def witness(x, *, selected=True):
        if selected and x not in witnesses:
            witnesses.append(x)
        label = x["lmfdb_label"]
        match = re.fullmatch(r"(\d+)\.([a-z]+)(\d+)", label)
        require(match, label)
        return r"\curve{{{}}}{{{}}}{{{}}}".format(*match.groups())

    for x in rows:
        check_image_and_allen(x)
        require(x["v"] >= x["bound"] >= basic(x) >= x["rank"], x)
        if x["allen"]:
            require(x["G"] == 6 and x["bound"] == allen(x), x)
    transitive = [x for x in rows if x["G"]]
    failures = [x for x in transitive if x["v"] < allen(x)]
    require({label(x) for x in failures} == boundary, "extrapolation sample")
    failures.sort(key=lambda x: (x["conductor"], label(x)))
    counts = []
    strata = sorted({(x["G"], x["rank"], x["s"]) for x in failures}, key=lambda t: (-t[0], t[1:]))
    for G, r, s in strata:
        xs = [x for x in failures if (x["G"], x["rank"], x["s"]) == (G, r, s)]
        unram = sum(x["g"] == 2 for x in xs)
        cubic = sum(x["g"] == 3 for x in xs)
        require(unram + cubic == len(xs), "dyadic image")
        ex = xs[0]
        counts.append(
            [
                r"\(S_3\)" if G == 6 else r"\(C_3\)",
                r, s, len(xs), unram, cubic,
                sum(x["bound"] == x["v"] for x in xs),
                witness(ex, selected=False), ex["degree"], ex["v"],
            ]
        )
    emit_tex("boundary.tex", counts)
    print(
        "Rank extrapolation failures within the Selmer failures",
        sum(x["v"] < x["rank"] + x["w"] - 1 for x in failures),
        "of", len(failures), "refined equalities", sum(x["v"] == x["bound"] for x in failures),
    )
    outside = [x for x in transitive if not x["allen"]]
    stronger = [x for x in outside if x["bound"] > x["s"]]
    require(
        all(x["n"] == 2 and x["e"] == 3 and allen(x) == x["v"] + 1 for x in failures),
        "extrapolation",
    )
    print(
        "Allen extrapolation failures", len(failures), "all at conductor exponent two, short by one"
    )
    with (out / "extrapolation.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(
            [
                "lmfdb_label",
                "conductor",
                "G",
                "n",
                "e",
                "rank",
                "s",
                "degree",
                "v",
                "bound",
                "extrapolated",
            ]
        )
        for x in failures:
            writer.writerow(
                [
                    x[k]
                    for k in (
                        "lmfdb_label",
                        "conductor",
                        "G",
                        "n",
                        "e",
                        "rank",
                        "s",
                        "degree",
                        "v",
                        "bound",
                    )
                ]
                + [allen(x)]
            )
    if small:
        degree_checks(rows)
        return
    print(
        "Outside Allen",
        len(outside),
        "improved over Selmer",
        len(stronger),
        "of which attained",
        sum(x["bound"] == x["v"] for x in stronger),
    )
    print("Refined equality", sum(x["bound"] == x["v"] for x in rows if x["G"]))
    summary = []
    for group in [
        "Rational two-torsion",
        "Allen",
        "Good at two",
        "Other multiplicative at two",
        "Additive at two",
        "Cyclic cubic",
    ]:
        xs = [x for x in rows if grouping(x) == group]
        test = allen if group == "Allen" else basic
        delta = [x["v"] - test(x) for x in xs]
        summary.append(
            [
                group,
                len(xs),
                sum(x["rank"] > 0 for x in xs),
                min(delta),
                delta.count(0),
                sum(x["v"] == x["bound"] for x in xs),
                sum(x["v"] < allen(x) for x in xs) if xs[0]["G"] else "--",
                witness(best(xs, test)),
            ]
        )
        require(min(delta) >= 0, group)
    require(sum(s[1] for s in summary) == len(rows), "partition")
    emit_tex("families.tex", summary)

    wild = []
    for e, n in [(24, 3), (24, 4), (24, 6), (8, 5), (8, 6), (24, 7), (4, 8), (8, 8)]:
        xs = [x for x in rows if (x["G"], x["e"], x["n"]) == (6, e, n)]
        counts = [sum(x["g"] == i for x in xs) for i in [1, 2, 4, 3, 6]]
        require(sum(counts) == len(xs), "local partition")
        q = [x for x in xs if x["g"] in (2, 4)]
        ex = best(q, basic)
        wild.append(
            [
                e,
                n,
                *counts,
                sum(odd_discriminant_depth(x["ainvs"]) for x in q),
                sum(x["rank"] > 0 for x in q),
                min(x["v"] - x["s"] for x in q),
                witness(ex),
                ex["s"],
                ex["v"],
            ]
        )
        for g in [1, 2, 4, 3, 6]:
            if any(x["g"] == g for x in xs):
                witness(best([x for x in xs if x["g"] == g], basic))
    emit_tex("wild.tex", wild)
    for name in [
        "92.a1",
        "142.d1",
        "196.a2",
        "472.a1",
        "3328.c2",
        "13792.d1",
        "27584.r1",
        "27584.y1",
    ]:
        witness(next(x for x in rows if x["lmfdb_label"] == name))
    witness(best([x for x in rows if x["s"] > x["rank"]], basic))
    require({label(x) for x in witnesses} == examples, "LMFDB selected examples")
    checked = [x for x in rows if label(x) in direct]
    require(len(checked) == len(direct), "sample population join")
    for x in checked:
        require(all(x[k] == v for k, v in direct[label(x)].items()), label(x))
    degree_checks(checked)
    with (out / "examples.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(witnesses)
    print(
        "Curves",
        len(rows),
        "rank equality",
        sum(x["v"] == x["rank"] for x in rows),
        "Selmer equality",
        sum(x["v"] == x["s"] for x in rows),
        "Selmer exceeds rank",
        sum(x["s"] > x["rank"] for x in rows),
    )
    digest = hashlib.sha256(json.dumps(rows, sort_keys=True).encode()).hexdigest()
    print("Normalized rows SHA256", digest)
    require(
        digest == "bed622a7efc73f93f4e34685aecad63938d2c18788383dff57ff61c05a7ad745", "row digest"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path, help="directory for pinned input files and GP output")
    parser.add_argument("--live", action="store_true", help="recheck all seven LMFDB queries")
    parser.add_argument(
        "--sample", action="store_true",
        help="recompute the extrapolation table from 492 frozen records without bulk downloads",
    )
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument(
        "--out", type=Path, help="write regenerated tables here, otherwise compare to frozen files"
    )
    parser.add_argument("--rows", type=Path, help="optional CSV of all curve records")
    args = parser.parse_args()
    args.cache.mkdir(exist_ok=True, parents=True)
    database = sample_records(args.live)
    if args.sample:
        rows = [dict(x) for x in database[0].values()]
        rows = attach(rows, gp(rows))
    else:
        rows = compute(records(args.cache), args.cache, args.jobs)
    out = args.out or args.cache / "tables"
    out.mkdir(exist_ok=True, parents=True)
    require(out.resolve() != HERE, "use a separate output directory")
    tables(rows, out, database, args.sample)
    if args.rows:
        with args.rows.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    if not args.out:
        targets = ["boundary.tex", "extrapolation.csv"]
        if not args.sample:
            targets.extend(["families.tex", "wild.tex", "examples.csv"])
        for name in targets:
            require((out / name).read_bytes() == (HERE / name).read_bytes(), name)
        print("Frozen files match:", ", ".join(targets))
