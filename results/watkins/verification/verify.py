#!/usr/bin/env python3
"""Regenerate the Watkins tables using Cremona's LMFDB source and PARI/GP."""

import argparse
import csv
import hashlib
import json
import re
import subprocess
import time
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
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


def batch_records(batch, i, size, online, live_batch):
    fields = "lmfdb_label,ainvs,rank,degree,torsion,conductor"
    data = batch["data"]
    names = sorted({label(x) for x in data})
    require(len(names) == len(data) == size, "LMFDB batch size")
    params = {
        "lmfdb_label": "py" + str({"$in": names}),
        "_fields": fields,
        "_format": "json",
    }
    url = "https://www.lmfdb.org/api/ec_curvedata/?" + urlencode(params)
    require(batch["url"] == url, "LMFDB query")
    require(isinstance(batch["timestamp"], str) and batch["timestamp"], "LMFDB timestamp")
    if i:
        require(batch["source"] == "LMFDB ec_curvedata", "sample provenance")
    if online or live_batch == i + 1:
        if online and i:
            time.sleep(90)
        with urlopen(url, timeout=60) as response:
            try:
                raw = json.load(response)
            except json.JSONDecodeError as error:
                message = "LMFDB returned a non-JSON page. Retry later or omit --live."
                raise ValueError(message) from error
        live = [{f: x[f] for f in fields.split(",")} for x in raw["data"]]
        require(sorted(live, key=label) == data, "live LMFDB discrepancy")
        print("LMFDB live fields agree:", len(data), raw["timestamp"], flush=True)
    for x in data:
        name = label(x)
        require(set(x) == set(fields.split(",")), name)
        require(re.fullmatch(r"\d+\.[a-z]+\d+", name), name)
        require(len(x["ainvs"]) == 5 and all(type(a) is int for a in x["ainvs"]), name)
        require(int(name.split(".")[0]) == x["conductor"] and x["degree"] > 0, name)
    return data


def sample_records(online, live_batch=None):
    """Check all six inputs before sending the integer coefficients to GP."""
    selected = json.loads((HERE / "selected.json").read_text())
    batches = json.loads((HERE / "extrapolation.json").read_text())
    rows, boundary, pairs = {}, set(), {}
    extra = json.loads((HERE / "pairs.json").read_text())
    require(len(batches) == 6, "number of extrapolation queries")
    for i, batch in enumerate([selected, *batches, extra]):
        size = 18 if i == 7 else 76 if i else 39
        for x in batch_records(batch, i, size, online, live_batch):
            name = label(x)
            target = pairs if i == 7 else rows
            require(target.setdefault(name, x) == x, "conflicting LMFDB row")
            if 0 < i < 7:
                boundary.add(name)
    require(len(rows) == 492 and len(boundary) == 456, "sample union")
    require(len(pairs) == 18 and pairs.keys().isdisjoint(rows), "separate twist sample")
    print("Main LMFDB sample", len(rows) + len(pairs))
    return rows, {label(x) for x in selected["data"]}, boundary, pairs


def invariants(a):
    a1, a2, a3, a4, a6 = a
    b2 = a1 * a1 + 4 * a2
    b4 = a1 * a3 + 2 * a4
    b6 = a3 * a3 + 4 * a6
    b8 = (b2 * b6 - b4 * b4) // 4
    d = -b2 * b2 * b8 - 8 * b4**3 - 27 * b6**2 + 9 * b2 * b4 * b6
    c4 = b2 * b2 - 24 * b4
    c6 = -(b2**3) + 36 * b2 * b4 - 216 * b6
    return d, c4, c6, b2, b4, b6


def odd_discriminant_depth(a):
    d = invariants(a)[0]
    return ((d & -d).bit_length() - 1) % 2


def check_twist(E, F, D, ve, vf, a):
    """Test the twist class and the base trace using only the two integral equations."""
    de, c4e, c6e, *_ = invariants(E)
    df, c4f, c6f, *_ = invariants(F)
    require((de & -de) == 1 << ve and (df & -df) == 1 << vf, (E, F, ve, vf))
    # A model change scales c4 and c6 by fourth and sixth powers.
    # Since the discriminant ratio is dyadic, the scale is a signed power of two.
    A, remainder = divmod(ve - vf, 6)
    require(not remainder and A % 2 == (abs(D).bit_length() - 1) % 2, (E, F, D))
    scale = (-1 if D < 0 else 1) * Fraction(2) ** A
    require((de, c4e, c6e) == (df * scale**6, c4f * scale**2, c6f * scale**3), (E, F, D))
    a1, a2, a3, a4, a6 = F
    points = sum(
        (y * y + a1 * x * y + a3 * y - x**3 - a2 * x * x - a4 * x - a6) % 2 == 0
        for x in (0, 1)
        for y in (0, 1)
    )
    require(a == 2 - points, (F, a))
    return A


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
    a1, a2, a3, *_ = x["ainvs"]
    D, c4, c6, b2, b4, b6 = invariants(x["ainvs"])
    require(D != 0, x)
    factors = prime_powers(x["conductor"])
    n = dict(factors).get(2, 0)
    require(n == x["n"] and len(factors) == x["w"], x)
    G = 0 if x["torsion"] % 2 == 0 else (3 if D > 0 and isqrt(D) ** 2 == D else 6)
    require(x["G"] == G, x)
    # Reconstruct the odd correction by testing powers in F_p^*, without ellap.
    odd = dyadic = 0
    allen = bool(G and n == 1)
    for p, power in factors:
        depth, unit = 0, D
        while unit % p == 0:
            depth += 1
            unit //= p
        require(depth > 0, x)
        if power == 1 and depth % 2 == 0:
            allen = False
        if not G:
            continue
        if p == 2:
            if power == 1:
                # The node has x-coordinate a3 mod 2. Its tangent splits iff a3 = a2.
                require(a1 % 2, x)
                dyadic = int(G == 6 and (depth % 2 or (a3 - a2) % 2 == 0))
        elif power > 1 or depth % 2:
            odd += 1
        else:
            require(c4 % p, x)
            residue = unit * pow(c4, -3, p) % p
            depth2 = 0
            divisor = 2
            while (
                depth % divisor == 0
                and (p - 1) % divisor == 0
                and pow(residue, (p - 1) // divisor, p) == 1
            ):
                depth2 += 1
                divisor *= 2
            split = pow(-c6, (p - 1) // 2, p) == 1
            odd += depth2 - 1 if depth2 else int(split)
    require(odd == x["b"] and dyadic == x["extra_two"], x)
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


def degree_quotients(rows):
    # ellmoddegree computes m/c^2 numerically. For transitive image also check parity of c.
    inputs = "".join(f"print(ellmoddegree(ellinit({x['ainvs']})));\n" for x in rows)
    p = subprocess.run(
        ["gp", "-fq", "-s", "256M"], input=inputs, text=True, capture_output=True, check=True
    )
    require(not p.stderr, p.stderr[:1000])
    result = {}
    for x, value in zip(rows, p.stdout.splitlines(), strict=True):
        q = Fraction(value)
        require(q > 0, (label(x), value))
        c2 = x["degree"] / q
        require(c2.denominator == 1 and isqrt(c2.numerator) ** 2 == c2, (label(x), q))
        if x["G"]:
            require(c2 % 2, (label(x), c2))
        result[label(x)] = q
    return result


def degree_checks(rows):
    result = degree_quotients(rows)
    changed = {label(x): result[label(x)] for x in rows if result[label(x)] != x["degree"]}
    require(changed == {"11.a3": Fraction(1, 5)}, changed)
    print("PARI degree quotients", len(result), "different from recorded degrees", changed)
    return result


def check_differences(out, rows, pairs, quotients, small, full, online, live_batch):
    """Repeat all 120 instances where PARI's m/c² and the tabulated degree differ."""
    batches = json.loads((HERE / "differences.json").read_text())
    require(len(batches) == 2, "degree queries")
    data = [
        x for i, b in enumerate(batches, 8) for x in batch_records(b, i, 60, online, live_batch)
    ]
    names = {label(x) for x in data}
    require(len(names) == len(data), "duplicate degree example")
    matched = {label(x): x for x in rows if label(x) in names}
    if small:
        matched.update({label(x): x for x in pairs if label(x) in names})
        require(set(matched) == {"11.a3"}, "degree sample overlap")
    else:
        require(set(matched) == names, "degree population join")
    for x in data:
        if label(x) in matched:
            require(all(matched[label(x)][k] == val for k, val in x.items()), label(x))
    if full:
        require(
            {label(x) for x in rows if quotients[label(x)] != x["degree"]} == names,
            "degree differences",
        )
    elif small:
        matched = {label(x): x for x in attach(data, gp(data))}
    for x in matched.values():
        check_image_and_allen(x)
    q = quotients if full else degree_quotients(list(matched.values()))
    with (out / "differences.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["lmfdb_label", "degree", "quotient", "square", "G", "allen"])
        for x in sorted(matched.values(), key=lambda x: (x["conductor"], label(x))):
            value = q[label(x)]
            require(value != x["degree"], label(x))
            writer.writerow([label(x), x["degree"], value, x["degree"] / value, x["G"], x["allen"]])
    print(
        "Ratios different from one",
        len(names),
        "distinct direct LMFDB records including these",
        510 + len(names) - 1,
    )


def population_quotients(rows, jobs, out):
    """Check all numerical degree quotients, including every Allen and wild row."""
    parts = [rows[i : i + 125] for i in range(0, len(rows), 125)]
    qs = {}
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        for i, block in enumerate(pool.map(degree_quotients, parts)):
            qs.update(block)
            if i % 40 == 0:
                print("PARI degree checks", len(qs), flush=True)
    require(len(qs) == len(rows), "degree quotient count")
    path = out / "quotients.csv"
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["lmfdb_label", "degree", "quotient", "square"])
        for x in rows:
            q = qs[label(x)]
            writer.writerow([label(x), x["degree"], q, x["degree"] / q])
    print("Quotients CSV SHA256", hashlib.sha256(path.read_bytes()).hexdigest())
    for name, group in [
        ("All", rows),
        ("Transitive", [x for x in rows if x["G"]]),
        ("Allen", [x for x in rows if x["allen"]]),
    ]:
        squares = Counter(int(x["degree"] / qs[label(x)]) for x in group)
        print(name, len(group), "squares", dict(sorted(squares.items())))
    return qs


def twist_checks(rows, out, emit_tex, witness, pair_names, small, quotients, all_degrees):
    """Match both minimal models and test each dyadic twist before aggregating."""
    index = {tuple(x["ainvs"]): x for x in rows}
    require(len(index) == len(rows), "repeated minimal model")
    twists = [x for x in rows if x["e"] in (2, 6)]
    inputs = "".join(f"basecurve({x['ainvs']});\n" for x in twists)
    p = subprocess.run(
        ["gp", "-fq", "-s", "128M"],
        text=True,
        capture_output=True,
        check=True,
        input=(HERE / "twist.gp").read_text() + "\n" + inputs,
    )
    require(not p.stderr, p.stderr[:1000])
    records, examples = [], set()
    for x, line in zip(twists, p.stdout.splitlines(), strict=True):
        D, n, a, ve, vf, N, model = json.loads(line)
        require(D in (-4, 8, -8) and n in (0, 1, 2), x)
        y = index[tuple(model)]
        h = abs(D).bit_length() - 1
        A = check_twist(x["ainvs"], y["ainvs"], D, ve, vf, a)
        require(x["n"] == 2 * h and (n == 2) == (x["e"] == 6), x)
        require(y["n"] == n and y["G"] == x["G"] and N == y["conductor"], y)
        require(N * 2 ** (2 * h - n) == x["conductor"] and x["extra_two"] == 0, x)
        if n == 0:
            factor = 9 - a * a
            base = "Ordinary" if a % 2 else "Supersingular"
            loss = 1 + int(h == 3 and x["g"] == 1) if a % 2 else h - 2
        elif n == 1:
            factor, base = 3, "Multiplicative"
            loss = int(h == 3 and x["G"] == 3)
        else:
            factor, base = 2, "Cubic"
            loss = int(x["g"] == 6 or (h == 3 and x["g"] != 3))
        exponent = A + 2 * h - 3
        G = exponent + (factor & -factor).bit_length() - 1
        ratio = factor * Fraction(2) ** exponent
        square = ratio * y["degree"] / x["degree"]
        require(x["v"] - y["v"] == G and square > 0, (x, y))
        for value in (square.numerator, square.denominator):
            require(value % 2 and isqrt(value) ** 2 == value, (x, y, square))
        gain = G - loss
        lower = x["bound"] + gain
        require(gain > 0 and lower <= x["v"], (x, y, gain))
        if label(x) == "176.b3":
            require(label(y) == "11.a3" and ratio == 40 and square == 25, x)
            examples.update([label(x), label(y)])
        records.append(
            {
                "E": label(x),
                "F": label(y),
                "base": base,
                "D": D,
                "h": h,
                "a2": a,
                "vDeltaE": ve,
                "vDeltaF": vf,
                "degreeE": x["degree"],
                "degreeF": y["degree"],
                "P": ratio,
                "square": square,
                "rank": x["rank"],
                "s": x["s"],
                "b": x["b"],
                "old": x["bound"],
                "G": G,
                "kappa": loss,
                "gain": gain,
                "bound": lower,
                "v": x["v"],
                "slack": x["v"] - lower,
            }
        )
    require(len(records) == (9 if small else 10494), "twist count")
    if all_degrees:
        names = {r[k] for r in records for k in ("E", "F")}
        squares = Counter(int(x["degree"] / quotients[label(x)]) for x in rows if label(x) in names)
        print("Pair members", len(names), "squares", dict(sorted(squares.items())))
    tested = 0
    for r in records:
        if all_degrees or r["E"] in pair_names:
            require(quotients[r["E"]] == r["P"] * quotients[r["F"]], r)
            tested += 1
    require(tested == (len(records) if all_degrees else 9), "quotient check count")
    print("Ratios verified using PARI degree quotients", tested)
    by_label = {label(x): x for x in rows}
    summary = []
    for base in ("Ordinary", "Supersingular", "Multiplicative", "Cubic"):
        for h in (2, 3):
            group = [r for r in records if r["base"] == base and r["h"] == h]
            gains = [r["gain"] for r in group]
            r = min(
                group, key=lambda x: (x["slack"], -x["rank"], by_label[x["E"]]["conductor"], x["E"])
            )
            require(r["slack"] == 0, r)
            examples.update([r["E"], r["F"]])
            summary.append(
                [
                    base,
                    h,
                    len(group),
                    min(gains),
                    max(gains),
                    sum(x["slack"] == 0 for x in group),
                    witness(by_label[r["E"]], selected=False),
                    witness(by_label[r["F"]], selected=False),
                    r["s"],
                    r["v"],
                ]
            )
    require(examples == pair_names, "LMFDB twist examples")
    print("Twists", len(records), "attained", sum(x["slack"] == 0 for x in records))
    print("Odd squares", dict(sorted(Counter(str(x["square"]) for x in records).items())))
    if not small:
        strengthened = {x["E"]: x["bound"] for x in records}
        require(len(strengthened) == len(records), "repeated twist target")
        equal = [x for x in rows if x["G"] and x["v"] == strengthened.get(label(x), x["bound"])]
        print(
            "Equalities after twists",
            len(equal),
            "outside Allen",
            sum(not x["allen"] for x in equal),
        )
        print(
            "Attained on twists with s > rank",
            sum(x["slack"] == 0 and x["s"] > x["rank"] for x in records),
        )
        emit_tex("twists.tex", summary)
        path = out / "twists.csv"
        with path.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(records[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(records)
        print("Twists CSV SHA256", hashlib.sha256(path.read_bytes()).hexdigest())


def differential_checks(rows, out, small, online, live_batch):
    batch = json.loads((HERE / "branches.json").read_text())
    direct = batch_records(batch, 10, 58, online, live_batch)
    if small:
        rows = [dict(x) for x in direct]
        attach(rows, gp(rows))
        for x in rows:
            check_image_and_allen(x)
    matched = {}

    # Theorem 6.12(c) of CNS covers the other levels. For each remaining
    # transitive curve find the first odd good prime with odd trace.
    counts, wild = Counter(), Counter()
    fields = ("lmfdb_label", "conductor", "image", "defect", "q", "trace", "fixed_lines")
    path = out / "branches.csv"
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(fields)
        for x in rows:
            N = x["conductor"]
            if not x["G"] or x["n"] <= 2 or any(p % 4 == 3 for p, _ in prime_powers(N)):
                continue
            require(N >> x["n"] > 1, x)
            a1, a2, a3, a4, a6 = x["ainvs"]
            D, _, _, b2, b4, b6 = invariants(x["ainvs"])
            gaussian = D < 0 and isqrt(-D) ** 2 == -D
            image = "C3" if x["G"] == 3 else ("S3(i)" if gaussian else "S3(other)")
            for q in range(3, 32, 2):
                if N % q == 0 or prime_powers(q) != [(q, 1)]:
                    continue
                require(D % q, x)
                # Compare the cubic test with a direct count on the given equation.
                roots = sum((4*u**3 + b2*u*u + 2*b4*u + b6) % q == 0 for u in range(q))
                trace = q - sum(
                    (v*v + a1*u*v + a3*v - u**3 - a2*u*u - a4*u - a6) % q == 0
                    for u in range(q) for v in range(q)
                )
                require((roots == 0) == (trace % 2 == 1), (x, q))
                if label(x) == "5408.d1" and q == 3:
                    require(trace == -2, x)
                if trace % 2:
                    break
            else:
                raise ValueError(("no prime up to 31", x))
            # On the projective line the map z -> -1/z interchanges 0 and infinity.
            fixed = {z for z in range(q) if (z*z + 1) % q == 0}
            require(len(fixed) == (2 if q % 4 == 1 else 0), q)
            if fixed:
                a, b = next(
                    (a, b) for a in range(1, isqrt(q) + 1) for b in range(1, isqrt(q) + 1)
                    if a*a + b*b == q
                )
                require(fixed == {s*a*pow(b, -1, q) % q for s in (-1, 1)}, q)
            require(not gaussian or (image == "S3(i)" and fixed), x)
            if gaussian:
                matched[label(x)] = x
            counts[image, len(fixed)] += 1
            if x["e"] in (4, 8, 24):
                wild[image, len(fixed)] += 1
            if x["lmfdb_label"] == "5408.d1":
                require(x["ainvs"] == [0, 1, 0, -225, 1327] and D == -10816**2, x)
                require((q, trace, x["e"]) == (5, 1, 8), x)
                require({z for z in range(169) if (z*z + 1) % 169 == 0} == {70, 99}, x)
            writer.writerow([x["lmfdb_label"], N, image, x["e"], q, trace, len(fixed)])
    require(set(matched) == set(map(label, direct)), "quadratic resolvent sample")
    for x in direct:
        require(all(matched[label(x)][k] == v for k, v in x.items()), label(x))
    require(wild["S3(i)", 2] == 24, wild)
    print("Differential test", dict(counts), "SHA256", hashlib.sha256(path.read_bytes()).hexdigest())
    if not small:
        require(wild == {("S3(other)", 0): 1278, ("S3(other)", 2): 213,
                         ("C3", 0): 28, ("S3(i)", 2): 24}, wild)
        require(counts == {("S3(other)", 0): 2341, ("S3(other)", 2): 370,
                           ("C3", 0): 46, ("S3(i)", 2): 58}, counts)


def tables(rows, out, database, small, degree_jobs, online=False, live_batch=None):
    direct, examples, boundary, pairs = database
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
    family = [x for x in rows if x["allen"]]
    separated = [x for x in family if x["s"] > x["rank"]]
    print(
        "Allen",
        len(family),
        "equalities",
        sum(x["v"] == allen(x) for x in family),
        "Selmer above rank",
        len(separated),
        "attained",
        sum(x["v"] == allen(x) for x in separated),
    )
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
                r,
                s,
                len(xs),
                unram,
                cubic,
                sum(x["bound"] == x["v"] for x in xs),
                witness(ex, selected=False),
                ex["degree"],
                ex["v"],
            ]
        )
    emit_tex("boundary.tex", counts)
    print(
        "Rank extrapolation failures within the Selmer failures",
        sum(x["v"] < x["rank"] + x["w"] - 1 for x in failures),
        "of",
        len(failures),
        "refined equalities",
        sum(x["v"] == x["bound"] for x in failures),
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
    # The sample contains the winners of each selection, so replay the same rules.
    # Only the population run can compute family sizes or prove completeness in range.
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
    if not small:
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
    if not small:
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
    if small:
        pair_rows = [dict(x) for x in pairs.values()]
        attach(pair_rows, gp(pair_rows))
        for x in pair_rows:
            check_image_and_allen(x)
    else:
        pair_rows = [x for x in rows if label(x) in pairs]
        require(len(pair_rows) == len(pairs), "twist population join")
        for x in pair_rows:
            require(all(x[k] == v for k, v in pairs[label(x)].items()), label(x))
    quotients = degree_checks(checked + pair_rows)
    if degree_jobs:
        quotients = population_quotients(rows, degree_jobs, out)
    check_differences(out, rows, pair_rows, quotients, small, bool(degree_jobs), online, live_batch)
    differential_checks(rows, out, small, online, live_batch)
    twist_checks(
        pair_rows if small else rows,
        out,
        emit_tex,
        witness,
        set(pairs),
        small,
        quotients,
        bool(degree_jobs),
    )
    with (out / "examples.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(witnesses)
    if small:
        return pair_rows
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
    live = parser.add_mutually_exclusive_group()
    live.add_argument("--live", action="store_true", help="recheck all eleven LMFDB queries")
    live.add_argument("--live-batch", type=int, choices=range(1, 12), help="recheck one query")
    parser.add_argument(
        "--sample",
        action="store_true",
        help="recompute the examples and extrapolation table and test nine twist pairs and degree differences from 629 distinct LMFDB records, plus the 58 forced split primes",
    )
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument(
        "--degrees", action="store_true", help="run ellmoddegree on the entire population"
    )
    parser.add_argument(
        "--out", type=Path, help="write regenerated tables here, otherwise compare to frozen files"
    )
    parser.add_argument("--rows", type=Path, help="optional CSV of all curve records")
    args = parser.parse_args()
    if args.jobs < 1 or (args.degrees and args.sample):
        parser.error("Use positive --jobs and choose only one of --sample and --degrees.")
    args.cache.mkdir(exist_ok=True, parents=True)
    database = sample_records(args.live, args.live_batch)
    if args.sample:
        fields = ("lmfdb_label", "conductor", "ainvs", "rank", "torsion", "degree")
        rows = [{k: x[k] for k in fields} for x in database[0].values()]
        rows = attach(rows, gp(rows))
    else:
        rows = compute(records(args.cache), args.cache, args.jobs)
    out = args.out or args.cache / "tables"
    out.mkdir(exist_ok=True, parents=True)
    require(out.resolve() != HERE, "use a separate output directory")
    sample_pairs = tables(
        rows,
        out,
        database,
        args.sample,
        args.jobs if args.degrees else 0,
        args.live,
        args.live_batch,
    )
    if args.rows:
        if args.sample:
            rows.extend(sample_pairs)
        with args.rows.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    if not args.out:
        targets = ["boundary.tex", "extrapolation.csv", "examples.csv", "differences.csv"]
        if not args.sample:
            targets.extend(["families.tex", "wild.tex", "twists.tex"])
        for name in targets:
            require((out / name).read_bytes() == (HERE / name).read_bytes(), name)
        print("Frozen files match:", ", ".join(targets))
