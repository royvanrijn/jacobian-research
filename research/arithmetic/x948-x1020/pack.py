"""Normalize conic certificates and fix the follow-up panels deterministically."""

import hashlib
import json
import sys
from collections import Counter
from pathlib import Path


def write(path, rows):
    with open(path, "w") as out:
        for r in rows:
            print(json.dumps(r, separators=(",", ":")), file=out)


def rows(path):
    with open(path) as src:
        for row in src:
            yield json.loads(row)


def conics():
    table = {}
    for file in sorted(Path(".").glob("l[0-9][0-9]")):
        for line in file.read_text().splitlines():
            q, g, h = [part.split() for part in line.split("|")]
            key = tuple(map(int, q))
            table.setdefault(key, dict(q=key, g=g, h=h))
    write("conics.jsonl", [table[key] for key in sorted(table)])
    Path("qf").write_text("".join(" ".join(map(str, key)) + "\n" for key in sorted(table)))


def ordered(row):
    return -row["count"], max(map(abs, row["line"])), row["line"]


def select(source, target, first):
    counts = {}
    keep = []
    for r in rows(source):
        assert r["count"] > 0
        method = r["method"]
        counts.setdefault(method, Counter())[r["count"]] += 1
        if not first or method != "small" or r["count"] >= 40:
            keep.append(r)
    if first:
        meta = dict(
            distributions=counts, sha256=hashlib.sha256(Path(source).read_bytes()).hexdigest()
        )
        Path("summary.json").write_text(json.dumps(meta, sort_keys=True, indent=2) + "\n")
    take = []
    for m in sorted(counts):
        group = sorted((r for r in keep if r["method"] == m), key=ordered)
        if first:
            take.extend(group[:32] if m in ("residual", "conic") else group)
        else:
            take.extend(r for i, r in enumerate(group) if i < 3 or r["count"] >= 48)
    write(target, take)
    print(source, counts, "selected", len(take), flush=True)


def finish():
    first, second, third = (
        {tuple(r["line"]): r for r in rows(p)} for p in ("high", "deep", "deeper")
    )
    assert first.keys() == second.keys() and third.keys() <= second.keys()
    for a, b in [(first, second), (second, third)]:
        for key, row in b.items():
            assert set(map(tuple, a[key]["x"])) <= set(map(tuple, row["x"]))
    out = []
    for key, v in second.items():
        row = third.get(key, v)
        row["bound"] = 500000 if key in third else 100000
        row["earlier"] = [first[key]["count"], v["count"]]
        out.append(row)
    write("sections.jsonl", sorted(out, key=ordered))


def collect():
    names = ["x948", "x1020", "flip"]
    for file in ("conics.jsonl", "sections.jsonl"):
        write(file, (dict(plane=name, **row) for name in names for row in rows(Path(name, file))))
    summaries = {name: json.loads(Path(name, "summary.json").read_text()) for name in names}
    Path("summary.json").write_text(json.dumps(summaries, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    stage = sys.argv[1]
    if stage == "conics":
        conics()
    elif stage == "first":
        select("run", "high", True)
    elif stage == "second":
        select("deep", "leaders", False)
    elif stage == "finish":
        finish()
    elif stage == "collect":
        collect()
    else:
        raise ValueError(stage)
