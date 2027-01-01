"""Pack exact conic identities and the deeper point certificates after the panel search."""

import json
import sys
from pathlib import Path


def write(file, rows):
    with open(file, "w") as stream:
        for obj in rows:
            print(json.dumps(obj, separators=(",", ":")), file=stream)


def conics():
    table = {}
    for path in sorted(Path(".").glob("fl[0-9][0-9]")):
        for line in path.read_text().splitlines():
            q, g, h = [v.split() for v in line.split("|")]
            key = tuple(map(int, q))
            table.setdefault(key, {"q": key, "g": g, "h": h})
    assert len(table) == 544
    write("conics.jsonl", [table[key] for key in sorted(table)])
    Path("qf").write_text("".join(" ".join(map(str, key)) + "\n" for key in sorted(table)))


def read(path):
    return {tuple(row["line"]): row for row in map(json.loads, Path(path).read_text().splitlines())}


def promote(path, output, limit):
    entries = read(path)
    assert all(r["count"] for r in entries.values())
    take = [
        r
        for r in entries.values()
        if r["count"] >= limit or (limit == 76 and r["method"] == "crossings")
    ]
    write(output, take)
    for method in ("incidence", "crossings"):
        nums = [r["count"] for r in entries.values() if r["method"] == method]
        if nums:
            print(method, len(nums), min(nums), max(nums))


def finish():
    first, second, third = map(read, ["run.jsonl", "deep", "deeper"])
    assert (len(first), len(second), len(third)) == (19121, 130, 6)
    for a, b in [(first, second), (second, third)]:
        for k, r in b.items():
            assert set(map(tuple, a[k]["x"])) <= set(map(tuple, r["x"]))
    out = []
    for key, v in second.items():
        row = third.get(key, v)
        row["bound"] = 500000 if key in third else 100000
        row["earlier"] = [first[key]["count"], v["count"]]
        out.append(row)
    out.sort(key=lambda r: (-r["count"], r["line"]))
    write("sections.jsonl", out)
    print("Best", [(r["line"], r["count"]) for r in out[:3]])


if __name__ == "__main__":
    if sys.argv[1] == "conics":
        conics()
    if sys.argv[1] == "first":
        promote("run.jsonl", "high", 76)
    if sys.argv[1] == "second":
        promote("deep", "test6", 88)
    if sys.argv[1] == "finish":
        finish()
