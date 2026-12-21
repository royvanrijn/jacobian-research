#!/usr/bin/env python3
"""Compare already decoded prime tables with the stored field inventory.

Only compare individual fields at levels with a unique row on both sides.
Recompute the pattern-117 Hilbert symbols with PARI/GP before reading
any tables. No new level or modular-symbol computation.
"""
import sys
from collections import Counter, defaultdict
from math import isqrt, prod
from pathlib import Path

from check_prime_depth import quartic_symbol

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from check_slice_profiles import load, structure


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def pattern(field):
    minus_one, unit = field["cubic"]["selmer"]
    assert minus_one[1] == [1]
    places, signs, level = unit
    flip = 1 - signs[0]
    assert len(places) == 3
    assert [bit ^ flip for _, e, _, bit in level if e == 2] == [0]
    symbol = {(0, 0): "1", (1, 0): "7", (0, 1): "5", (1, 1): "3"}
    return "".join(sorted(symbol[a ^ flip, b] for a, b in places))


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    fields, tables = defaultdict(list), defaultdict(list)
    for row in load("class_field_fingerprint.json")["fields"]:
        n = row["level"]
        if prime(n) and row["disc"] == -n:
            assert n % 8 == 7 and row["cubic"]["certified"]
            fields[n].append(row)
    symbols = {}
    for n, rows in sorted(fields.items()):
        if len(rows) != 1:
            continue
        field = rows[0]
        a = prod(field["cubic"]["class_group"])
        if a % 2 and pattern(field) == "117":
            symbols[n] = quartic_symbol(n, field["polynomial"])
            assert symbols[n][0] == a, n
    assert len(symbols) == 12
    for row in load("decoded_gf2_lexdesc.json"):
        n = row["Level"]
        if prime(n):
            info = structure(row["M"])
            assert info and info["n"] == row["Dim"] and row["file"] == "p_2"
            assert info["n"] % 2 == 0 and info["t"] == 3, n
            tables[n].append(info)
    assert sum(map(len, tables.values())) == 140
    assert [n for n in fields if len(fields[n]) != 1 or len(tables[n]) != 1] == [28279]
    assert len(fields[28279]) == len(tables[28279]) == 4
    print("N  h(K)  pi/2^a  sqrt(-eta)  Hilbert  measured r   (units mod 8 up to sign)")
    for n, row in symbols.items():
        r = tables[n][0]["n"] // 2
        print(n, *row, r)
        assert (row[-1] == -1) == (r == 4), (n, row, r)
    print("PASS 12 pattern-117 Hilbert symbols against stored depths")
    counts = Counter()
    for n, rows in fields.items():
        if n == 28279 or prod(rows[0]["cubic"]["class_group"]) % 2 == 0:
            continue
        p = pattern(rows[0])
        info = tables[n][0]
        r = info["n"] // 2
        assert info["nil"] == r - 1 and info["e"] == 3, (n, info)
        assert {"135": r == 2, "557": r == 3, "117": r >= 4}[p], (n, p, r)
        # For j >= 2 the predicted shallow and full radical powers
        # agree. The table alone does not mark the shallow operators.
        assert info["hilb"] == [1, 3] + [2] * (r - 2), (n, info["hilb"])
        counts[p, r] += 1
    assert counts == {("135", 2): 35, ("557", 3): 30, ("117", 4): 8,
                      ("117", 5): 2, ("117", 6): 1, ("117", 7): 1}
    print("PASS 140 prime tables, even length and type three")
    print("PASS 77 singleton comparisons by level, excluding 28279, full Hilbert functions (1,3,2,...,2)")
    print(sorted(counts.items()))


if __name__ == "__main__":
    main()
