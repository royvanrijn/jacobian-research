#!/usr/bin/env python3
"""Replay the 13 complete exteriors and simultaneous cusp bounds in EFFECTIVE_PROTECTED_FILLINGS.md.

Run under Sage Python. No floating point fallback. By default compare the entire
receipt. --write-receipt PATH emits a fresh one for review.
"""
import argparse
import importlib
import json
from fractions import Fraction
from pathlib import Path
import random
import sys

import verify_protected_universal_parent_candidate as parent

for site in (parent.ROOT / ".scratch/mrc-sage-snappy",
             Path("/tmp/mrc-knot-audit-venv/lib/python3.12/site-packages")):
    if site.is_dir():
        sys.path.append(str(site))

import snappy
import spherogram
from snappy.verify.hyperbolicity import check_logarithmic_gluing_equations_and_positively_oriented_tets
from sage.all import QQ

BITS = 256
RECEIPT = Path(__file__).with_name("effective_protected_fillings_verification.json")
require = parent.require


def enclosure(x):
    """Integer endpoints in units of 1/10000, rounded out from dyadic endpoints."""
    return [int((10000 * x.lower().exact_rational()).floor()),
            int((10000 * x.upper().exact_rational()).ceil())]


def lengths(manifold, universal):
    result = []
    pairs = manifold.cusp_translations(
        method="trigDependent", policy="unbiased", verified=True, bits_prec=BITS)
    n = manifold.num_cusps()
    require(len(pairs) == n, "all cusps on the same system of neighborhoods")
    for i, (mu, lam) in enumerate(pairs):
        # Kill all other meridians. The candidate longitude on this torus
        # must impose the zero relation on the remaining infinite cyclic H1.
        test = manifold.copy()
        test.dehn_fill([(0, 1) if j == i else (1, 0) for j in range(n)])
        require(list(test.homology().elementary_divisors()) == [0], "preferred longitude")
        if universal:
            require(abs(mu.real()) < 4 and abs(mu.imag()) > QQ(9)/10
                    and lam > QQ(19)/10, "three-cusp estimates")
        else:
            require(abs(mu) < 3 and lam > 2, "two-cusp estimates")
        result.append([enclosure(x) for x in (mu.real(), mu.imag(), lam)])
    return result


def verify(name, manifold, count):
    require(manifold.is_orientable() and manifold.num_cusps() == count
            and all(manifold.cusp_info("complete?")), name + " complete cusps")
    ok, shapes = manifold.verify_hyperbolicity(bits_prec=BITS)
    require(ok and len(shapes) == manifold.num_tetrahedra(), name + " existence")
    check_logarithmic_gluing_equations_and_positively_oriented_tets(manifold, shapes)
    row = dict(name=name, cusps=count, tetrahedra=len(shapes),
               decorated=manifold.triangulation_isosig(decorated=True))
    if count > 1:
        row["translations_re_im_longitude_in_1e_4"] = lengths(manifold, count == 3)
    return row


def check():
    data = json.loads(parent.INPUT.read_bytes())
    parent.exact_certificate(data)
    parent.sage_certificate(data)
    g = data["geometry"]
    modules = ["snappy.cusps", "snappy.cusps.cusp_area_matrix",
               "snappy.cusps.cusp_areas_from_matrix", "snappy.cusps.trig_cusp_area_matrix",
               "snappy.cusps.short_slopes_for_cusp", "snappy.verify.shapes",
               "snappy.geometric_structure.cusp_neighborhood.cusp_cross_section_base",
               "snappy.geometric_structure.cusp_neighborhood.real_cusp_cross_section",
               "snappy.geometric_structure.cusp_neighborhood.complex_cusp_cross_section"]
    sources = {m: parent.sha(importlib.import_module(m).__file__) for m in modules}
    rows = [verify("N", snappy.Manifold(g["triangulation_snappy"]), 3)]
    for q in range(6):
        b = q + 5
        d = b - 2
        delta = [2, 3, 4, -3] + list(range(5, b))
        words = [data["base_braid_R"] + [4] * (2*q),
                 data["prefix_U"] + delta * (d+1)]
        for label, word, count in zip(("Mprime", "K0"), words, (2, 1), strict=True):
            random.seed(g["random_seed"])
            snappy.set_rand_seed(g["random_seed"])
            link = spherogram.Link(braid_closure=word)
            require(len(link.link_components) == count, "component count")
            if count == 2:
                require(abs(link.linking_matrix()[0][1]) == d, "circle linking number")
            else:
                require(sum(1 if i > 0 else -1 for i in word) == 4 + (d-1)*(d+1),
                        "base writhe")
            row = verify(f"{label}(b={b})", link.exterior(), count)
            row.update(braid=word, pd=[list(c) for c in link.PD_code()])
            rows.append(row)
    require(len(rows) == 13, "full finite prefix")
    # At the boundary, the weaker of the two lower bounds still suffices.
    cutoff = Fraction(44, 7)
    require(Fraction(19, 10)*6 - 4 > cutoff and Fraction(9, 10)*7 > cutoff,
            "both slopes at q=6")
    require(Fraction(9, 10)*6 < cutoff, "weaker estimate fails at q=5")
    require(2*(1 + 3*4) - 3 > cutoff, "small parents when k>=1")
    return dict(bits_prec=BITS, versions=g["runtime_versions"], seed=g["random_seed"],
                parent_input_sha256=parent.sha(parent.INPUT),
                parent_checker_sha256=parent.sha(parent.__file__),
                checker_sha256=parent.sha(__file__), additional_module_hashes=sources,
                exteriors=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write-receipt", type=Path)
    args = parser.parse_args()
    report = check()
    if args.write_receipt:
        args.write_receipt.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    else:
        require(json.loads(RECEIPT.read_bytes()) == report, "full interval receipt")
    print("PASS 13 complete exteriors, 7 simultaneous cusp systems, 15 longitude checks")
