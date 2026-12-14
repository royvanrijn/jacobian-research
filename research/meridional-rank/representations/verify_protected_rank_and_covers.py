#!/usr/bin/env python3
"""Internal Sage/SnapPy replay for PROTECTED_RANK_AND_COVERS.md.

The finite checks certify the parent/prefix geometry and the voltage on the
single remaining edge. The rank, filling and covering arguments are written.
"""
import argparse
import importlib
import json
from pathlib import Path
import random

import verify_effective_protected_fillings as effective
import verify_ordinary_rank_from_symmetry as symmetry
import verify_protected_universal_parent_candidate as parent
from verify_effective_protected_fillings import snappy, spherogram, require
from snappy.geometric_structure.cusp_neighborhood.real_cusp_cross_section import RealCuspCrossSection
from snappy.verify.hyperbolicity import check_logarithmic_gluing_equations_and_positively_oriented_tets
from sage.all import QQ

RECEIPT = Path(__file__).with_name("protected_rank_and_covers_verification.json")
BITS = 256


def voltage(word):
    # A weighted permutation maps sheet j to a new sheet and adds an integer.
    def product(x, y):
        return [(x[i][0], a+x[i][1]) for i, a in y]

    def swap_pair(a, b, c, d, z=0):
        m = [(i, 0) for i in range(8)]
        m[a], m[b], m[c], m[d] = (b, 0), (a, 0), (d, z), (c, -z)
        return m

    def first(weight):
        v = [swap_pair(0, 1, 2, 3), swap_pair(1, 4, 2, 3, weight),
             swap_pair(0, 5, 1, 6), swap_pair(1, 2, 6, 7)]
        identity = [(i, 0) for i in range(8)]
        for letter in word:
            i = abs(letter)-1
            a, b = v[i:i+2]
            require(product(a, a) == product(b, b) == identity, "weighted involutions")
            if letter > 0:
                v[i:i+2] = b, product(product(b, a), b)
            else:
                v[i:i+2] = product(product(a, b), a), a
        return v[0]

    for z in [0, 1, -1]:
        require(first(z) == swap_pair(0, 1, 2, 3, z), "first outer closure voltage")
    return first(1)


def canonical(m, name, cusps):
    require(m.num_cusps() == cusps and all(m.cusp_info("complete?")), "complete cusps")
    c = m.canonical_retriangulation(verified=True, interval_bits_precs=[160, 320, 640],
                                    exact_bits_prec_and_degrees=[])
    require(c is not None, "interval canonical triangulation")
    count = symmetry.automorphisms(c._get_tetrahedra_gluing_data())
    require(count == len(c.isomorphisms_to(c)) == 1, "trivial full automorphism group")
    h = snappy.Manifold(c)
    shapes = h.tetrahedra_shapes("rect", intervals=True, bits_prec=BITS)
    check_logarithmic_gluing_equations_and_positively_oriented_tets(h, shapes)
    cross = RealCuspCrossSection.fromManifoldAndShapes(h, shapes)
    if cusps > 1:
        cross.normalize_cusps()
    cross.compute_tilts()
    tilt = max(face.Tilt.upper() for face in cross.mcomplex.Faces)
    require(tilt < 0, "all Weeks tilts strictly negative")
    return h, dict(name=name, input=m.triangulation_isosig(), canonical=c.triangulation_isosig(),
                   tetrahedra=c.num_tetrahedra(), automorphisms=count,
                   upper_tilt_times_10_to_12=int((tilt.exact_rational()*10**12).ceil()))


def systole(h, row, denom, bits):
    require(not h.length_spectrum_alt(max_len=QQ(1)/denom, verified=True, bits_prec=bits),
            "no geodesic through cutoff")
    row.update(systole_above=f"1/{denom}", spectrum_bits=bits)


def translations(m):
    return m.cusp_translations(verified=True, method="trigDependent",
                               policy="unbiased", bits_prec=BITS)


def scale(mu, lam):
    return (abs(mu.imag())*lam).sqrt()


def floor100(x):
    return int((100*x.lower().exact_rational()).floor())


def universal(m, data):
    h, row = canonical(m, "N", 3)
    systole(h, row, 5, BITS)
    ids = data["component_indices"]
    require(ids == {"new_circle_D": 0, "knot_K": 1, "old_circle_C": 2}, "decorated order")
    tr = translations(m)
    md, ld = tr[0]
    mc, lc = tr[2]
    # Reverse triangle estimates use opposite signs as the worst case.
    def lengths(q, t):
        return ((q*ld-abs(md.real()))/scale(md, ld),
                ((1+q*t)*abs(mc.real())-t*lc)/scale(mc, lc))
    require(13*abs(mc.real()) > lc, "increasing in t at q>=13")
    for q, t, a, b in [(13, 13, 10, 50), (18, 1, 15, 15)]:
        u, v = lengths(q, t)
        require(u > (QQ(109)/10 if q == 13 else a) and v > b, "joint normalized lengths")
        row[f"length_floors_times_100_at_{q}_{t}"] = [floor100(u), floor100(v)]
    require(QQ(100)/109**2 + QQ(1)/50**2 < QQ(100)/101**2
            and QQ(2)/15**2 < QQ(100)/101**2, "combined normalized length threshold")
    return row


def literal(word, seed):
    random.seed(seed)
    snappy.set_rand_seed(seed)
    return spherogram.Link(braid_closure=word).exterior()


def check():
    data = json.loads(parent.INPUT.read_bytes())
    parent.exact_certificate(data)
    parent.sage_certificate(data)
    g = data["geometry"]
    modules = ["snappy.verify.canonical", "snappy.len_spec", "snappy.len_spec.geometric_structure",
               "snappy.cusps", "snappy.cusps.trig_cusp_area_matrix", "snappy.cusps.cusp_areas_from_matrix",
               "snappy.cusps.short_slopes_for_cusp",
               "snappy.geometric_structure.cusp_neighborhood.real_cusp_cross_section"]
    report = dict(versions=g["runtime_versions"], bits=BITS, seed=g["random_seed"],
                  checker_sha256=parent.sha(__file__), input_sha256=parent.sha(parent.INPUT),
                  imports={Path(x.__file__).name: parent.sha(x.__file__)
                           for x in (effective, symmetry, parent)},
                  modules={k: parent.sha(importlib.import_module(k).__file__) for k in modules},
                  first_output=voltage(data["prefix_U"]))
    rows = [universal(snappy.Manifold(g["triangulation_snappy"]), data)]
    for q in range(18):
        d, b = q+3, q+5
        delta = [2, 3, 4, -3] + list(range(5, b))
        k0 = literal(data["prefix_U"] + delta*(d+1), g["random_seed"])
        _, row = canonical(k0, f"K({b},0)", 1)
        rows.append(row)
        if q <= 12:
            m = literal(data["base_braid_R"] + [4]*(2*q), g["random_seed"])
            h, row = canonical(m, f"Mprime({b})", 2)
            systole(h, row, 10 if q == 0 else 100, 256 if q < 9 else 512)
            lengths = []
            for i, (mu, lam) in enumerate(translations(h)):
                test = h.copy()
                test.dehn_fill([(0, 1) if i == j else (1, 0) for j in range(2)])
                require(list(test.homology().elementary_divisors()) == [0], "zero longitude offset")
                bound = ((1+d*(d+1))*lam-abs(mu))/scale(mu, lam)
                require(bound > (15 if q == 0 else 30), "normalized length at k>=1")
                lengths.append(floor100(bound))
            row["length_floors_times_100_at_k1"] = lengths
            rows.append(row)
        print(f"Verified through q={q}", flush=True)
    require(len(rows) == 32, "full finite prefix")
    report["exteriors"] = rows
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write-receipt", type=Path)
    args = parser.parse_args()
    result = check()
    if args.write_receipt:
        args.write_receipt.write_text(json.dumps(result, indent=2, sort_keys=True)+"\n")
    else:
        require(json.loads(RECEIPT.read_bytes()) == json.loads(json.dumps(result)), "receipt mismatch")
    print("PASS 32 asymmetric exteriors, 14 systole cutoffs, normalized lengths and first closure")
