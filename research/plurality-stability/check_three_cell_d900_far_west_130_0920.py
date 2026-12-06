"""Replay the complete .130–.1355 upper strips of residual D900 roots 247 and 248."""

from itertools import product
from pathlib import Path
from fractions import Fraction as Q

from check_three_cell_d900_adaptive_price_cover_0920 import RECEIPT as BASE, read
from check_three_cell_d900_corner_head_support import clip
from check_three_cell_d900_residual_frontier_0920 import roots

import check_three_cell_d900_lower_join_0920 as shared

REGIONS = {
    "fw-tip130": ((".065", ".106"), (".130", ".1355")),
    "fw-bridge130": ((".106", ".124"), (".130", ".1355")),
}
ROOTS = {"fw-tip130": (247, 248), "fw-bridge130": (247,)}
RECEIPT = Path(__file__).with_name("three_cell_d900_far_west_130_0920.json.xz")
BANKS = ("lower_join", "west_link", "west_low", "west_side", "west_ordered",
         "west_flank", "west_shoulder_bottom", "central_east_full", "low_seams",
         "western_slices", "western_extension", "west_under_1494", "west_under_1456_top",
         "west_under_1456_midlow", "final_western_wedge", "far_west",
         "far_west_floor", "far_west_next", "far_west_tip", "high_x_root_slices",
         "residual_root250_floor")

def area(poly):
    return abs(sum((x*v-u*y for (x,y),(u,v) in zip(poly,poly[1:]+poly[:1],strict=True)), Q(0)))/2

def first_intersection(poly, root):
    for n, b in root["rows"]:
        if n[2:] == (0, 0) and poly:
            poly = clip(poly, n[:2], b)
    return poly

def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))

def priced_second_polygon(first, cuts):
    second = ((Q(-1),Q(-1)),(Q(1),Q(-1)),(Q(1),Q(1)),(Q(-1),Q(1)))
    for v,eta,_,cap in cuts:
        v,eta=tuple(map(Q,v)),tuple(map(Q,eta))
        second=clip(second,v,Q(cap)+max(dot(eta,p) for p in first))
    assert second
    return second

def audit_roots(data):
    all_roots=tuple(roots())
    assert len(all_roots)==251 and sum(r["inner"] for r in all_roots)==3
    for region in data["regions"]:
        key=region["name"]
        rect=shared.rectangle(region["first"])
        assert rect==shared.rectangle(REGIONS[key])
        first=shared.ordered_corners(rect)
        overlaps=[(j,first_intersection(first,r)) for j,r in enumerate(all_roots)]
        occupied=tuple(j for j,p in overlaps if area(p)>0)
        assert occupied==ROOTS[key]
        assert sum(area(p) for j,p in overlaps)==area(first)>0
        slack=[]
        for piece in region["pieces"]:
            first=shared.ordered_corners(shared.rectangle(piece["first"]))
            if not first:
                continue
            second=priced_second_polygon(first,piece["cuts"])
            for j in occupied:
                first_root=first_intersection(first,all_roots[j])
                if not first_root:
                    continue
                for n,b in all_roots[j]["rows"][-16:]:
                    slack.append(max(dot(n[:2],u) for u in first_root)+
                                 max(dot(n[2:],v) for v in second)-b)
        assert slack and max(slack)<0
        print(key,"root indices",occupied,"least redundant RF1 slack",str(-max(slack)),
              "approx.",float(-max(slack)),flush=True)

if __name__ == "__main__":
    audit_roots(read(RECEIPT))
    inherited=tuple(BASE.with_name(f"three_cell_d900_{tag}_0920.json.xz") for tag in BANKS)
    shared.main(expected=REGIONS,receipt=RECEIPT,extra_receipts=inherited)
