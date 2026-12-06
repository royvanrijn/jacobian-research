"""Replay the upper sector of the original D900 residual root 249."""

from fractions import Fraction as Q
from pathlib import Path

from check_three_cell_d900_adaptive_price_cover_0920 import RECEIPT as BASE, read
from check_three_cell_d900_corner_head_support import clip
from check_three_cell_d900_residual_frontier_0920 import roots
from check_three_cell_scaled_hermite_chord import verify_no_left_uniform_margin

import check_three_cell_d900_lower_join_0920 as shared

REGIONS = {"residual-root249-upper": ((".124", ".138"), (".0862", ".1104"))}
RECEIPT = Path(__file__).with_name("three_cell_d900_residual_root249_upper_0920.json.xz")
BANKS = ("lower_join", "west_link", "west_low", "west_side", "west_ordered",
         "west_flank", "central_east_full", "low_seams", "western_slices",
         "western_extension", "west_under_1494", "west_under_1456_top",
         "west_under_1456_midlow", "final_western_wedge", "far_west",
         "far_west_floor", "far_west_next", "high_x_root_slices", "residual_root250_floor")

ordinary_corners = shared.ordered_corners
ordinary_left_bank = shared.left_bank
ordinary_charged_vertices = shared.charged_vertices
UNIFORM_DEBIT = Q(".001568")

def root_corners(rect):
    return clip(ordinary_corners(rect),(Q(-4,5),Q(1)),Q(0))

def root_left_bank(data, geometry_only, jobs):
    filtered={key:v for key,v in data["anchors"].items() if v>=0}
    assert all(v>=-1 for v in data["anchors"].values())
    if len(filtered)!=len(data["anchors"]):
        verify_no_left_uniform_margin(Q(".892"),Q(".920"),UNIFORM_DEBIT)
        assert Q(".124")>Q(".0259")
    return ordinary_left_bank({**data,"anchors":filtered},geometry_only,jobs)

def root_debits(vertices, bank, member):
    if member==-1:
        return tuple((v,UNIFORM_DEBIT) for v in vertices)
    return ordinary_charged_vertices(vertices,bank,member)

def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))

def priced_second_polygon(first, cuts):
    second = ((Q(-1),Q(-1)),(Q(1),Q(-1)),(Q(1),Q(1)),(Q(-1),Q(1)))
    for v,eta,_,cap in cuts:
        v,eta=tuple(map(Q,v)),tuple(map(Q,eta))
        second=clip(second,v,Q(cap)+max(dot(eta,p) for p in first))
    assert second
    return second

def audit_root(data):
    all_roots=tuple(roots())
    assert len(all_roots)==251 and sum(r["inner"] for r in all_roots)==3
    root=all_roots[249]
    region,=data["regions"]
    rect=shared.rectangle(region["first"])
    assert rect==shared.rectangle(REGIONS[region["name"]])
    assert set(root_corners(rect))==set(clip(root["first"],(Q(0),Q(-1)),Q("-.0862")))
    slack=[]
    for piece in region["pieces"]:
        first=root_corners(shared.rectangle(piece["first"]))
        if first:
            second=priced_second_polygon(first,piece["cuts"])
            for n,b in root["rows"][-16:]:
                slack.append(max(dot(n[:2],u) for u in first)+max(dot(n[2:],v) for v in second)-b)
    assert slack and max(slack)<0
    print("root 249, least redundant RF1 slack",str(-max(slack)),float(-max(slack)),flush=True)

if __name__ == "__main__":
    audit_root(read(RECEIPT))
    shared.ordered_corners=root_corners
    shared.left_bank=root_left_bank
    shared.charged_vertices=root_debits
    inherited=tuple(BASE.with_name(f"three_cell_d900_{tag}_0920.json.xz") for tag in BANKS)
    shared.main(expected=REGIONS,receipt=RECEIPT,extra_receipts=inherited)
