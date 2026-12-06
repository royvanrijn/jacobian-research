'''Replay the complete low-x .1355–.142 D900 tip strip.'''
from pathlib import Path

from check_three_cell_d900_adaptive_price_cover_0920 import RECEIPT as BASE

import check_three_cell_d900_lower_join_0920 as shared

REGIONS = {"fw-tip-look": ((".06775", ".106"), (".1355", ".142"))}
RECEIPT = Path(__file__).with_name("three_cell_d900_far_west_tip_0920.json.xz")
EXTRA = (
    "lower_join", "west_link", "west_low", "west_side", "west_ordered",
    "west_flank", "west_shoulder_bottom", "central_east_full", "low_seams",
    "western_slices", "western_extension", "far_west", "far_west_floor",
    "west_under_1456_top", "west_under_1494", "final_western_wedge", "far_west_next",
)

if __name__ == "__main__":
    inherited = tuple(BASE.with_name(f"three_cell_d900_{tag}_0920.json.xz") for tag in EXTRA)
    shared.main(expected=REGIONS, receipt=RECEIPT, extra_receipts=inherited)
