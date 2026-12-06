# Replay the full ordered first-head comparisons in the far-western region.
from pathlib import Path

from check_three_cell_d900_adaptive_price_cover_0920 import RECEIPT as BASE

import check_three_cell_d900_lower_join_0920 as shared

REGIONS = {
    "fw-north-tip": ((".098", ".106"), (".182", ".196")),
    "fw-upper": ((".106", ".124"), (".155", ".196")),
    "fw-middle-high": ((".124", ".138"), (".140", ".170")),
    "fw-tip-low": ((".098", ".106"), (".154", ".182")),
    "fw-tip-far": ((".0775", ".098"), (".155", ".196")),
}
RECEIPT = Path(__file__).with_name("three_cell_d900_far_west_0920.json.xz")
EXTRA = (
    "lower_join", "west_link", "west_low", "west_side", "west_ordered",
    "west_flank", "west_shoulder_bottom", "central_east_full", "low_seams",
    "western_slices", "western_extension",
)

if __name__ == "__main__":
    inherited = tuple(BASE.with_name(f"three_cell_d900_{tag}_0920.json.xz") for tag in EXTRA)
    shared.main(expected=REGIONS, receipt=RECEIPT, extra_receipts=inherited)
