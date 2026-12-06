"""Replay direct D900 stability on the certified western rectangles."""

from pathlib import Path

from check_three_cell_d900_adaptive_price_cover_0920 import RECEIPT as BASE

import check_three_cell_d900_lower_join_0920 as shared

REGIONS = {
    "western-right-under": ((".1532", ".157"), (".069", ".088")),
    "western-upper-slice": ((".138", ".157"), (".126", ".145")),
    "western-mid-slice": ((".1456", ".157"), (".1165", ".126")),
    "western-upper-shoulder": ((".1494", ".157"), (".107", ".1165")),
    "western-right-shoulder": ((".1532", ".157"), (".088", ".107")),
    "western-mid-shoulder": ((".1494", ".1532"), (".088", ".0975")),
    "western-mid-gap": ((".1494", ".1532"), (".0975", ".107")),
}
RECEIPT = Path(__file__).with_name("three_cell_d900_western_slices_0920.json.xz")

if __name__ == "__main__":
    inherited = tuple(BASE.with_name(f"three_cell_d900_{tag}_0920.json.xz")
                      for tag in ("lower_join", "west_link", "west_low", "west_side", "west_ordered",
                                  "west_flank", "central_east_full", "low_seams"))
    shared.main(expected=REGIONS, receipt=RECEIPT, extra_receipts=inherited)
