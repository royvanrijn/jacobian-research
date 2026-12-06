"""Replay direct D900 stability between .088 and .101 in the western region."""

from pathlib import Path

from check_three_cell_d900_adaptive_price_cover_0920 import RECEIPT as BASE

import check_three_cell_d900_lower_join_0920 as shared

REGIONS = {"west-under-1456-midlow": ((".138", ".1456"), (".088", ".101"))}
RECEIPT = Path(__file__).with_name("three_cell_d900_west_under_1456_midlow_0920.json.xz")

if __name__ == "__main__":
    inherited = tuple(BASE.with_name(f"three_cell_d900_{tag}_0920.json.xz")
                      for tag in ("lower_join", "west_link", "west_low", "west_side", "west_ordered",
                                  "west_flank", "central_east_full", "low_seams", "western_slices",
                                  "western_extension", "west_under_1494", "west_under_1456_top"))
    shared.main(expected=REGIONS, receipt=RECEIPT, extra_receipts=inherited)
