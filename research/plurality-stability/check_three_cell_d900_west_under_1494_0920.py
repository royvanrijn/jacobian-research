"""Replay direct D900 stability below the .1494 western join."""

from pathlib import Path

from check_three_cell_d900_adaptive_price_cover_0920 import RECEIPT as BASE

import check_three_cell_d900_lower_join_0920 as shared

REGIONS = {"west-under-1494": ((".1456", ".1494"), (".0728", ".0975"))}
RECEIPT = Path(__file__).with_name("three_cell_d900_west_under_1494_0920.json.xz")

if __name__ == "__main__":
    inherited = tuple(BASE.with_name(f"three_cell_d900_{tag}_0920.json.xz")
                      for tag in ("lower_join", "west_link", "west_low", "west_side", "west_ordered",
                                  "west_flank", "central_east_full", "low_seams", "western_slices",
                                  "western_extension"))
    shared.main(expected=REGIONS, receipt=RECEIPT, extra_receipts=inherited)
