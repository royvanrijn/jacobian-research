"""Replay direct D900 stability below the western shoulder."""

from pathlib import Path

from check_three_cell_d900_adaptive_price_cover_0920 import RECEIPT as BASE

import check_three_cell_d900_lower_join_0920 as shared

REGIONS = {"west-shoulder-bottom": ((".157", ".165"), (".0785", ".093"))}
RECEIPT = Path(__file__).with_name("three_cell_d900_west_shoulder_bottom_0920.json.xz")

if __name__ == "__main__":
    inherited = tuple(BASE.with_name(f"three_cell_d900_{tag}_0920.json.xz")
                      for tag in ("lower_join", "west_link", "west_low", "west_side", "west_ordered",
                                  "west_flank", "central_east_full", "low_seams"))
    shared.main(expected=REGIONS, receipt=RECEIPT, extra_receipts=inherited)
