"""Replay the west flank first-head rectangle through .920."""

from pathlib import Path

import check_three_cell_d900_east_link_0920 as shared

REGIONS = {
    "west-upper-cover-next": ((".138", ".157"), (".145", ".196"), 7220),
    "central-column-gap": ((".201", ".208"), (".169", ".196"), 5330),
    "far-west-upper-core-next": ((".124", ".138"), (".170", ".196"), 6031),
}
RECEIPT = Path(__file__).with_name("three_cell_d900_west_flank_0920.json.xz")


if __name__ == "__main__":
    inherited = tuple(shared.RECEIPT.with_name(f"three_cell_d900_{tag}_0920.json.xz")
                      for tag in ("east_link", "intermediate_bridge", "lower_join", "west_link", "west_low"))
    shared.main(expected_regions=REGIONS, default_receipt=RECEIPT, extra_receipts=inherited)
