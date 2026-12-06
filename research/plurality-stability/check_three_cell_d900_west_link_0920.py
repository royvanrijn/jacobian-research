"""Replay the west first-head rectangles through .920."""

from pathlib import Path

import check_three_cell_d900_east_link_0920 as shared

REGIONS = {
    "ws-seam": ((".172", ".185"), (".138", ".166"), 8080),
    "ws-upper": ((".157", ".172"), (".164", ".196"), 6308),
    "west-middle": ((".157", ".172"), (".138", ".164"), 8288),
}
RECEIPT = Path(__file__).with_name("three_cell_d900_west_link_0920.json.xz")


if __name__ == "__main__":
    inherited = tuple(shared.RECEIPT.with_name(f"three_cell_d900_{tag}_0920.json.xz")
                      for tag in ("east_link", "intermediate_bridge", "lower_join"))
    shared.main(expected_regions=REGIONS, default_receipt=RECEIPT, extra_receipts=inherited)
