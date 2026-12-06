"""Replay the complete intermediate first-head rectangle through .920."""

from pathlib import Path

import check_three_cell_d900_east_link_0920 as shared

REGIONS = {"br": ((".185", ".208"), (".125", ".169"), 13383)}
RECEIPT = Path(__file__).with_name("three_cell_d900_intermediate_bridge_0920.json.xz")


if __name__ == "__main__":
    eastern=RECEIPT.with_name("three_cell_d900_east_link_0920.json.xz")
    shared.main(expected_regions=REGIONS, default_receipt=RECEIPT, extra_receipts=(eastern,))
