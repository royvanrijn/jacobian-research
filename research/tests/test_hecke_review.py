"""Keep the numbered Hecke review list intact when proof locations change."""

import json
from pathlib import Path
import re
import unittest


SERIES = Path(__file__).resolve().parents[2] / "results" / "hecke-algebras-and-arithmetic-at-2"


class HeckeReviewTests(unittest.TestCase):
    def test_review_coverage(self):
        self.assertIn("](TECHNICAL.md#build-and-update)", (SERIES / "README.md").read_text())
        index = (SERIES / "TECHNICAL.md").read_text()
        expected = [
            f"{n:02d}{part}"
            for n in range(1, 32)
            for part in (("a", "b") if n in (1, 19, 31) else ("",))
        ]
        seen = []
        for name in json.loads((SERIES / "metadata.json").read_bytes())["papers"]:
            with self.subTest(source=name):
                unit = SERIES / name
                readme = (unit / "README.md").read_text()
                self.assertIn("](TECHNICAL.md)", readme)
                companion = (unit / "TECHNICAL.md").read_text()
                self.assertIn("## Review\n", companion)
                review = companion.split("## Review\n", 1)[1]
                entries = re.findall(
                    r"^- \[([ xX])\] \*\*(\d{2}[ab]?)\. ([^\n]+)\*\*\n(.*?)(?=^- \[|^### |\Z)",
                    review, re.M | re.S,
                )
                ids = sorted(number for _, number, _, _ in entries)
                self.assertIn(f"]({name}/TECHNICAL.md#review) | {', '.join(ids)} |", index)
                pending = []
                for mark, number, title, body in entries:
                    self.assertRegex(body, r"\]\([^)]+\.tex\)", f"Missing proof link in {number}")
                    if mark == " ":
                        pending.append(f"Review {number}. {title} See TECHNICAL.md#review.")
                steps = json.loads((unit / "metadata.json").read_bytes())["next_steps"]
                self.assertCountEqual([s for s in steps if re.match(r"Review \d", s)], pending)
                seen.extend(ids)
        self.assertCountEqual(seen, expected)
