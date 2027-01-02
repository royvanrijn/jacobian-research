"""Detect stale human-facing navigation without replaying mathematics."""

from copy import deepcopy
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import research


class CurrentNavigationTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name) / "research"
        self.root.mkdir()
        change = patch.object(research, "ROOT", self.root)
        change.start()
        self.addCleanup(change.stop)
        self.data = {"topics": [{
            "id": "moments", "title": "Moments", "summary": "Current mathematics.",
            "status": "The larger question remains open.", "readme": "moments/README.md",
            "results": [{"id": "two-pair", "title": "Two-pair counterexample",
                         "state": "proved", "scope": "A scoped theorem.",
                         "canonical_source": "proof.md"}],
            "open_questions": [{"question": "Does the larger statement hold?",
                                "source": "proof.md"}],
        }]}

    def write_navigation(self, data):
        for path, text in research.navigation_outputs(data).items():
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text)

    def test_stale_research_index_or_topic_guide_is_rejected(self):
        for relative in ("README.md", "moments/README.md"):
            with self.subTest(page=relative):
                self.write_navigation(self.data)
                (self.root / relative).write_text("Outdated status.\n")
                with self.assertRaisesRegex(AssertionError, "is stale"):
                    research.check_navigation(self.data)

    def test_changed_result_state_cannot_leave_the_topic_table_behind(self):
        self.write_navigation(self.data)
        changed = deepcopy(self.data)
        changed["topics"][0]["results"][0]["state"] = "partial"
        for path, text in research.navigation_outputs(changed).items():
            if path != self.root / "moments/README.md":
                path.write_text(text)
        with self.assertRaisesRegex(AssertionError, "moments/README.md is stale"):
            research.check_navigation(changed)
        self.write_navigation(changed)
        research.check_navigation(changed)

    def test_later_revision_links_to_its_own_guide_and_identifies_the_preprint(self):
        paper = self.root.parent / "results" / "paper"
        paper.mkdir(parents=True)
        (paper / "metadata.json").write_text(
            '{"status":"revision","hexagon":"https://hexagonmath.org/2612.12589v1"}')
        topic = self.data["topics"][0]
        topic["results"][0]["canonical_source"] = "../results/paper/main.tex"
        page = research.render_topic(topic)
        self.assertIn("Local revision of [Hexagon preprint](https://hexagonmath.org/2612.12589v1)", page)
        self.assertIn("[Source](../../results/paper/README.md)", page)

    def test_verified_public_version_links_to_the_paper_guide(self):
        paper = self.root.parent / "results" / "paper"
        paper.mkdir(parents=True)
        (paper / "metadata.json").write_text(
            '{"status":"ready-for-review","hexagon":"https://hexagonmath.org/2612.12589v2",'
            '"submission":{"status":"published","public_record_verified":true}}')
        topic = self.data["topics"][0]
        topic["results"][0]["canonical_source"] = "../results/paper/main.tex"
        page = research.render_topic(topic)
        self.assertIn("[Hexagon preprint](https://hexagonmath.org/2612.12589v2)", page)
        self.assertNotIn("Local revision", page)
        self.assertIn("[Source](../../results/paper/README.md)", page)

    def test_rendering_cannot_target_a_published_file(self):
        self.data["topics"][0]["readme"] = "../results/paper/main.tex"
        with self.assertRaisesRegex(AssertionError, "topic guide must be its own README"):
            research.navigation_outputs(self.data)


if __name__ == "__main__":
    unittest.main()
