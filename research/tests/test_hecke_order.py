"""Regression tests for the publication order of the Hecke proofs."""

from contextlib import redirect_stdout
from importlib.util import module_from_spec, spec_from_file_location
from io import StringIO
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest


RESEARCH = Path(__file__).resolve().parents[1]
SERIES = RESEARCH.parent / "unpublished" / "hecke-algebras-and-arithmetic-at-2"
spec = spec_from_file_location("hecke_build", SERIES / "build.py")
build = module_from_spec(spec)
spec.loader.exec_module(build)


class HeckeOrderTests(unittest.TestCase):
    def test_all_article_commands(self):
        self.assertEqual(build.PAPERS, ["I.1", "I.2", "I.3", "II", "III", "IV", "V"])
        for folder, meta in build.ARTICLES:
            with self.subTest(source=folder.name):
                script = os.path.relpath(SERIES / "build.py", folder)
                command = f"python3 {script} --article {meta['number']}"
                self.assertEqual(meta["build"], command)
                self.assertIn(command, (folder / "README.md").read_text())

    def test_paper_homes_match_their_volumes(self):
        homes = []
        for volume in build.SERIES["volumes"]:
            folder = SERIES / ("volume-" + volume["number"].lower())
            pdf = SERIES / volume["pdf"]
            self.assertEqual(pdf.parent, folder)
            self.assertTrue(pdf.is_file())
            for source in volume["sources"]:
                paper = SERIES / source
                self.assertTrue(paper.is_relative_to(folder))
                self.assertTrue((paper / "main.tex").is_file())
                homes.append(source)
        self.assertEqual(homes, build.SERIES["papers"])

    def test_reference_positions_use_both_ends_on_one_page(self):
        left = "series-pos th:test 3 65536 131072\n"
        right = "series-pos th:test 3 196608 131072\n"
        (key, page, rect), = build.reference_rectangles(left + "irrelevant log\n" + right)
        self.assertEqual((key, page), ("th:test", 2))
        self.assertAlmostEqual(rect[0], 72 / 72.27)
        self.assertAlmostEqual(rect[2], 3 * rect[0])
        self.assertLess(rect[1], rect[3])
        for end in ("", left, right.replace("test", "other"), right.replace(" 3 ", " 4 ")):
            with self.subTest(end=end), self.assertRaises(ValueError):
                list(build.reference_rectangles(left + end))

    def test_only_the_trailer_identifier_can_vary(self):
        def pdf(body, tag):
            pair = b"/ID [<" + tag * 32 + b"> <" + tag * 32 + b">]"
            return (body + b"xref\ntrailer\n<<" + pair + b">>\nstartxref\n"
                    + str(len(body)).encode() + b"\n%%EOF\n")

        with TemporaryDirectory() as tmp:
            old, new = Path(tmp) / "old.pdf", Path(tmp) / "new.pdf"
            new.write_bytes(pdf(b"one", b"A"))
            self.assertFalse(build.same_article(old, new))
            old.write_bytes(pdf(b"one", b"B"))
            self.assertTrue(build.same_article(old, new))
            new.write_bytes(pdf(b"two", b"A"))
            self.assertFalse(build.same_article(old, new))

    def test_unregistered_chapter_cannot_bypass_the_order_check(self):
        chapter = SERIES / "volume-iii/logarithms.tex"
        key = "../unpublished/" + SERIES.name + "/volume-iii/logarithms.tex"
        docs = []
        status = {"graph": {"coverage": {"documents": docs}}}
        with self.assertRaisesRegex(ValueError, "logarithms.tex"):
            build.check_chapters(status, [chapter])
        docs.append({"path": key, "role": "documentation", "claims": []})
        with self.assertRaisesRegex(ValueError, "logarithms.tex"):
            build.check_chapters(status, [chapter])

    def test_manuscript_order(self):
        with redirect_stdout(StringIO()):
            build.check_order()

    def test_forward_routes_even_without_a_tex_citation(self):
        status = json.loads((RESEARCH / "MATH_STATUS.json").read_bytes())
        rules = {rule["conclusion"]: rule for rule in status["graph"]["implications"]}
        for conclusion, later, order in (
            ("MS-FULL-TYPE", "MS-BRANCHES", "I.1 -> I.2"),
            ("MS-HILBERT-DEFECT", "MS-HILBERT-SQUARE-LEVELS", "I.1 -> I.2"),
            ("MINIMAL-CUBIC-TWELVE", "MS-PRIMITIVE-PARITY", "I.1 -> I.2"),
            ("MS-NEW-SIGN-COUNT", "MS-INERT-TRACE-IDEAL", "I.2 -> I.3"),
            ("ALIGNED-CLASS-COTANGENT", "MS-MANIN-CONNECTED", "I.3 -> II"),
            ("DYADIC-ROW-SLICE", "MS-MANIN-MULTIPLIER", "I.3 -> II"),
            ("MS-MANIN-QUADRATIC", "MS-SELMER-LINE", "II -> III"),
            ("TWIST-LOG-HISTORIES", "JOINT-PAIRINGS", "III -> IV"),
            ("OVERLAP-RECIPROCITY", "CUBE-RELAXED-MATRIX", "IV -> V"),
            ("SIXTEEN-THRESHOLD", "SHA-PATH-TOWER", "IV -> V"),
            ("SPECTRUM-MARKS", "KUMMER-OBSTRUCTION", "III -> V"),
            ("LIFTING-THRESHOLD", "KUMMER-FOUR-OUTCOMES", "IV -> V"),
        ):
            with self.subTest(conclusion=conclusion), redirect_stdout(StringIO()):
                rule = rules["ARITH-HECKE-" + conclusion]
                dependency = "ARITH-HECKE-" + later
                rule["premises"].append(dependency)
                try:
                    with self.assertRaises(ValueError) as error:
                        build.check_proof_order(status)
                    self.assertIn(order, str(error.exception))
                    self.assertIn(dependency, str(error.exception))
                finally:
                    rule["premises"].pop()

    def test_later_evidence_through_a_note(self):
        # The intermediate result is not a TeX declaration. Its support is
        # only in I.2, so the first paper cannot use it, even indirectly.
        node = {"id": "early"}
        evidence = {"id": "late", "kind": "source", "sources": [
            {"path": "../unpublished/" + SERIES.name + "/volume-i/02-level-raising/P1.tex"}]}
        doc = {"path": "../unpublished/" + SERIES.name + "/volume-i/01-method/prime-level.tex",
               "role": "manuscript", "statements": [{"nodes": ["early"]}],
               "claims": ["early"], "dependencies": []}
        graph = {"nodes": [node, evidence, {"id": "note"}],
                 "coverage": {"documents": [doc]}, "equivalences": [],
                 "implications": [{"conclusion": "early", "premises": ["note"]},
                                  {"conclusion": "note", "premises": ["late"]}],
                 "proof_links": {"links": []}}
        with self.assertRaisesRegex(ValueError, "early -> note -> late"):
            build.check_proof_order({"graph": graph, "topics": []})
