"""Regression tests for the publication order of the Hecke proofs."""

from contextlib import redirect_stdout
from importlib.util import module_from_spec, spec_from_file_location
from io import StringIO
import json
from pathlib import Path
import unittest


RESEARCH = Path(__file__).resolve().parents[1]
SERIES = RESEARCH.parent / "unpublished" / "hecke-algebras-and-arithmetic-at-2"
spec = spec_from_file_location("hecke_build", SERIES / "build.py")
build = module_from_spec(spec)
spec.loader.exec_module(build)


class HeckeOrderTests(unittest.TestCase):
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
            ("MS-MANIN-QUADRATIC", "MS-SELMER-LINE", "II -> III"),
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
            {"path": "../unpublished/" + SERIES.name + "/02-level-raising/P1.tex"}]}
        doc = {"path": "../unpublished/" + SERIES.name + "/01-method/prime-level.tex",
               "role": "manuscript", "statements": [{"nodes": ["early"]}],
               "claims": ["early"], "dependencies": []}
        graph = {"nodes": [node, evidence, {"id": "note"}],
                 "coverage": {"documents": [doc]}, "equivalences": [],
                 "implications": [{"conclusion": "early", "premises": ["note"]},
                                  {"conclusion": "note", "premises": ["late"]}],
                 "proof_links": {"links": []}}
        with self.assertRaisesRegex(ValueError, "early -> note -> late"):
            build.check_proof_order({"graph": graph, "topics": []})
