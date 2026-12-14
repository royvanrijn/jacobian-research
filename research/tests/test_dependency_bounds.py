"""Compare bounds only when their mathematical scopes agree."""

from pathlib import Path
import sys
from types import SimpleNamespace
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from dependency_bounds import _number, bound_comparisons, bounds_records


class BoundsTests(unittest.TestCase):
    def graph(self, rows):
        nodes, evaluation = {}, {}
        for node_id, domain, sense, value, state, assumptions in rows:
            nodes[node_id] = {"title": node_id, "bounds": [{
                "quantity": "collision dimension", "domain": domain, "sense": sense, "value": value}]}
            evaluation[node_id] = {"state": state, "assumptions": assumptions, "dependency_coverage": "partial"}
        return SimpleNamespace(nodes=nodes, evaluate=lambda: evaluation, impact=lambda node_id: [node_id + "-consumer"])

    def test_intersection_retains_the_original_domain_and_symbolic_estimate(self):
        graph = self.graph([("wide", "0<t<=1", "upper", 20, "proved", []),
                            ("strict", "0<t<=u<1 fixed", "upper", 10, "proved", [])])
        wide = graph.nodes["wide"]["bounds"][0]
        strict = graph.nodes["strict"]["bounds"][0]
        wide["also_bounded_by"] = "strict"
        for bound, expression in ((wide, "O(X)"), (strict, "O_u(1)")):
            del bound["value"]
            bound["expression"] = expression
        first = bounds_records(graph)[0]
        self.assertEqual((first["domain"], first["expression"]), ("0<t<=1", "O(X)"))
        self.assertEqual(first["intersection"]["domain"], "0<t<=u<1 fixed")
        self.assertEqual(first["intersection"]["bound"], "O_u(1)")
        self.assertFalse(bound_comparisons(graph))
        self.assertNotIn("intersection", wide)
        for state, assumptions in (("conditional", ["H"]), ("stale", []), ("proved", ["H"])):
            graph.evaluate()["strict"].update(state=state, assumptions=assumptions)
            updated = bounds_records(graph)[0]
            self.assertFalse(updated["intersection"]["available"])
            self.assertNotIn("bound", updated["intersection"])
            self.assertEqual(updated["state"], "proved")
        graph.evaluate()["strict"].update(state="proved", assumptions=[])
        strict["domain_excluded_by"] = "wide"
        self.assertFalse(bounds_records(graph)[0]["intersection"]["available"])

    def test_intersection_requires_a_unique_compatible_quantity(self):
        for change in ({"quantity": "other"}, {"sense": "lower"}, {"units": "degrees"},
                       {"parameters": {"x": 1}}, {"duplicate": True}, {"missing": True}):
            with self.subTest(change=change):
                graph = self.graph([("wide", "all", "upper", 20, "proved", []),
                                    ("strict", "some", "upper", 10, "proved", [])])
                graph.nodes["wide"]["bounds"][0]["also_bounded_by"] = "strict"
                rows = graph.nodes["strict"]["bounds"]
                if "duplicate" in change:
                    rows.append(rows[0].copy())
                elif "missing" in change:
                    rows.clear()
                else:
                    rows[0].update(change)
                with self.assertRaisesRegex(AssertionError, "matching intersecting bound"):
                    bounds_records(graph)

    def test_literal_notation_is_compared_exactly(self):
        def number(text):
            return _number({"expression": text})

        self.assertEqual(number(".3"), number("1/10 + 1/5"))
        self.assertEqual(number("3"), number("3/1"))
        self.assertEqual(number("393/500+1/700000"), number("550201/700000"))
        self.assertLess(number("197/250 + 1/20000000"), number("0.788000051"))
        self.assertEqual(number("2^-362") * 2**362, 1)
        self.assertEqual(number("2^(-1655)") * 2**1655, 1)
        self.assertEqual(number("1-1.5*10^-11"), number("0.999999999985"))
        self.assertEqual(number("1-10^-41") + number("10^(-41)"), 1)
        self.assertEqual(number("537/10^8"), number("5.37*10^(-6)"))
        for text in ("2^(-362", "2^-362)", "2^-n", "2^(2^15)", "2^-9999", "1/10^9999",
                     "1-10^-41*x", "2*e^-9", "10^-2+1", "2^3/2"):
            self.assertIsNone(number(text))
        for text in ("1/0", "1/2 + 1/0", "1/2 + f(x)", "2.0e3", "1/2 + 1/3 + 1/6", "1" * 101):
            self.assertIsNone(number(text))

    def test_range_overlap_preserves_both_ranges_and_rejects_point_values(self):
        graph = self.graph([("early", "ordinary", "range", 12, "proved", []),
                            ("all", "ordinary", "range", 2, "proved", [])])
        for node, expression in (("early", "2 <= N <= 12"), ("all", "N >= 2")):
            row = graph.nodes[node]["bounds"][0]
            del row["value"]
            row["expression"] = expression
        graph.nodes["early"]["bounds"][0]["also_bounded_by"] = "all"
        row = bounds_records(graph)[0]
        self.assertEqual(row["expression"], "2 <= N <= 12")
        self.assertEqual(row["intersection"]["bound"], "N >= 2")
        self.assertEqual(bound_comparisons(graph), [])
        graph.nodes["all"]["bounds"][0]["sense"] = "exact"
        with self.assertRaisesRegex(AssertionError, "matching intersecting bound"):
            bounds_records(graph)

    def test_stronger_bound_reports_consumers_without_changing_status(self):
        graph = self.graph([("old", "cubic-linear", "upper", 90, "proved", []),
                            ("new", "cubic-linear", "upper", 89, "proved", [])])
        compared = bound_comparisons(graph)
        self.assertEqual(compared[0]["best_upper"], 89)
        self.assertEqual(compared[0]["opportunities"][0]["affected"], ["old-consumer"])

    def test_general_and_cubic_classes_are_not_compared(self):
        graph = self.graph([("general", "ordinary polynomial maps", "upper", 3, "proved", []),
                            ("cubic", "cubic-linear maps", "upper", 89, "proved", [])])
        self.assertEqual(len(bound_comparisons(graph)), 2)
        self.assertTrue(all(not row["opportunities"] for row in bound_comparisons(graph)))

    def test_conditional_improvement_cannot_replace_unconditional_bound(self):
        graph = self.graph([("known", "same", "upper", 12, "proved", []),
                            ("hypothesis", "same", "upper", 10, "conditional", ["H"])])
        compared = bound_comparisons(graph)
        self.assertEqual(len(compared), 2)
        self.assertTrue(all(not row["opportunities"] for row in compared))

    def test_proved_exclusion_retires_comparison_while_retaining_bound(self):
        graph = self.graph([("old", "excluded class", "lower", 4, "proved", []),
                            ("new", "excluded class", "lower", 6, "proved", []),
                            ("other", "separate class", "lower", 2, "proved", [])])
        graph.nodes["exclusion"] = {"title": "Exclusion theorem"}
        for node_id in ("old", "new"):
            graph.nodes[node_id]["bounds"][0]["domain_excluded_by"] = "exclusion"
        for state in ("proved", "conditional", "stale"):
            with self.subTest(state=state):
                graph.evaluate()["exclusion"] = {
                    "state": state, "assumptions": [], "dependency_coverage": "partial"}
                self.assertEqual(len(bounds_records(graph)), 3)
                self.assertEqual(len(bound_comparisons(graph)), 1 if state == "proved" else 2)

    def test_recorded_replacement_keeps_the_older_bound_as_a_fallback(self):
        graph = self.graph([("old", "same", "lower", 4, "proved", []),
                            ("replacement", "same", "lower", 6, "proved", [])])
        graph.nodes["old"]["bounds"][0]["superseded_by"] = "replacement"

        comparison = bound_comparisons(graph)[0]
        self.assertEqual(comparison["opportunities"], [])
        self.assertEqual(comparison["recorded_updates"], [
            {"weaker_claim": "old", "sense": "lower", "old_value": 4,
             "stronger_value": 6, "replacement": "replacement"}])
        self.assertEqual(len(bounds_records(graph)), 2)

        graph.evaluate()["replacement"]["state"] = "stale"
        comparison = bound_comparisons(graph)[0]
        self.assertEqual(comparison["best_lower"], 4)
        self.assertEqual(comparison["recorded_updates"], [])

    def test_recorded_replacement_does_not_hide_a_further_improvement(self):
        graph = self.graph([("old", "same", "upper", 10, "conditional", ["H"]),
                            ("replacement", "same", "upper", 9, "conditional", ["H"]),
                            ("new", "same", "upper", 8, "conditional", ["H"])])
        graph.nodes["old"]["bounds"][0]["superseded_by"] = "replacement"

        comparison = bound_comparisons(graph)[0]
        self.assertEqual(comparison["recorded_updates"], [])
        self.assertEqual([row["weaker_claim"] for row in comparison["opportunities"]], ["old", "replacement"])

        graph.evaluate()["new"]["state"] = "stale"
        self.assertEqual(len(bound_comparisons(graph)[0]["recorded_updates"]), 1)
        graph.evaluate()["replacement"]["assumptions"] = ["K"]
        self.assertTrue(all(not row["recorded_updates"] for row in bound_comparisons(graph)))

    def test_recorded_replacement_must_strictly_improve_an_identical_bound(self):
        for target_domain, target_sense, target_value in (
                ("different", "lower", 6), ("same", "upper", 6), ("same", "lower", 4)):
            with self.subTest(domain=target_domain, sense=target_sense, value=target_value):
                graph = self.graph([("old", "same", "lower", 4, "proved", []),
                                    ("replacement", target_domain, target_sense, target_value, "proved", [])])
                graph.nodes["old"]["bounds"][0]["superseded_by"] = "replacement"
                with self.assertRaisesRegex(AssertionError, "strictly improve"):
                    bounds_records(graph)

    def test_recorded_replacements_propagate_through_a_chain(self):
        graph = self.graph([("old", "same", "lower", 4, "proved", []),
                            ("middle", "same", "lower", 6, "proved", []),
                            ("new", "same", "lower", 8, "proved", [])])
        graph.nodes["old"]["bounds"][0]["superseded_by"] = "middle"
        graph.nodes["middle"]["bounds"][0]["superseded_by"] = "new"

        comparison = bound_comparisons(graph)[0]
        self.assertEqual(comparison["opportunities"], [])
        self.assertEqual([row["replacement"] for row in comparison["recorded_updates"]],
                         ["new", "new"])
        self.assertEqual(len(bounds_records(graph)), 3)

        # A changed intermediate proof must expose the unpropagated improvement.
        graph.evaluate()["middle"]["state"] = "stale"
        comparison = bound_comparisons(graph)[0]
        self.assertEqual(comparison["recorded_updates"], [])
        self.assertEqual(comparison["opportunities"][0]["weaker_claim"], "old")

        # An intermediate conditional theorem cannot bridge unconditional bounds.
        graph.evaluate()["middle"].update(state="conditional", assumptions=["H"])
        comparison = next(row for row in bound_comparisons(graph) if row["state"] == "proved")
        self.assertEqual(comparison["recorded_updates"], [])
        self.assertEqual(comparison["opportunities"][0]["weaker_claim"], "old")

    def test_replacement_chain_checks_the_matching_assertion_on_multi_bound_nodes(self):
        graph = self.graph([("old", "same", "lower", 4, "proved", []),
                            ("middle", "same", "lower", 6, "proved", []),
                            ("new", "same", "lower", 8, "proved", [])])
        graph.nodes["old"]["bounds"][0]["superseded_by"] = "middle"
        graph.nodes["middle"]["bounds"].append({
            "quantity": "collision dimension", "domain": "other", "sense": "lower",
            "value": 7, "superseded_by": "new"})
        graph.nodes["new"]["bounds"].append({
            "quantity": "collision dimension", "domain": "other", "sense": "lower", "value": 9})

        comparison = next(row for row in bound_comparisons(graph) if row["domain"] == "same")
        self.assertEqual(comparison["recorded_updates"], [])
        self.assertEqual([row["weaker_claim"] for row in comparison["opportunities"]],
                         ["old", "middle"])

    def test_exact_fractions_and_tiny_widths_keep_their_literals(self):
        for old, new in (("9/11", "10/12"), ("2^-362", "1/6400000000"),
                         ("10^(-750000)/2", "10^(-155702)/2"),
                         ("10^(-98)/2", "2*10^(-96)")):
            with self.subTest(old=old):
                graph = self.graph([("A", "same", "lower", 0, "proved", []),
                                    ("B", "same", "lower", 0, "proved", [])])
                for name, expr in (("A", old), ("B", new)):
                    bound = graph.nodes[name]["bounds"][0]
                    del bound["value"]
                    bound["expression"] = expr
                report = bound_comparisons(graph)[0]
                self.assertEqual(report["best_lower"], new)
                self.assertEqual(report["opportunities"][0]["old_value"], old)
                graph.nodes["A"]["bounds"][0]["superseded_by"] = "B"
                self.assertEqual(bound_comparisons(graph)[0]["opportunities"], [])

    def test_fraction_comparison_keeps_symbolic_and_parameter_cases_separate(self):
        graph = self.graph([("A", "same", "lower", 0.1, "proved", []),
                            ("B", "same", "upper", 1, "proved", [])])
        bound = graph.nodes["B"]["bounds"][0]
        del bound["value"]
        bound["expression"] = "1/10"
        self.assertFalse(bound_comparisons(graph)[0]["conflict"])
        bound["expression"] = "1/11"
        self.assertTrue(bound_comparisons(graph)[0]["conflict"])
        bound["parameters"] = {"d": 3}
        self.assertEqual(len(bound_comparisons(graph)), 2)
        bound["expression"] = "1/11 + epsilon"
        self.assertEqual(len(bound_comparisons(graph)), 1)

    def test_local_hypotheses_survive_evaluation_and_partition_comparisons(self):
        graph = self.graph([("A", "same", "lower", 1, "conditional", ["global"]),
                            ("B", "same", "lower", 2, "conditional", ["global"])])
        graph.nodes["B"]["bounds"][0]["assumptions"] = "local"
        self.assertEqual(bounds_records(graph)[1]["assumptions"], ["global", "local"])
        self.assertEqual(len(bound_comparisons(graph)), 2)
        graph.nodes["A"]["bounds"][0]["superseded_by"] = "B"
        with self.assertRaisesRegex(AssertionError, "strictly improve"):
            bounds_records(graph)
        graph.nodes["A"]["bounds"][0]["assumptions"] = ["local"]
        self.assertEqual(len(bound_comparisons(graph)[0]["recorded_updates"]), 1)

    def test_inconsistent_bounds_are_exposed(self):
        graph = self.graph([("upper", "same", "upper", 3, "proved", []),
                            ("lower", "same", "lower", 4, "proved", [])])
        self.assertTrue(bound_comparisons(graph)[0]["conflict"])


if __name__ == "__main__":
    unittest.main()
