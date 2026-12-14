"""Inspect quantitative claims without silently changing their domains."""

from collections import defaultdict
from decimal import Decimal
from fractions import Fraction
import json
import math
import re

SENSES = {"upper", "lower", "exact", "range", "criterion"}


def _scope_key(bound):
    return json.dumps([bound["quantity"], bound["domain"], bound.get("parameters", {}),
                       bound.get("units"), bound.get("conditions", [])], sort_keys=True)


def _number(bound):
    """Order literal numbers exactly. Never evaluate arbitrary formula text."""
    if "value" in bound:
        return Fraction(str(bound["value"]))
    expression = bound.get("expression", "")
    if re.fullmatch(r"-?(?:[0-9]{1,100}|[0-9]{0,100}\.[0-9]{1,100})", expression):
        return Fraction(expression)
    # Some certified endpoints are recorded as an anchor plus a rational
    # increment. Keep that notation in reports and compare the exact sum.
    rational = r"[0-9]{1,100}/[1-9][0-9]{0,99}"
    if re.fullmatch(rf"-?{rational}(?: *\+ *{rational})?", expression):
        return sum(Fraction(term.strip()) for term in expression.split("+"))
    # The near-one widths would underflow as floats. Keep the exponent
    # compact, even for the first cutoff at one half of 10^(-750000).
    half = re.fullmatch(r"10\^\(-([0-9]{1,7})\)/2", expression)
    if half:
        return Decimal((0, (5,), -int(half[1]) - 1))
    twice = re.fullmatch(r"2\*10\^\(-([0-9]{1,7})\)", expression)
    if twice:
        return Decimal((0, (2,), -int(twice[1])))
    # Explicit dyadic and decimal cutoffs, including correlations close
    # to one. Keep the exponent bounded before constructing a fraction.
    # The letter e can be a parameter, so require a literal power here.
    power = re.fullmatch(
        r"(1-)?(?:([0-9]{1,100}(?:\.[0-9]{1,100})?)\*)?"
        r"(2|10)\^(?:\((-?[0-9]{1,4})\)|(-?[0-9]{1,4}))", expression)
    if power:
        exponent = int(power[4] or power[5])
        if abs(exponent) <= 2048:
            value = Fraction(power[2] or 1) * Fraction(int(power[3])) ** exponent
            return 1 - value if power[1] else value
    scaled = re.fullmatch(r"([0-9]{1,100})/10\^([0-9]{1,4})", expression)
    if scaled and int(scaled[2]) <= 2048:
        return Fraction(int(scaled[1]), 10 ** int(scaled[2]))
    return None


def _literal(bound):
    return bound["value"] if "value" in bound else bound["expression"]


def _strictly_improves(replacement, bound):
    sense = bound["sense"]
    if (sense not in {"upper", "lower"} or replacement["sense"] not in {sense, "exact"}
            or _scope_key(replacement) != _scope_key(bound)):
        return False
    new, old = _number(replacement), _number(bound)
    if new is None or old is None:
        return False
    return new < old if sense == "upper" else new > old


def bounds_records(graph, evaluation=None):
    evaluated = graph.evaluate() if evaluation is None else evaluation
    rows = []
    for node_id, node in graph.nodes.items():
        for bound in node.get("bounds", []):
            assert isinstance(bound, dict), "invalid bound: " + node_id
            assert bound.get("sense") in SENSES, "invalid bound sense: " + node_id
            assert isinstance(bound.get("quantity"), str) and bound["quantity"].strip(), "missing bound quantity: " + node_id
            assert isinstance(bound.get("domain"), str) and bound["domain"].strip(), "missing exact bound domain: " + node_id
            numeric = bound.get("value")
            if "value" in bound:
                assert (isinstance(numeric, (int, float)) and not isinstance(numeric, bool)
                        and (isinstance(numeric, int) or math.isfinite(numeric))), (
                            "bound value must be a finite number: " + node_id)
            else:
                assert isinstance(bound.get("expression"), str) and bound["expression"].strip(), (
                    "bound needs finite value or explicit expression: " + node_id)
            assert isinstance(bound.get("parameters", {}), dict), "invalid bound parameters: " + node_id
            conditions = bound.get("assumptions", [])
            if isinstance(conditions, str):
                conditions = [conditions]
            assert isinstance(conditions, list) and all(
                isinstance(value, str) and value.strip() for value in conditions
            ), "invalid bound assumptions: " + node_id
            conditions = sorted(set(conditions))
            exclusion = bound.get("domain_excluded_by")
            if exclusion is not None:
                assert isinstance(exclusion, str) and exclusion in graph.nodes and exclusion != node_id, (
                    "invalid bound domain exclusion: " + node_id)
            domain_excluded = exclusion is not None and evaluated[exclusion]["state"] == "proved"
            rows.append({**bound, "id": node_id, "title": node.get("title", node.get("label", node_id)),
                         "domain_excluded": domain_excluded, "state": evaluated[node_id]["state"],
                         "conditions": conditions,
                         "assumptions": sorted(set(evaluated[node_id]["assumptions"]).union(conditions)),
                         "dependency_coverage": evaluated[node_id]["dependency_coverage"]})
    by_claim = defaultdict(list)
    for row in rows:
        by_claim[row["id"]].append(row)
    for row in rows:
        replacement = row.get("superseded_by")
        if replacement is not None:
            assert isinstance(replacement, str) and replacement != row["id"], (
                "invalid bound replacement: " + row["id"])
            assert any(_strictly_improves(new, row) for new in by_claim.get(replacement, [])), (
                "bound replacement must strictly improve the same numeric assertion: " + row["id"])
        # Restriction to an intersection is always valid for the same
        # quantity. Never infer containment, strict improvement or a new
        # proof of the original claim from a cross-domain annotation.
        other = row.get("also_bounded_by")
        if other is not None:
            assert isinstance(other, str) and other != row["id"], (
                "invalid intersecting bound: " + row["id"])
            matches = [candidate for candidate in by_claim.get(other, [])
                       if ((row["sense"] in {"upper", "lower"}
                            and candidate["sense"] in {row["sense"], "exact"})
                           or row["sense"] == candidate["sense"] == "range")
                       and candidate["quantity"] == row["quantity"]
                       and candidate.get("units") == row.get("units")
                       and candidate.get("parameters", {}) == row.get("parameters", {})]
            assert len(matches) == 1, "need one matching intersecting bound: " + row["id"]
            target = matches[0]
            available = (target["state"] == "proved" and not target["assumptions"]
                         and not target["domain_excluded"] and not row["domain_excluded"])
            row["intersection"] = {"domain": target["domain"], "state": target["state"],
                                   "assumptions": target["assumptions"], "available": available}
            if available:
                row["intersection"]["bound"] = _literal(target)
    return rows


def bound_comparisons(graph, evaluation=None):
    """Compare only numeric assertions with identical declared domains/parameters.

    Conditional and unconditional claims are kept separate. Symbolic formulas,
    restricted families and different dimensions are never compared by guessing.
    A recorded replacement is current only if it attains the best available
    value in the same group, either directly or through recorded replacements.
    """
    groups = defaultdict(list)
    for row in bounds_records(graph, evaluation):
        if row["domain_excluded"] or row["state"] not in {"proved", "conditional"}:
            continue
        if _number(row) is None:
            continue
        if row["sense"] not in {"upper", "lower", "exact"}:
            continue
        key = _scope_key(row), row["state"], tuple(row["assumptions"])
        groups[key].append(row)
    comparisons = []
    for rows in groups.values():
        upper = [row for row in rows if row["sense"] in {"upper", "exact"}]
        lower = [row for row in rows if row["sense"] in {"lower", "exact"}]
        best_upper = min(upper, key=_number, default=None)
        best_lower = max(lower, key=_number, default=None)
        opportunities, recorded_updates = [], []
        for sense, candidates, best in (("upper", upper, best_upper), ("lower", lower, best_lower)):
            stronger_claims = sorted({row["id"] for row in candidates if _number(row) == _number(best)})
            by_claim = defaultdict(list)
            for candidate in candidates:
                by_claim[candidate["id"]].append(candidate)

            def current_replacement(row):
                pending, visited = [row], set()
                while pending:
                    previous = pending.pop()
                    replacement = previous.get("superseded_by")
                    if replacement is None:
                        continue
                    for candidate in by_claim.get(replacement, []):
                        if not _strictly_improves(candidate, previous):
                            continue
                        if _number(candidate) == _number(best):
                            return replacement
                        key = id(candidate)
                        if key not in visited:
                            visited.add(key)
                            pending.append(candidate)
                return None

            for row in candidates:
                if _number(row) == _number(best):
                    continue
                replacement = current_replacement(row)
                update = {"weaker_claim": row["id"], "sense": sense, "old_value": _literal(row),
                          "stronger_value": _literal(best)}
                if replacement in stronger_claims:
                    recorded_updates.append({**update, "replacement": replacement})
                else:
                    opportunities.append({**update, "stronger_claims": stronger_claims,
                                          "affected": graph.impact(row["id"])})
        comparisons.append({"quantity": rows[0]["quantity"], "domain": rows[0]["domain"],
                            "parameters": rows[0].get("parameters", {}), "units": rows[0].get("units"),
                            "state": rows[0]["state"],
                            "assumptions": rows[0]["assumptions"], "best_upper": _literal(best_upper) if best_upper else None,
                            "best_lower": _literal(best_lower) if best_lower else None,
                            "conflict": (best_upper is not None and best_lower is not None
                                         and _number(best_lower) > _number(best_upper)),
                            "claims": sorted({row["id"] for row in rows}),
                            "opportunities": opportunities, "recorded_updates": recorded_updates})
    return comparisons
