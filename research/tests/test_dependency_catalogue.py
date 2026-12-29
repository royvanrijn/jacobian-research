"""Check real retained proof routes against the catalogue's promised dependencies."""

from copy import deepcopy
from fractions import Fraction
import json
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from dependency_graph import DependencyGraph
from dependency_sources import missing_source_closure
from dependency_bounds import bound_comparisons, bounds_records


class CatalogueGraph(DependencyGraph):
    """Run read-only scenarios against one set of hashes for this test class."""

    def __init__(self, data, root):
        super().__init__(data, root, copy_data=False)
        self.baseline = super().evaluate(distinct_blockers=True)

    def evaluate(self, overrides=None, *, distinct_blockers=True):
        if not distinct_blockers:
            return super().evaluate(overrides)
        if not overrides:
            return self.baseline
        return self._evaluate(overrides, distinct_blockers=True, baseline=self.baseline)


class RetainedDependencyTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = json.loads((ROOT / "MATH_STATUS.json").read_text())
        cls.graph = CatalogueGraph(cls.data, ROOT)

    def test_hyperbolic_counts_torsion_moments_and_pell_tail_have_separate_inputs(self):
        counts = (
            "ARITH-ABC-HYPERBOLIC-FULL-ORDERS-LINEAR-COUNT",
            "ARITH-ABC-ROOT-RATIO-ALL-KERNELS-LINEAR-COUNT",
            "ARITH-ABC-MOVING-SQUARE-KERNELS-FULL-SUPPORT-COUNT",
        )
        moments = (
            "GAP-ARITH-ABC-ROOT-RATIO-FIFTH-TWISTED-QUADRATIC-MOMENT",
            "GAP-ARITH-ABC-MOVING-KERNEL-SIGNED-ODD-MOMENT",
            "ARITH-ABC-ROOT-RATIO-FULL-WEIGHTED-CLASS-MOMENT",
            "ARITH-ABC-FIFTH-REFLECTION-NEAR-LINEAR-MOMENTS",
        )
        tail = "GAP-ARITH-QUARTIC-PELL-OCTIC-LARGE-PRIME-SQUARE-TAIL"
        asymptotic = "ARITH-QUARTIC-PELL-SQUAREFREE-CONDUCTOR-ASYMPTOTIC"
        state = self.graph.evaluate()
        for key in (*counts, *moments, tail, asymptotic):
            self.assertEqual(state[key]["state"], "proved", key)
            self.assertFalse(self.graph.nodes[key]["formal_verification"], key)

        state = self.graph.evaluate({"EXT-ARITH-ALPOGE-CLASS-GROUP-TORSION": "open"})
        for key in moments:
            self.assertEqual(state[key]["state"], "open", key)
        for key in (*counts, tail, asymptotic):
            self.assertEqual(state[key]["state"], "proved", key)

        state = self.graph.evaluate({"ARITH-SQUAREFULL-COMMON-RADICAL-DIVISOR": "open"})
        for key in counts:
            self.assertEqual(state[key]["state"], "open", key)
        for key in (*moments, "ARITH-ABC-VARIABLE-HYPERBOLIC-VALUATION-SIGNATURE-DEFECT-COUNT"):
            self.assertEqual(state[key]["state"], "proved", key)

        state = self.graph.evaluate({"EXT-ARITH-POONEN-ABC-PRIME-SQUARE-TAIL": "open"})
        self.assertEqual(state[tail]["state"], "open")
        self.assertEqual(state[asymptotic]["state"], "proved")  # Direct Granville route.
        state = self.graph.evaluate({"GOAL-ARITH-ABC-FINITENESS": "open"})
        for key in (tail, asymptotic):
            self.assertEqual(state[key]["state"], "open", key)
        cp5 = "ARITH-QUARTIC-PELL-LARGE-PRIME-DISTINCT-RANK-THREE-CONDUCTORS"
        self.assertEqual(state[cp5]["state"], "proved")

    def test_unconditional_inputs_do_not_decide_the_open_transfer_targets(self):
        state = self.graph.evaluate(distinct_blockers=True)
        for component in ("ERDOS943-EXISTENCE-OF-A-POSITIVE-PAIR-SAVING",
                          "SPLIT-PRIME-BASIS-AT-SIX", "JONES-UNKNOTTING-ONE-AND-ORIENTED-BAND",
                          "EULER-SHEAR-AND-FIXED-VALUE-TRANSCENDENCE"):
            for key in self.graph.components[component]:
                self.assertEqual(state[key]["state"], "open", key)
        for key in ("GAP-EIT-EULER-EXPONENTIAL-INTEGRAL-TEST",
                    "GAP-ARITH-SQUAREFREE-TWIN-HIGHER-ORDER-SIGN",
                    "GAP-ARITH-TWIN-PRIMES-INFINITE",
                    "GAP-JONES-UNIT-POLYNOMIAL-NONTRIVIAL-KNOT",
                    "GAP-JC2-COMMON-SOURCE-FRAME-THROUGH-23"):
            self.assertEqual(state[key]["state"], "open", key)
        minimum = "JAC-DIX-MOMENTUM-FRAME-MINIMUM-42"
        self.assertEqual(state[minimum]["state"], "proved")
        self.assertEqual(self.graph.nodes[minimum]["bounds"][0]["value"], 42)

    def test_open_bridges_keep_their_own_hypotheses(self):
        saving = "GAP-ARITH-ERDOS943-POSITIVE-SAVING-ACTUAL-CURVE-CAPACITY"
        parity = "GAP-ARITH-ROUGH-TWIN-ONE-SIDED-PARITY"
        least = "GAP-ARITH-EISENSTEIN-LEAST-PRIME-PAIR-POINTWISE"
        band = "GAP-JONES-NONSPLIT-UNKNOT-BAND"
        shear = "GAP-EIT-EULER-FIXED-FIBER-SHEAR-TRANSFER"
        narrow = "GAP-JC2-MAX11-COMMON-SOURCE-FRAME"
        expected = {
            saving: ["GAP-ARITH-ERDOS943-POINTWISE-KERNEL-PAIR-SAVING",
                     "GAP-ARITH-ERDOS943-CONTACT-FOUR-PENCIL-FREQUENCY",
                     "GAP-ARITH-ERDOS943-LONG-COMPLEMENT-KERNEL-PAIR-SAVING"],
            parity: ["GAP-ARITH-SQUAREFREE-TWIN-POSITIVE-SMALL-PARAMETER",
                     "GAP-ARITH-SQUAREFREE-TWIN-SIGNED-COFACTOR-ESTIMATE",
                     "GAP-ARITH-SQUAREFREE-TWIN-RESTRICTED-POSITIVITY",
                     "GAP-ARITH-TWIN-PRIMES-INFINITE",
                     "GAP-ARITH-SQUAREFREE-TWIN-HIGHER-ORDER-SIGN"],
            least: ["GAP-ARITH-SPLIT-PRIMES-MOD-SIX-LOWER-COUNT",
                    "GAP-ARITH-SPLIT-PRIMES-MOD-SIX-ORDER-SEVEN"],
            band: ["GAP-JONES-UNKNOTTING-NUMBER-ONE", "GAP-JONES-UNIT-POLYNOMIAL-NONTRIVIAL-KNOT"],
            shear: ["GAP-EIT-GAMMA-OVER-SQUARE-AND-TATE"],
            narrow: ["GAP-JC2-COMMON-SOURCE-FRAME-THROUGH-23"],
        }
        state = self.graph.evaluate(dict.fromkeys(expected, "proved"), distinct_blockers=True)
        for hypothesis, consequences in expected.items():
            for key in consequences:
                self.assertEqual(state[key]["state"], "conditional", key)
                self.assertEqual(state[key]["assumptions"], [hypothesis], key)
        for key in ("GAP-PRIME-AP-BINARY-EVERY-TARGET", "GAP-ARITH-SPLIT-PRIMES-MOD-TWELVE-ORDER-THIRTEEN",
                    "GAP-ARITH-ERDOS943-ECONOMICAL-CONTENT-RETAINING-AUXILIARY-COVER",
                    "GAP-EIT-EULER-EXPONENTIAL-INTEGRAL-TEST"):
            self.assertEqual(state[key]["state"], "open", key)

    def test_strict_cofactor_sign_needs_no_truncation_or_higher_order_bound(self):
        sign = "GAP-ARITH-SQUAREFREE-TWIN-RESTRICTED-POSITIVITY"
        state = self.graph.evaluate({
            sign: "proved",
            "ARITH-SQUAREFREE-TWIN-SMALL-COFACTOR-REDUCTION": "open",
            "ARITH-SQUAREFREE-TWIN-HIGHER-ORDER-EXTRACTION": "open",
        }, distinct_blockers=True)
        self.assertEqual(state["GAP-ARITH-TWIN-PRIMES-INFINITE"]["assumptions"], [sign])
        self.assertEqual(state["ARITH-SQUAREFREE-TWIN-DIRECT-COFACTOR-EXTRACTION"]["state"], "proved")
        for key in ("ARITH-SQUAREFREE-TWIN-COFACTOR-RESCALING",
                    "GAP-ARITH-SQUAREFREE-TWIN-SIGNED-COFACTOR-ESTIMATE",
                    "GAP-ARITH-SQUAREFREE-TWIN-HIGHER-ORDER-SIGN"):
            self.assertEqual(state[key]["state"], "open", key)

    def test_weaker_or_unrelated_conclusions_do_not_prove_stronger_inputs(self):
        shear = "GAP-EIT-EULER-FIXED-FIBER-SHEAR-TRANSFER"
        tate = "GAP-EIT-TATE-OVER-EULER-SQUARE"
        inputs = [shear, tate, "GAP-JONES-UNIT-POLYNOMIAL-NONTRIVIAL-KNOT",
                  "GAP-ARITH-SQUAREFREE-TWIN-HIGHER-ORDER-SIGN",
                  "GAP-ARITH-ERDOS943-CONTACT-FOUR-PENCIL-FREQUENCY",
                  "GAP-ARITH-SPLIT-PRIMES-MOD-SIX-ORDER-SEVEN"]
        overrides = dict.fromkeys(inputs, "proved")
        overrides["DIX-ORDER-TWELVE-FORTY-TWO-PLANAR-DIFFERENTIAL-ORDER-ALGEBRA"] = "open"
        state = self.graph.evaluate(overrides, distinct_blockers=True)
        self.assertCountEqual(state["GAP-EIT-EULER-EXPONENTIAL-INTEGRAL-TEST"]["assumptions"],
                              [shear, tate])
        self.assertEqual(state["GAP-ARITH-ERDOS943-POINTWISE-KERNEL-PAIR-SAVING"]["assumptions"],
                         [inputs[4]])
        self.assertEqual(state["GAP-ARITH-SPLIT-PRIMES-MOD-SIX-EVERY-TARGET"]["assumptions"],
                         [inputs[5]])
        for key in ("GAP-JONES-NONSPLIT-UNKNOT-BAND", "GAP-ARITH-ROUGH-TWIN-ONE-SIDED-PARITY",
                    "GAP-ARITH-SQUAREFREE-TWIN-POSITIVE-SMALL-PARAMETER",
                    "GAP-ARITH-EISENSTEIN-LEAST-PRIME-PAIR-POINTWISE",
                    "JAC-DIX-MOMENTUM-FRAME-MINIMUM-42"):
            self.assertEqual(state[key]["state"], "open", key)

    def test_linked_coprimality_prefix_and_remaining_orders(self):
        prefix = "FACTORIAL-LINKED-BETA-SHIFTED-COPRIMALITY-THROUGH-"
        previous, current = prefix + "10", prefix + "13"
        regular = "FACTORIAL-LINKED-BETA-CHAIN-THROUGH-9"
        goal = "GAP-FACTORIAL-BINARY-LINKED-BETA-COPRIMALITY"
        residual = "GAP-FACTORIAL-LINKED-BETA-SHARED-RESIDUAL"
        self.assertEqual(self.graph.nodes[previous]["bounds"][0]["superseded_by"], current)
        self.assertEqual(self.graph.nodes[current]["bounds"][0]["expression"], "13")
        self.assertEqual(self.graph.nodes[regular]["bounds"][0]["expression"], "9")
        state = self.graph.evaluate(distinct_blockers=True)
        self.assertEqual(state[current]["state"], "proved")
        proof = "FACTORIAL-LINKED-BETA-ALL-ORDERS"
        for key in (proof, goal, residual):
            self.assertEqual(state[key]["state"], "proved", key)
            self.assertEqual(state[key]["assumptions"], [])
        self.assertEqual(state["GAP-FACTORIAL-LINKED-BETA-REGULAR-CHAIN"]["state"], "open")
        self.assertEqual(state["GOAL-MULTIVARIATE-TWO-MONOMIAL-SFC"]["state"], "open")
        # Removing the new comparison restores the earlier sufficient routes.
        state = self.graph.evaluate({proof: "open"}, distinct_blockers=True)
        for key in (goal, residual):
            self.assertEqual(state[key]["state"], "open")
        for premise in (residual, "GOAL-FACTORIAL-SFC-TWO-VARIABLES",
                        "GOAL-SFC-POLYNOMIAL-MONOMIAL-LINEAR-WINDOWS"):
            state = self.graph.evaluate({proof: "open", premise: "proved"}, distinct_blockers=True)
            self.assertEqual(state[goal]["assumptions"], [premise])
            self.assertEqual(state["GAP-FACTORIAL-LINKED-BETA-REGULAR-CHAIN"]["state"], "open")
        state = self.graph.evaluate({
            residual: "proved",
            "FACTORIAL-MULTIVARIATE-TERMINAL-FOURTEEN-COMPLETE": "open",
        }, distinct_blockers=True)
        self.assertEqual(state[previous]["state"], "proved")
        for key in (current, proof, goal):
            self.assertEqual(state[key]["state"], "open", key)

    def test_one_total_length_only_transfers_a_supplied_limit(self):
        test = "ARITH-HEIMRATH-ONE-TOTAL-LENGTH-CRITERION"
        process = "GOAL-HEIMRATH-QUADRATIC-POISSON-PROCESS"
        prime = "GAP-HEIMRATH-HALF-LENGTH-FIXED-PRIMES"
        singleton = "GAP-HEIMRATH-HALF-LENGTH-SINGLETON-IDENTITY"
        void = "GAP-HEIMRATH-HALF-LENGTH-VOIDS"
        group = self.graph.components["HEIMRATH-POISSON-PROCESS-GAP-VOID-EQUIVALENCES"]
        state = self.graph.evaluate(distinct_blockers=True)
        self.assertEqual(state[test]["state"], "proved")
        for key in group:
            self.assertEqual(state[key]["state"], "open", key)
        for premise in (prime, void):
            state = self.graph.evaluate({premise: "proved"}, distinct_blockers=True)
            for key in group:
                if key != premise:
                    self.assertEqual(state[key]["assumptions"], [premise], key)
            for key in ("GAP-HEIMRATH-U-ALL-ORDERS", "HYP-ERDOS675-PRESCRIBED-NORM-TUPLES"):
                self.assertEqual(state[key]["state"], "open", key)
        state = self.graph.evaluate({prime: "proved", test: "open"}, distinct_blockers=True)
        self.assertEqual(state[singleton]["assumptions"], [prime])
        self.assertEqual(state[process]["state"], "open")
        state = self.graph.evaluate({prime: "proved", "ARITH-HEIMRATH-FIXED-PRIME-COMPARISON": "open"},
                                    distinct_blockers=True)
        self.assertEqual(state[singleton]["state"], "open")
        self.assertEqual(state[process]["state"], "open")

    def test_factorial_specializations_respect_support_and_simple_root_scope(self):
        simple = "GAP-ALL-EXPONENTS-SQUAREFREE"
        shifted = "GAP-ORDINARY-BINOMIAL-ALL-ORDER-SQUAREFREENESS"
        three = "GOAL-FACTORIAL-SFC-THREE-VARIABLES"
        two = "GOAL-FACTORIAL-SFC-TWO-VARIABLES"
        triangle = "GAP-SFC-D1-TRIANGLE-NONPRIME-POWER-WINDOWS"
        axes = "GAP-FACTORIAL-BILINEAR-DOUBLED-PRIME-FOURTH-ROOT-AXIS"
        binary = ("GAP-SFC-ARBITRARY-UNIVARIATE-TRINOMIALS",
                  "GAP-SFC-HOMOGENEOUS-TRINOMIAL-INITIAL-AXIS",
                  "GAP-FACTORIAL-BINARY-THREE-ADIC-WILD-CANCELED-ROW")
        state = self.graph.evaluate(distinct_blockers=True)
        self.assertEqual(state[simple]["state"], "proved")
        for key in (*binary, shifted, triangle, axes):
            self.assertEqual(state[key]["state"], "open", key)
        state = self.graph.evaluate({three: "proved"}, distinct_blockers=True)
        for key in (*binary, triangle, axes):
            self.assertEqual(state[key]["assumptions"], [three], key)
        state = self.graph.evaluate({
            two: "proved",
            "FACT-ALL-UNIVARIATE-TWO-TERM-SFC-THM-ALL": "open",
            "FACTORIAL-ZERO-CONSTANT-BINARY-QUADRATIC-CHEBYSHEV-SQUAREFREE-TRANSFER": "open",
        }, distinct_blockers=True)
        for key in binary:
            self.assertEqual(state[key]["assumptions"], [two], key)
        for key in (simple, shifted, triangle, axes,
                    "GAP-SFC-HOMOGENEOUS-TRINOMIAL-REMAINDER-SIGN",
                    "GAP-SFC-HOMOGENEOUS-TRINOMIAL-SHIFTED-AXIS-TERMINAL"):
            self.assertEqual(state[key]["state"], "open", key)

    def test_weierstrass_specialization_keeps_the_curve_construction_open(self):
        main = "ARITH-WEIERSTRASS-"
        marks = main + "FIXED-LOCAL-INDEPENDENT-VIRTUAL-CUBICS"
        pairs = main + "MIRROR-RANK-PAIR-COUNT"
        small = main + "SMALL-FACTORS-MIRROR-RANK-PAIR-COUNT"
        genus_two = main + "SEXTIC-BOTH-RANK-TWO"
        hg11 = main + "HG11-BOTH-RANK-TWO"
        g = "GAP-ARITH-GENUS-THREE-"
        weak = g + "THIRD-NORM-INDEPENDENT-ONLY"
        full = g + "THIRD-NORM-FOUR-EQUATION-RATIONAL-POINT"
        exact = g + "SIMPLE-EXACT-THREE-TORSION"
        bare = g + "RATIONAL-BRANCH-THREE-INDEPENDENT"
        split = g + "REDUCIBLE-SEPTIC-THREE-INDEPENDENT"
        virtual = g + "WEIERSTRASS-THREE-VIRTUAL-DIRECTIONS"
        count = "GAP-ARITH-MIRROR-PAIRS-BOTH-THREE-QUARTER-EXPONENT"
        stronger = count + "-WITHOUT-LOG-LOSS"
        state = self.graph.evaluate(distinct_blockers=True)
        for key in (marks, pairs, small, genus_two, hg11):
            self.assertEqual(state[key]["state"], "proved", key)
        for key in (weak, full, bare, split, virtual, exact, count, stronger):
            self.assertEqual(state[key]["state"], "open", key)
        for premise in (weak, full, split):
            state = self.graph.evaluate({premise: "proved"}, distinct_blockers=True)
            for key in (bare, virtual, count):
                self.assertEqual(state[key]["assumptions"], [premise], key)
            for key, needed in ((exact, full), (stronger, split)):
                if needed == premise:
                    self.assertEqual(state[key]["assumptions"], [premise], key)
                else:
                    self.assertEqual(state[key]["state"], "open", key)
            self.assertEqual(state[g + "INFINITE-MAXIMAL-THREE-TORSION-FAMILY"]["state"], "open")
        state = self.graph.evaluate({
            split: "proved",
            "EXT-ARITH-STEWART-TOP-SQUAREFREE-BINARY-FORM-DISTINCT-VALUES": "open",
        }, distinct_blockers=True)
        self.assertEqual(state[count]["assumptions"], [split])
        self.assertEqual(state[hg11]["state"], "proved")
        for key in (stronger, small, genus_two):
            self.assertEqual(state[key]["state"], "open", key)
        state = self.graph.evaluate({
            bare: "proved", "EXT-UNRAMIFIED-ARTIN-CLASS-GROUP-QUOTIENT": "open",
        }, distinct_blockers=True)
        self.assertEqual(state[virtual]["assumptions"], [bare])
        self.assertEqual(state[count]["state"], "open")

    def test_uniform_gap_two_remainder_and_independent_gap_six_method(self):
        uniform = "FACTORIAL-GAP-TWO-UNIFORM-COMPLETE-PERIOD-REMAINDER"
        limits = ("FACT-GAP-TWO-UNIFORM-ROBIN-RATIO", "FACT-GAP-TWO-UNIFORM-ZERO-BAND")
        budgets = (
            "GAP-FACTORIAL-GAP-TWO-EXPLICIT-COMPLETE-PERIOD-REMAINDER",
            "GAP-FACTORIAL-GAP-TWO-QUANTITATIVE-COMPLETE-PERIOD-CONNECTORS",
        )
        earlier = "FACT-GAP-TWO-EFFECTIVE-PIECEWISE-ROBIN-ZERO-BAND"
        adjacent = "FACT-GAP-TWO-EFFECTIVE-ADJACENT-ORDER-NONCOLLISION"
        spectral = "GAP-SIX-ACTUAL-SPECTRAL-CRITICAL-EXCLUSION"
        residual = "GAP-ORDINARY-DEGREE-SEVEN-RESIDUAL-TESTS"
        state = self.graph.evaluate(distinct_blockers=True)
        for key in (uniform, *limits, *budgets, earlier, adjacent, residual):
            self.assertEqual(state[key]["state"], "proved", key)
        self.assertEqual(state[spectral]["state"], "open")
        self.assertTrue(any(spectral in self.graph.rules[key]["premises"]
                            for key in self.graph.incoming[residual]))
        for source in (uniform, "FACT-GAP-TWO-EFFECTIVE-TRUE-AMPLITUDE-ON-POINT41"):
            state = self.graph.evaluate({source: "open"}, distinct_blockers=True)
            for key in (uniform, *limits, *budgets):
                self.assertEqual(state[key]["state"], "open", key)
            if source == uniform:
                for key in (earlier, adjacent):
                    self.assertEqual(state[key]["state"], "proved", key)
        state = self.graph.evaluate({earlier: "open"}, distinct_blockers=True)
        self.assertEqual(state[adjacent]["state"], "proved")
        state = self.graph.evaluate({"FACTORIAL-GAP-TWO-AIRY-ROBIN-ZERO-FLOW": "open"},
                                    distinct_blockers=True)
        self.assertEqual(state[limits[1]]["state"], "open")
        for key in (*budgets, limits[0]):
            self.assertEqual(state[key]["state"], "proved", key)

    def test_pointwise_torsion_transfers_and_moving_profile_hypotheses(self):
        fifth = "ARITH-QUADRATIC-FIFTH-TORSION-NEAR-LINEAR-FOURTH-MOMENT"
        selmer = "ARITH-X011-NEGATIVE-TWIST-SUBPOWER-FIVE-SELMER"
        moments = "ARITH-X011-NEGATIVE-TWIST-NEAR-LINEAR-FIVE-SELMER-MOMENTS"
        conductor = "ARITH-ELLIPTIC-CONDUCTOR-POINTWISE-BRUMER-SILVERMAN"
        profile = "CM-RM-SPLIT-SQRT-PROFILE-POWER-GRH"
        alternative = "EXT-CM-TORSION-FIELD-ENTIRE-ZETA-STATEMENT"
        state = self.graph.evaluate()
        for key in (fifth, selmer, moments, conductor, profile):
            self.assertEqual(state[key]["state"], "proved", key)
            self.assertFalse(self.graph.nodes[key]["formal_verification"], key)
        for key in ("GAP-ARITH-ABC-FIFTH-PRIME-OCCUPANCY-SAVING",
                    "GAP-CM-THREE-BALANCED-PAIR-DENSITY",
                    "GAP-ARITH-SQUAREFULL-TWO-FACTOR-TAIL"):
            self.assertEqual(state[key]["state"], "open", key)
        self.assertEqual(state[alternative]["state"], "conditional")
        self.assertCountEqual([route["assumptions"] for route in state[profile]["routes"]],
                              [[], state[alternative]["assumptions"]])

        state = self.graph.evaluate({"EXT-ARITH-ALPOGE-CLASS-GROUP-TORSION": "open"})
        for key in (fifth, selmer, moments, conductor):
            self.assertEqual(state[key]["state"], "open", key)
        for key in ("ARITH-X011-NEGATIVE-TWIST-FULL-FIVE-SELMER-MOMENTS",
                    "ARITH-ELLIPTIC-CONDUCTOR-2GAMMA-MOMENT",
                    "ARITH-ELLIPTIC-CONDUCTOR-4GAMMA-MOMENT"):
            self.assertEqual(state[key]["state"], "proved", key)

        state = self.graph.evaluate({"EXT-PTBW-BRUMER-SILVERMAN-POINTWISE": "open",
                                     "EXT-CM-OAI-DEDEKIND-ERH": "open"})
        self.assertEqual(state[conductor]["state"], "open")
        self.assertEqual(state[moments]["state"], "proved")
        self.assertEqual(state[profile]["state"], "conditional")
        self.assertEqual(state[profile]["assumptions"], state[alternative]["assumptions"])

        state = self.graph.evaluate({"EXT-FREY-1988-NEGATIVE-FIVE-SELMER-COMPARISON": "open",
                                     "EXT-CM-MALIK-PRABHU-FRACTIONAL-CHEBOTAREV-GRH": "open"})
        for key in (selmer, moments, profile):
            self.assertEqual(state[key]["state"], "open", key)
        for key in (fifth, conductor):
            self.assertEqual(state[key]["state"], "proved", key)

    def test_degree_ten_fifth_class_is_arithmetic_and_preserves_four_tower_cuts(self):
        main = "ARITH-LYW-DEGREE-TEN-"
        ly2 = main + "FOUR-VIRTUAL-MIRROR-DIRECTIONS"
        ly9 = main + "FIVE-VIRTUAL-REAL-FOUR-MIRROR-FIVE"
        ly10 = main + "TENTH-EXPONENT-PAIR-COUNT"
        ly11 = main + "TENTH-EXPONENT-FOUR-CUT-TOWERS"
        ly12 = main + "FIFTH-CLASS-DENOMINATOR-BOUND"
        gap = "GAP-ARITH-LYW-DEGREE-TEN-REAL-CLASS-RANK-FOUR"
        box = "ARITH-LYW-VARIABLE-CUBE-SPECIALIZATION"
        count = "ARITH-LYW-VARIABLE-CUBE-PAIR-COUNT"
        asymptotic = "ARITH-LYW-CUBE-BOX-ASYMPTOTIC"
        variable = "GAP-ARITH-LYW-VARIABLE-CUBE-DENOMINATORS"
        uniformity = "EXT-LYW-UNIFORM-GENUS-FOUR-TWISTS"
        surface = "EXT-LYW-COLLISION-SURFACE-NONDENSITY"
        radical = "EXT-ARITH-LEAN-JOINT-RADICAL"
        locus = "ARITH-BINARY-FORM-SQUAREFULL-COLLISION-LOCUS"
        multiplicity = "ARITH-FIXED-BINARY-FORM-UNIFORM-POWER-CLASSES"
        upper = "ARITH-LYW-FIFTH-CLASS-UNRESTRICTED-HEIGHT-BOUND"
        octic = "ARITH-MARKED-OCTIC-UNIFORM-TWIST-COUNTS"
        conductors = "ARITH-MARKED-OCTIC-LOG-FREE-CONDUCTOR-COUNT"
        ly_towers = "ARITH-LYW-ORIGINAL-SLICES-LOG-FREE-TOWERS"
        mo_towers = "ARITH-MARKED-OCTIC-LOG-FREE-SPLIT-TOWERS"
        state = self.graph.evaluate(distinct_blockers=True)
        for key in (ly9, ly10, ly11, ly12, box, gap, count, asymptotic, variable,
                    locus, multiplicity, upper, octic, conductors, ly_towers, mo_towers):
            self.assertEqual(state[key]["state"], "proved", key)
        for key in (gap + "-FIFTH-EXPONENT",
                    "GAP-ARITH-LYW-DEGREE-THIRTY-REAL-CLASS-RANK-FIVE",
                    "GAP-ARITH-MARKED-OCTIC-REAL-AND-MIRROR-CLASS-RANK-FOUR"):
            self.assertEqual(state[key]["state"], "open", key)
        state = self.graph.evaluate({radical: "open"}, distinct_blockers=True)
        for key in (locus, multiplicity):
            self.assertEqual(state[key]["state"], "open", key)
        # Uniformity and projective non-density are independent of the joint radical theorem.
        for key in (upper, count, asymptotic, variable, octic, conductors, mo_towers, ly_towers):
            self.assertEqual(state[key]["state"], "proved", key)
        bounded = "EXT-ARITH-UNIFORM-MORDELL-BOUNDED-DEGREE"
        bl = "EXT-ARITH-PROJECT05-PROJECTIVE-NONDENSITY"
        state = self.graph.evaluate({radical: "open", bl: "open"})
        self.assertEqual(state[asymptotic]["state"], "open")
        self.assertEqual(state[count]["state"], "proved")
        state = self.graph.evaluate({radical: "open", bounded: "open"})
        self.assertEqual(state[asymptotic]["state"], "proved")
        self.assertEqual(state[count]["state"], "proved")
        for key in (uniformity, octic, conductors, mo_towers, ly_towers):
            self.assertEqual(state[key]["state"], "open", key)
        for source in (ly2, "EXT-CHEBOTAREV-NATURAL-FROBENIUS-DENSITY"):
            state = self.graph.evaluate({source: "open"}, distinct_blockers=True)
            self.assertEqual(state[ly9]["state"], "open" if source == ly2 else "proved")
            for key in (ly10, ly11):
                self.assertEqual(state[key]["state"], "open", key)
            # Without Chebotarev, infinitude can still use the joint radical route.
            for key in (variable, gap):
                self.assertEqual(state[key]["state"], "open" if source == ly2 else "proved")
            self.assertEqual(state[ly12]["state"], "proved")
        state = self.graph.evaluate({
            "ARITH-IMAGINARY-QUADRATIC-ABELIANIZATION-PRESERVING-TOWER-CUTS": "open",
        }, distinct_blockers=True)
        for key in (ly11, box, variable, ly_towers, mo_towers):
            self.assertEqual(state[key]["state"], "open", key)
        self.assertEqual(state[gap]["state"], "proved")
        hypotheses = {uniformity: "open", surface: "open", "EXT-ARITH-UNIFORM-MORDELL-Q": "open"}
        state = self.graph.evaluate(hypotheses)
        for key in (count, asymptotic, variable, octic, ly_towers, mo_towers):
            self.assertEqual(state[key]["state"], "proved", key)
        # The surface argument only needs the locus, even without interpolation.
        state = self.graph.evaluate({**hypotheses, multiplicity: "open"})
        for key in (count, asymptotic, variable):
            self.assertEqual(state[key]["state"], "proved", key)
        self.assertEqual(state[octic]["state"], "open")
        state = self.graph.evaluate({**hypotheses, locus: "open"})
        for key in (count, asymptotic, variable, octic, conductors, ly_towers, mo_towers):
            self.assertEqual(state[key]["state"], "open", key)
        for key in (ly10, ly11, box, gap, upper):
            self.assertEqual(state[key]["state"], "proved", key)

    def test_dihedral_lower_bounds_use_split_rays_independently_of_torsion(self):
        odd = "ARITH-GENERALIZED-DIHEDRAL-ALL-ODD-KERNELS-"
        twisted = "ARITH-TWISTED-DIHEDRAL-ALL-ODD-PRIMES-"
        exact = "ARITH-TWISTED-DIHEDRAL-CUBIC-COMPOSITA-ORDER"
        upper = (odd + "UPPER", twisted + "UPPER")
        lower = (odd + "LOWER", twisted + "LOWER")
        state = self.graph.evaluate()
        for key in (*upper, *lower, exact):
            self.assertEqual(state[key]["state"], "proved", key)
            self.assertFalse(self.graph.nodes[key]["formal_verification"], key)
        for source, blocked, surviving in (
            ("ARITH-BOUNDED-DEGREE-SUBPOWER-CLASS-TORSION", upper, (*lower, exact)),
            ("ARITH-SPLIT-RAY-ODD-ABELIAN-INVERSION-QUOTIENT", (*lower, exact), upper),
            ("EXT-PAGANO-QUADRATIC-THREE-TORSION-LINEAR-SECOND-MOMENT",
             (exact,), (*upper, *lower)),
        ):
            state = self.graph.evaluate({source: "open"})
            for key in blocked:
                self.assertEqual(state[key]["state"], "open", key)
            for key in surviving:
                self.assertEqual(state[key]["state"], "proved", key)

    def test_smooth_cubics_and_euclidean_boundary_have_distinct_routes(self):
        cubic = "ARITH-UNIFORM-SMOOTH-PLANE-CUBIC-POINTS"
        two = "ARITH-UNIFORM-SMOOTH-BIDEGREE-TWO-POINTS"
        lift = "GAP-ERDOS-364-POINTWISE-ELLIPTIC-LIFT"
        fixed = "ARITH-ABC-FIXED-ABELIAN-POINTS-BOUNDED-DEGREE"
        mixed = "ARITH-ABC-EUCLIDEAN-236-DEFECT-COUNT"
        boundary = "ARITH-ABC-EUCLIDEAN-ALL-SIGNATURES-DEFECT-COUNT"
        both = "ARITH-ABC-NONSPHERICAL-VARIABLE-ORDERS-DEFECT-COUNT"
        strict = "ARITH-ABC-HYPERBOLIC-FULL-ORDERS-LINEAR-COUNT"
        averaged = "ERDOS-364-AVERAGED-DEGREE-TEN-PAIR-COUNT"
        all_new = (cubic, two, lift, fixed, mixed, boundary, both)
        state = self.graph.evaluate()
        for key in (*all_new, strict):
            self.assertEqual(state[key]["state"], "proved", key)
        # The averaged estimate still depends on the separate lattice-tail input.
        self.assertEqual(state[averaged]["state"], "open")
        for source, blocked, surviving in (
            ("ARITH-BOUNDED-DEGREE-SUBPOWER-CLASS-TORSION", all_new, (strict,)),
            ("EXT-ARITH-TRAN-PLANE-CUBIC-DESCENT", (cubic, two, lift),
             (fixed, mixed, boundary, both)),
            (fixed, (fixed,), (cubic, lift, mixed, boundary, both)),
            (strict, (both,), (cubic, lift, mixed, boundary)),
        ):
            state = self.graph.evaluate({source: "open"})
            for key in blocked:
                self.assertEqual(state[key]["state"], "open", key)
            for key in surviving:
                self.assertEqual(state[key]["state"], "proved", key)

    def test_outside_kernel_closes_joint_boxes_by_two_routes(self):
        pell = "ARITH-ERDOS365-ONE-DIVISOR-PELL-COUNT"
        loss = "ARITH-ABC-RADICAL-LOG-LOSS"
        targets = ("ARITH-ERDOS365-DISTANCE-TWO-SAYIM-G",
                   "GAP-ERDOS-364-COUPLED-COLLISIONS",
                   "GAP-ERDOS-364-JOINT-SURFACE-POINT-COUNT")
        for missing in ((), (pell,), (loss,), (pell, loss)):
            state = self.graph.evaluate({key: "open" for key in missing})
            for key in targets:
                self.assertEqual(state[key]["state"],
                                 "open" if len(missing) == 2 else "proved", key)
            for key in ("GAP-ERDOS-364-FIXED-QUADRATIC-COLLISION-TRANSFER",
                        "GAP-ARITH-ERDOS365-DISTANCE-TWO-RATE",
                        "GAP-ARITH-ERDOS365-PELL-RATE-CONVERGENCE",
                        "GAP-ARITH-ERDOS365-POLYLOGARITHMIC-COUNT"):
                self.assertEqual(state[key]["state"], "open", key)

    def test_large_simple_primes_do_not_follow_from_ordinary_blocks(self):
        triple = "EXT-ARITH-ERDOS137-PHAM-RESTRICTED-TRIPLES"
        weighted = "EXT-ARITH-ERDOS137-AN-WEIGHTED-TRIPLE"
        rational = "EXT-ARITH-ERDOS137-RATIONAL-SPECTRAL-COMPARISON"
        paper = "EXT-ARITH-ERDOS137-AN-PAPER"
        lean = "EXT-ARITH-ERDOS137-AN-LEAN"
        finite = "ARITH-ERDOS137-BINOMIAL-THROUGH-10E19"
        high = "ARITH-ERDOS137-LARGE-PRIMES-ABOVE-TOWER"
        short = "ARITH-ERDOS137-LARGE-PRIMES-THROUGH-TEN"
        middle = "ARITH-ERDOS137-LARGE-PRIMES-ELEVEN-TWELVE"
        long = "ARITH-ERDOS137-LARGE-PRIMES-FROM-THIRTEEN"
        strict = "ARITH-ERDOS137-STRICT-ERDOS-SELFRIDGE"
        ordinary = "ARITH-ERDOS137-ALL-WIDTH-EXCLUSION"
        width = "ARITH-ERDOS137-WIDTH-THREE-EXCLUSION"
        state = self.graph.evaluate({paper: "open", lean: "open"})
        for key in (strict, ordinary):
            self.assertEqual(state[key]["state"], "conditional")
            self.assertEqual({s.split()[0] for s in state[key]["assumptions"]},
                             {"(W)", "(R)"})
        for key in (finite, high):
            self.assertEqual(state[key]["state"], "proved", key)
        for key in ("GAP-ARITH-ERDOS137-STRICT-ERDOS-SELFRIDGE",
                    "GAP-ARITH-ERDOS137-POWERFUL-PRODUCT-EXISTENCE",
                    "GAP-ARITH-ERDOS137-WIDTH-THREE-EXISTENCE"):
            self.assertEqual(state[key]["state"], "open", key)
        state = self.graph.evaluate({weighted: "open", paper: "open"})
        for key in (middle, strict):
            self.assertEqual(state[key]["state"], "open", key)
        for key in (ordinary, short, long):
            self.assertEqual(state[key]["state"], "conditional", key)
        self.assertIn("JSP-000141", " ".join(state[ordinary]["assumptions"]))
        state = self.graph.evaluate({rational: "open", paper: "open", lean: "open"})
        for key in (short, middle, width):
            self.assertEqual(state[key]["state"], "conditional", key)
        for key in (long, strict, ordinary):
            self.assertEqual(state[key]["state"], "open", key)
        state = self.graph.evaluate({triple: "open", weighted: "open", lean: "open"})
        self.assertEqual(state[ordinary]["state"], "conditional")
        for key in (short, middle, strict):
            self.assertEqual(state[key]["state"], "open", key)
        self.assertEqual(state[high]["state"], "proved")
        self.assertEqual(state[finite]["state"], "proved")

    def test_factorial_shifts_and_power_orders_have_separate_inputs(self):
        four = "ARITH-ERDOS936-FOUR-FINITE"
        cutoff = "ARITH-ERDOS936-FOUR-CUTOFFS"
        powers = "ARITH-ERDOS977-POWERS-BOTH-SIGNS"
        shifts = "ARITH-ERDOS977-FACTORIAL-SHIFTS"
        both = "ARITH-ERDOS977-SIMPLE-PRIME-LIMITS"
        height = "ARITH-ERDOS366-ABC-HEIGHT-ALPOGE"
        state = self.graph.evaluate()
        for key in (height, cutoff, four, powers, shifts, both,
                    "ARITH-ERDOS366-LARGE-PRIME-ORDERS"):
            self.assertEqual(state[key]["state"], "proved", key)
            self.assertFalse(state[key]["assumptions"], key)
        self.assertEqual(state["GAP-ARITH-ERDOS977-PRIMITIVE-SIMPLE-QUADRATIC"]["state"], "open")
        self.assertEqual(state["GAP-ARITH-ERDOS366-POWERFUL-BEFORE-CUBEFULL"]["state"], "open")
        dependencies = {
            "EXT-ARITH-ALPOGE-ABC-RATIONALS-STATEMENT": {height, cutoff, four, shifts, both},
            "EXT-ABC-MONTGOMERY-VAUGHAN-SHORT-PROGRESSION-BRUN-TITCHMARSH": {powers, both},
            "EXT-ARITH-DUSART-PRIME-COUNT-LARGE": {shifts, both},
        }
        for source, lost in dependencies.items():
            state = self.graph.evaluate({source: "open"})
            for key in (height, cutoff, four, powers, shifts, both):
                self.assertEqual(state[key]["state"], "open" if key in lost else "proved",
                                 (source, key))
            self.assertEqual(state["ARITH-ERDOS366-ABC-HEIGHT"]["state"], "proved")

    def test_nam_bounds_and_finite_repair_have_distinct_scopes(self):
        nam = "EXT-ARITH-ERDOS366-NAM-BOUNDS"
        finite = "SRC-ARITH-ERDOS366-REPAIR-TEST"
        signs = "SRC-ARITH-ERDOS936-BINARY-TEST"
        binary = "ARITH-ERDOS936-POWER-OF-TWO-NEIGHBORS"
        for missing in (None, nam, finite, signs):
            state = self.graph.evaluate({missing: "open"} if missing else {})
            for key in ("ARITH-ERDOS366-NAM-HEIGHT", "ARITH-ERDOS137-WIDTH-THREE-NAM-HEIGHT",
                        "ARITH-ERDOS364-THREE-FIELD-EXCLUSION"):
                self.assertEqual(state[key]["state"], "open" if missing == nam else "proved", key)
            # The older conditional binary route also excludes a power-of-two center.
            self.assertEqual(state["GAP-ARITH-ERDOS364-POWER-OF-TWO-CENTER"]["state"],
                             "conditional" if missing == nam else "proved")
            for key in ("ARITH-ERDOS366-HIGHER-POWER-EXCLUSION", "ARITH-ERDOS137-PELL-INDICES",
                        "ARITH-ERDOS364-FUNDAMENTAL-ONLY", "ARITH-ERDOS364-SWEEP-DICHOTOMY"):
                self.assertEqual(state[key]["state"], "open" if missing in (nam, finite) else "proved", key)
            self.assertEqual(state[binary]["state"], "conditional" if missing in (nam, signs) else "proved")
            self.assertEqual(state["ARITH-ERDOS364-CERTIFIED-CONTINUATIONS"]["state"], "proved")
            for key in ("GAP-ARITH-ERDOS364-POWERFUL-TRIPLE-EXISTENCE",
                        "GAP-ARITH-ERDOS137-WIDTH-THREE-EXISTENCE", "GAP-ARITH-ERDOS366-SQUARE-SUCCESSOR",
                        "GAP-ARITH-ERDOS366-POWERFUL-BEFORE-CUBEFULL"):
                self.assertEqual(state[key]["state"], "open", key)
            for key in ("ARITH-ERDOS364-FOUR-CONTINUATION-COUNTS",
                        "ARITH-ERDOS364-PERFECT-POWER-CENTER-EXCLUSION"):
                self.assertEqual(state[key]["state"], "conditional", key)

    def test_order_growth_distinguishes_height_thresholds_and_weighted_counts(self):
        full = "EXT-ARITH-ERDOS364-EVEN-WEIGHT-TRIPLE"
        weighted = "EXT-ARITH-ERDOS137-AN-WEIGHTED-TRIPLE"
        four = "ARITH-ERDOS364-FOUR-CONTINUATION-COUNTS"
        power = "ARITH-ERDOS364-BASE-TWO-CONTINUATION-COUNT"
        rational = "EXT-ARITH-ALPOGE-ABC-RATIONALS-STATEMENT"
        for missing in ((), (rational,), (full,), (weighted,), (full, weighted)):
            state = self.graph.evaluate({key: "open" for key in missing})
            for key in ("ARITH-ERDOS364-EFFECTIVE-INDEX-GROWTH",
                        "ARITH-ERDOS977-TYPICAL-DIVISOR-ORDERS",
                        "ARITH-ERDOS364-TYPICAL-DIVISOR-GROWTH"):
                self.assertEqual(state[key]["state"], "open" if rational in missing else "proved", key)
            self.assertEqual(state[power]["state"], "open" if full in missing else "conditional")
            self.assertEqual(state[four]["state"], "open" if len(missing) == 2 else "conditional")
            self.assertEqual(state["ARITH-ERDOS364-CERTIFIED-CONTINUATIONS"]["state"], "proved")
            self.assertEqual(state["GAP-ARITH-ERDOS364-POWER-OF-TWO-CENTER"]["state"], "proved")

    def test_full_order_mass_separates_field_inputs_and_rational_cofactor(self):
        quantitative = "ARITH-ERDOS977-FULL-ORDER-QUANTITATIVE"
        mass = "ARITH-ERDOS977-FULL-ORDER-SIMPLE-MASS"
        full = "ARITH-ERDOS977-FULL-ORDER-LARGE-PRIMES"
        growth = "ARITH-ERDOS364-FORCED-ORDER-GROWTH"
        trace = "ARITH-ERDOS365-TRACE-PRIME-BY-INDEX"
        project = "EXT-ARITH-ALPOGE-ABC-FIELDS-STATEMENT"
        triples = "EXT-ARITH-OPENAI-VARYING-FIELD-ABC-TRIPLES"
        for missing in ((), (project,), (triples,), (project, triples)):
            state = self.graph.evaluate({key: "open" for key in missing})
            self.assertEqual(state[quantitative]["state"], "open" if project in missing else "proved")
            for key in (mass, full, growth, trace):
                self.assertEqual(state[key]["state"], "open" if len(missing) == 2 else "proved", key)
            for key in ("ARITH-ERDOS977-COMMON-COFACTOR", "ARITH-ERDOS977-POWERS-BOTH-SIGNS",
                        "ARITH-ERDOS365-QUANTITATIVE-PAIR-COUNT"):
                self.assertEqual(state[key]["state"], "proved", key)
            self.assertEqual(state["GAP-ARITH-ERDOS364-POWER-OF-TWO-CENTER"]["state"], "proved")
            for key in ("GAP-ARITH-ERDOS977-PRIMITIVE-SIMPLE-QUADRATIC",
                        "GAP-ARITH-ERDOS365-POLYLOGARITHMIC-COUNT"):
                self.assertEqual(state[key]["state"], "open", key)

    def test_unit_gap_cutoffs_and_noncube_bands_are_separate(self):
        fourth = "ARITH-ERDOS366-FOURTH-FULL-THROUGH-68"
        cubes = "ARITH-ERDOS366-CUBES-THROUGH-88"
        six = "ARITH-ERDOS366-SIX-FULL-EXCLUSION"
        all_fourth = "ARITH-ERDOS366-FOURTH-FULL-EXCLUSION"
        full = "ARITH-ERDOS366-UNIT-GAP-CLASSIFICATION"
        powers = "ARITH-ERDOS936-POWER-OF-TWO-NEIGHBORS"
        trace = "ARITH-ERDOS365-SIMPLE-PELL-TRACE"
        relative = "EXT-ARITH-ERDOS366-PINEDA-RELATIVE"
        rational = "EXT-ARITH-ERDOS366-PINEDA-RATIONAL"
        justin = "EXT-ARITH-ERDOS366-JUSTIN-GAP"
        first = "EXT-ARITH-ERDOS366-NONCUBES-BELOW-81"
        second = "EXT-ARITH-ERDOS366-NONCUBES-81-84"
        state = self.graph.evaluate()
        for key in (fourth, cubes, six, "ARITH-ERDOS365-SIMPLE-PELL-TRACE-FINITE"):
            self.assertEqual(state[key]["state"], "proved", key)
            self.assertFalse(self.graph.nodes[key]["formal_verification"], key)
        for key in ("GAP-ARITH-ERDOS366-POWERFUL-BEFORE-CUBEFULL",
                    "GAP-ARITH-ERDOS366-SIX-FULL-NEIGHBOR-SCAN"):
            self.assertEqual(state[key]["state"], "open", key)
        self.assertEqual({s.split()[0] for s in state[full]["assumptions"]},
                         {"(P48)", "(F81)"})
        isolated = {key: "open" for key in (
            "EXT-ARITH-ERDOS137-PHAM-RESTRICTED-TRIPLES",
            "EXT-ARITH-ERDOS137-AN-WEIGHTED-TRIPLE",
            "EXT-ARITH-ERDOS137-AN-PAPER", "EXT-ARITH-ERDOS137-AN-LEAN",
            "EXT-ERDOS364-PROGRESSION-STEPS", "EXT-ARITH-ERDOS364-JSP300-STEP-ONE",
            "EXT-ERDOS137-PROGRESSION-WEIGHT", "EXT-ERDOS137-PROGRESSION-SIMPLE-PRIMES")}
        # Isolate the older conditional binary route as well.
        isolated["EXT-ARITH-ERDOS366-NAM-BOUNDS"] = "open"
        state = self.graph.evaluate({**isolated, first: "open"})
        self.assertEqual(state[full]["state"], "open")
        for key in (all_fourth, powers, trace, "ARITH-ERDOS366-REMAINING-NONCUBES",
                    "ARITH-ERDOS137-WIDTH-THREE-EXCLUSION",
                    "ARITH-ERDOS364-FAMILY385-EXCLUSION", "ARITH-ERDOS366-EVEN-POWER-EXCLUSION",
                    "ARITH-ERDOS366-PRESCRIBED-NON-WIEFERICH-ORDER"):
            self.assertEqual(state[key]["state"], "conditional", key)
            self.assertEqual([s.split()[0] for s in state[key]["assumptions"]], ["(P48)"], key)
        for missing, tag in ((rational, "(J84)"), (justin, "(P24)")):
            state = self.graph.evaluate({**isolated, relative: "open", missing: "open"})
            for key in (full, all_fourth, trace, powers):
                self.assertEqual({s.split()[0] for s in state[key]["assumptions"]},
                                 {tag, "(F81)", "(F84)"}, key)
        state = self.graph.evaluate({**isolated, relative: "open", second: "open"})
        for key in (full, powers, trace, all_fourth):
            self.assertEqual(state[key]["state"], "open", key)
        state = self.graph.evaluate({"SRC-ARITH-ERDOS366-FOURTH-FULL-TEST": "stale"})
        self.assertNotIn(state[six]["state"], ("proved", "conditional"))
        self.assertEqual(state[full]["state"], "conditional")
        self.assertEqual(state[cubes]["state"], "proved")

    def test_weighted_triples_replace_both_lists_without_closing_open_gaps(self):
        triple = "EXT-ARITH-ERDOS137-PHAM-RESTRICTED-TRIPLES"
        weighted = "EXT-ARITH-ERDOS137-AN-WEIGHTED-TRIPLE"
        rational = "EXT-ARITH-ERDOS137-RATIONAL-SPECTRAL-COMPARISON"
        search = "SRC-ARITH-ERDOS137-WEIGHTED-TRIPLE-SEARCH"
        window = "ARITH-ERDOS137-RESTRICTED-TRIPLE-WINDOW"
        lists = "ARITH-ERDOS137-WEIGHTED-TRIPLE-LISTS"
        short = "ARITH-ERDOS137-LARGE-PRIMES-THROUGH-TEN"
        middle = "ARITH-ERDOS137-LARGE-PRIMES-ELEVEN-TWELVE"
        strict = "ARITH-ERDOS137-STRICT-ERDOS-SELFRIDGE"
        other = {key: "open" for key in (
            "EXT-ARITH-ERDOS366-PINEDA-RELATIVE",
            "EXT-ARITH-ERDOS366-NONCUBES-BELOW-81",
            "EXT-ARITH-ERDOS137-AN-PAPER", "EXT-ARITH-ERDOS137-AN-LEAN",
            "EXT-ERDOS364-PROGRESSION-STEPS", "EXT-ARITH-ERDOS364-JSP300-STEP-ONE")}
        state = self.graph.evaluate({**other, triple: "open", rational: "open"})
        self.assertEqual(state[window]["state"], "proved")
        for key in (lists, short, middle, "ARITH-ERDOS137-WIDTH-THREE-EXCLUSION",
                    "ARITH-ERDOS364-FAMILY385-EXCLUSION",
                    "ARITH-ERDOS364-UNBOUNDED-ORDER-SWEEPS",
                    "ARITH-ERDOS366-SQUARE-SUCCESSOR-EXCLUSION"):
            self.assertEqual(state[key]["state"], "conditional", key)
            self.assertEqual([s.split()[0] for s in state[key]["assumptions"]], ["(W)"], key)
        for key in (strict, "GAP-ARITH-ERDOS137-WIDTH-THREE-EXISTENCE",
                    "GAP-ARITH-ERDOS364-POWERFUL-TRIPLE-EXISTENCE",
                    "GAP-ARITH-ERDOS366-SQUARE-SUCCESSOR",
                    "GAP-ARITH-ERDOS366-POWERFUL-BEFORE-CUBEFULL"):
            self.assertEqual(state[key]["state"], "open", key)
        state = self.graph.evaluate({**other, triple: "open"})
        self.assertEqual({s.split()[0] for s in state[strict]["assumptions"]},
                         {"(W)", "(R)"})
        state = self.graph.evaluate({**other, search: "stale"})
        self.assertEqual({s.split()[0] for s in state[strict]["assumptions"]},
                         {"(T)", "(W)", "(R)"})
        state = self.graph.evaluate({**other, search: "stale", triple: "open"})
        for key in (window, lists, short, middle, strict):
            self.assertNotIn(state[key]["state"], ("proved", "conditional"), key)
        # For even centers the earlier finite bound suffices with (W).
        for key in ("ARITH-ERDOS364-FAMILY385-EXCLUSION",
                    "ARITH-ERDOS364-UNBOUNDED-ORDER-SWEEPS"):
            self.assertEqual(state[key]["state"], "conditional", key)
            self.assertEqual([s.split()[0] for s in state[key]["assumptions"]], ["(W)"], key)
        # The old odd-center estimates can still supply the other parity.
        square = "ARITH-ERDOS366-SQUARE-SUCCESSOR-EXCLUSION"
        self.assertEqual(state[square]["state"], "conditional")
        self.assertGreater(len(state[square]["assumptions"]), 1)
        state = self.graph.evaluate({**other, search: "stale", triple: "open",
                                     "EXT-ERDOS137-PROGRESSION-WEIGHT": "open"})
        self.assertNotIn(state[square]["state"], ("proved", "conditional"))
        self.assertEqual(state["ARITH-ERDOS364-FAMILY385-EXCLUSION"]["state"], "conditional")
        state = self.graph.evaluate({**other, weighted: "open"})
        self.assertEqual(state[window]["state"], "proved")
        self.assertEqual(state[lists]["state"], "open")
        self.assertEqual(state[short]["state"], "conditional")
        self.assertEqual(state[middle]["state"], "open")

    def test_powerful_fixed_gaps_and_step_one_are_separate(self):
        pairs = "EXT-ARITH-MCDANIEL-POWERFUL-DIFFERENCES"
        radical = "EXT-ARITH-LEAN-JOINT-RADICAL"
        alternative = "EXT-ARITH-ERDOS364-SMALL-GAP-ALTERNATIVE"
        cubic = "ARITH-ERDOS364-CUBIC-GAPS"
        upper = "ARITH-ERDOS364-PAIRWISE-COPRIME-SPAN-UPPER"
        span = "ARITH-ERDOS364-FIXED-GAP-SPANS"
        paper = "EXT-ERDOS364-PROGRESSION-STEPS"
        submission = "EXT-ARITH-ERDOS364-JSP300-STEP-ONE"
        even = "ARITH-ERDOS364-FAMILY385-EXCLUSION"
        sweeps = "ARITH-ERDOS364-UNBOUNDED-ORDER-SWEEPS"
        square = "ARITH-ERDOS366-SQUARE-SUCCESSOR-EXCLUSION"
        block_sources = {key: "open" for key in (
            "EXT-ARITH-ERDOS366-PINEDA-RELATIVE",
            "EXT-ARITH-ERDOS366-NONCUBES-BELOW-81",
            "EXT-ARITH-ERDOS137-PHAM-RESTRICTED-TRIPLES",
            "EXT-ARITH-ERDOS137-AN-WEIGHTED-TRIPLE",
            "EXT-ARITH-ERDOS137-AN-PAPER", "EXT-ARITH-ERDOS137-AN-LEAN")}
        state = self.graph.evaluate({**block_sources, paper: "open"})
        for key in (cubic, upper):
            self.assertEqual(state[key]["state"], "proved", key)
        for key in (span, even, sweeps, square):
            self.assertEqual(state[key]["state"], "conditional", key)
        self.assertIn("JSP-000300-Lean", " ".join(state[square]["assumptions"]))
        self.assertEqual(state["GAP-ARITH-ERDOS364-POWER-OF-TWO-CENTER"]["state"], "proved")
        for key in ("GAP-ARITH-ERDOS364-POWERFUL-TRIPLE-EXISTENCE",
                    "GAP-ARITH-ERDOS364-UNIT-GAP-SPAN-EXPONENT"):
            self.assertEqual(state[key]["state"], "open", key)
        state = self.graph.evaluate({**block_sources, paper: "open", submission: "open", alternative: "open"})
        for key in (span, even, sweeps, square):
            self.assertEqual(state[key]["state"], "open", key)
        state = self.graph.evaluate({radical: "open", submission: "open"})
        self.assertEqual(state[span]["state"], "open")
        self.assertEqual(state[sweeps]["state"], "conditional")
        for key in (cubic, upper):
            self.assertEqual(state[key]["state"], "proved", key)
        state = self.graph.evaluate({pairs: "open"})
        for key in (cubic, upper, span):
            self.assertEqual(state[key]["state"], "open", key)

    def test_powerful_progressions_alternative_requires_both_lift_inputs(self):
        lemma = "ARITH-ERDOS937-INTEGRAL-VALUES"
        main = "ARITH-ERDOS937-TWO-TERM"
        quarter = "ARITH-ERDOS937-QUARTER-POWER"
        weighted = "ARITH-ERDOS937-ALL-LENGTHS-WEIGHTED-ERROR"
        maximal = "ARITH-ERDOS937-MAXIMAL-PROGRESSIONS"
        rational = "EXT-ARITH-UNIFORM-MORDELL-Q"
        bounded = "EXT-ARITH-UNIFORM-MORDELL-BOUNDED-DEGREE"
        fields = "EXT-ARITH-FIELDS-UNRAMIFIED-OUTSIDE"
        multiplicity = "EXT-ABC-DISCRIMINANT-MULTIPLICITY-CONJECTURE"
        support = ("ARITH-ELLIPTIC-GOOD-PLACE-SUPPORT-COUNT",
                   "ARITH-FERMAT-QUARTIC-UNIT-SUPPORT-COUNT",
                   "ARITH-ERDOS937-INTEGRAL-VALUES-WITHOUT-POINT-HEIGHT")
        chain = (lemma, quarter, weighted, maximal)
        state = self.graph.evaluate({rational: "open"})
        for key in (*chain, *support, multiplicity):
            self.assertEqual(state[key]["state"], "proved", key)
        self.assertEqual(state["GAP-ARITH-ERDOS937-SHARPEST-LENGTH-CONSTANTS"]["state"], "open")
        state = self.graph.evaluate({fields: "open"})
        for key in chain:
            self.assertEqual(state[key]["state"], "conditional", key)
            self.assertEqual({s.split()[0] for s in state[key]["assumptions"]}, {"(E)"})
        for key in (*support, multiplicity):
            self.assertEqual(state[key]["state"], "open", key)
        for missing in ({bounded: "open"}, {rational: "open", fields: "open"}):
            state = self.graph.evaluate(missing)
            for key in (*chain, *support):
                self.assertEqual(state[key]["state"], "open", key)
            self.assertEqual(state[main]["state"], "proved")
        state = self.graph.evaluate({"EXT-ARITH-LEAN-JOINT-RADICAL": "open"})
        for key in (quarter, weighted, maximal):
            self.assertEqual(state[key]["state"], "open", key)
        for key in (*support, lemma, multiplicity, "ARITH-ABC-ARBITRARY-HYPERBOLIC-GRID-SUPPORT-SUBPOWER"):
            self.assertEqual(state[key]["state"], "proved", key)

    def test_kiselev_family_solves_existence_but_preserves_the_long_and_plane_scopes(self):
        family = "DIX-KISELEV-POLYNOMIAL-WEYL-FAMILY"
        check = "EVIDENCE-DIX-KISELEV-SYMBOLIC-ORE-CALCULATION"
        bounded = "GAP-BOUNDED-FULL-LIFT"
        horizontal = "DIX-GAP-HORIZONTAL-NONINVERTIBLE-RANK2-POINT"
        dc = "GOAL-DC2"
        failure = "GOAL-DC2-FAILURE"
        identity = "DIX-GAP-RANK2-ALL-FINITE-PBW-IDENTITY-INVERSES"
        gauge = "DIX-GAP-RANK2-BOUNDED-GAUGE"
        proper = "DIX-KISELEV-PROPER-SELF-EMBEDDING"
        rescaled = "DIX-RANK-TWO-IDENTITY-WITHOUT-FINITE-INVERSE"
        state = self.graph.evaluate(distinct_blockers=True)
        for key in (family, proper, rescaled, bounded, horizontal, failure):
            self.assertEqual(state[key]["state"], "proved", key)
        for key in (dc, identity):
            self.assertEqual(state[key]["state"], "falsified", key)
        for key in (gauge, "GOAL-JC2", "GOAL-DIX-RANK2-POSITIONAL",
                    "DIX-GAP-EXACT-R-BOUNDED-LONG-LIFT", "DIX-GAP-EXACT-R-INDIVIDUAL-MATES",
                    "DIX-GAP-GENERAL-CARRIER", "GAP-DIXMIER-2"):
            self.assertEqual(state[key]["state"], "open", key)
        no_calculation = self.graph.evaluate({check: "open"}, distinct_blockers=True)
        for key in (family, proper, rescaled, bounded, horizontal, failure):
            self.assertEqual(no_calculation[key]["state"], "open", key)
        direct = self.graph.evaluate({"DIX-QFL2": "open"}, distinct_blockers=True)
        self.assertEqual(direct[failure]["state"], "proved")
        plane = self.graph.evaluate({"GOAL-JC2": "proved"}, distinct_blockers=True)
        self.assertEqual(plane[gauge]["assumptions"], ["GOAL-JC2"])
        self.assertEqual(plane[identity]["state"], "falsified")

    def test_long_image_obstructions_and_rank_one_index_have_separate_inputs(self):
        transfer = "DIX-DC1-EXACT-INDEX-TRANSFER"
        specialization = "DIX-WEYL-INDEX-SPECIALIZATION"
        longitudinal = "DIX-LONG-FILTERED-DIVISION-IMAGE"
        involution = "DIX-LONG-INVOLUTION-INDEX-BOUND"
        quartic = "DIX-KISELEV-UNIFORM-QUARTIC-INDEX"
        components = "DIX-EXACT-R-COMPONENT-INDEX-BOUND"
        first_order = "DIX-AFFINE-MOMENTUM-JC2-EQUIVALENCE"
        state = self.graph.evaluate(distinct_blockers=True)
        for key in (transfer, specialization, longitudinal, involution, quartic,
                    components, first_order, "DIX-LOW-INDEX-COORDINATE-DESCENT"):
            self.assertEqual(state[key]["state"], "proved", key)
        for key in ("GOAL-DC1", "GOAL-JC2", "DIX-GAP-EXACT-R-BOUNDED-LONG-LIFT",
                    "DIX-GAP-GENERAL-CARRIER"):
            self.assertEqual(state[key]["state"], "open", key)
        self.assertEqual(state["GOAL-DC2"]["state"], "falsified")
        self.assertEqual(self.graph.nodes[transfer]["bounds"][0]["value"], 5)
        without_plane = self.graph.evaluate(
            {"JC2-GENERIC-DEGREE-THROUGH-FOUR": "open"}, distinct_blockers=True)
        for key in (transfer, components):
            self.assertEqual(without_plane[key]["state"], "open", key)
        for key in (specialization, quartic, longitudinal, involution):
            self.assertEqual(without_plane[key]["state"], "proved", key)
        without_kiselev = self.graph.evaluate(
            {"EVIDENCE-DIX-KISELEV-FIBRES": "open"}, distinct_blockers=True)
        for key in (quartic, components):
            self.assertEqual(without_kiselev[key]["state"], "open", key)
        for key in (transfer, longitudinal, involution, first_order):
            self.assertEqual(without_kiselev[key]["state"], "proved", key)

    def test_effective_protected_fillings_and_minimal_braids_have_separate_inputs(self):
        evidence = "SRC-MRC-PROTECTED-INTERVAL-REPLAY"
        markings = "MRC-PROTECTED-SIMULTANEOUS-FILLINGS"
        geometry = "MRC-PROTECTED-ALL-PARAMETER-HYPERBOLICITY"
        volume = "MRC-PROTECTED-UNIFORM-VOLUME-LIMIT"
        effective = "MRC-EFFECTIVE-PRIME-GAP-THRESHOLDS"
        all_prime = "MRC-EVERY-PROTECTED-FAMILY-MEMBER-PRIME"
        distinct = "MRC-PROTECTED-PAIRWISE-DISTINCTNESS"
        old = "MRC-UNBOUNDED-PRIME-AUGMENTATION-GAP-FAMILIES"
        baseline = self.graph.evaluate(distinct_blockers=True)
        for key in (markings, geometry, volume, effective, all_prime, distinct, old):
            self.assertEqual(baseline[key]["state"], "proved", key)
        self.assertEqual(baseline["GAP-MRC-PRIME-GAP-TWO-REALIZATION"]["state"], "open")
        for missing in (evidence, "EXT-MRC-FKP-SUBSET-HYPERBOLICITY",
                        "EXT-MRC-DISJOINT-CUSP-TRANSLATIONS"):
            reduced = self.graph.evaluate({missing: "open"}, distinct_blockers=True)
            for key in (geometry, volume, effective, all_prime):
                self.assertEqual(reduced[key]["state"], "open", (missing, key))
            for key in (old, distinct, markings):
                self.assertEqual(reduced[key]["state"], "proved", (missing, key))
        no_writhe = self.graph.evaluate({"EXT-MRC-MINIMAL-BRAID-WRITHE": "open"})
        self.assertEqual(no_writhe[distinct]["state"], "open")
        self.assertEqual(no_writhe[effective]["state"], "proved")

    def test_interleaved_plat_refutes_the_tuple_without_deciding_link_separation(self):
        triple = "GAP-MRC-INTERLEAVED-PLAT-THREE-MERIDIAN-TUPLE"
        strict = "GAP-MRC-LINK-BRIDGE-MERIDIONAL-SEPARATION"
        benchmark = "MRC-INTERLEAVED-PLAT-BRIDGE-BENCHMARK"
        sharp = "MRC-INTERLEAVED-PLAT-SHARP-FOUR"
        periods = "MRC-INTERLEAVED-PLAT-PERIODIC-VARIANTS"
        matrices = "SRC-MRC-INTERLEAVED-PLAT-REFLECTIONS"
        state = self.graph.evaluate(distinct_blockers=True)
        for key in (sharp, periods, benchmark):
            self.assertEqual(state[key]["state"], "proved", key)
        self.assertEqual(state[triple]["state"], "falsified")
        self.assertEqual(state[strict]["state"], "open")
        self.assertEqual(set(self.graph.rules["MRC-INTERLEAVED-TRIPLE-WOULD-SEPARATE"]["premises"]),
                         {triple, benchmark})
        without_matrices = self.graph.evaluate({matrices: "open"})
        for key in (sharp, periods):
            self.assertEqual(without_matrices[key]["state"], "open")
        self.assertEqual(without_matrices[benchmark]["state"], "proved")
        no_distance = self.graph.evaluate({"MRC-MORIAH-PURCELL-HIGHLY-TWISTED-BRIDGE": "open"})
        self.assertEqual(no_distance[benchmark]["state"], "open")
        self.assertEqual(no_distance[sharp]["state"], "proved")
        self.assertEqual(no_distance[periods]["state"], "proved")

    def test_protected_unit_certificate_needs_the_marking_and_prime_conclusion(self):
        target = "GAP-MRC-PRIME-GAP-TWO-REALIZATION"
        unit = "GAP-MRC-PROTECTED-UNIT-IDEAL"
        criterion = "MRC-PROTECTED-QUADRATIC-KCH-TEST"
        progression = "MRC-PROTECTED-KCH-PROGRESSION"
        prime = "MRC-EVERY-PROTECTED-FAMILY-MEMBER-PRIME"
        route = "MRC-PROTECTED-UNIT-IDEAL-TO-PRIME-GAP-TWO"
        baseline = self.graph.evaluate()
        self.assertEqual(baseline[unit]["state"], "open")
        self.assertEqual(baseline[target]["state"], "open")
        for key in (criterion, progression):
            self.assertEqual(baseline[key]["state"], "proved", key)
        self.assertEqual(set(self.graph.rules[route]["premises"]), {unit, criterion, prime})
        hypothetical = self.graph.evaluate({unit: "proved"})
        self.assertEqual(hypothetical[target]["state"], "conditional")
        self.assertEqual(hypothetical[target]["assumptions"], [unit])
        self.assertTrue(hypothetical[target]["hypothetical"])
        no_marking = self.graph.evaluate({unit: "proved", "MRC-PROTECTED-SIMULTANEOUS-FILLINGS": "open"})
        for key in (target, criterion, progression):
            self.assertEqual(no_marking[key]["state"], "open", key)
        no_interval = self.graph.evaluate({unit: "proved", "SRC-MRC-PROTECTED-INTERVAL-REPLAY": "open"})
        self.assertEqual(no_interval[criterion]["state"], "proved")
        self.assertEqual(no_interval[target]["state"], "open")

    def test_protected_rank_cover_and_genus_consequences_have_distinct_inputs(self):
        mixed = "MRC-PROTECTED-MIXED-GENERATION"
        cyclic = "MRC-PROTECTED-CYCLIC-COVER-UPPER"
        sphere = "MRC-PROTECTED-ALTERNATING-SPHERE-COVER"
        asymmetry = "MRC-PROTECTED-ALL-ASYMMETRIC"
        rank = "MRC-PROTECTED-ORDINARY-RANK"
        genus = "MRC-PROTECTED-GENUS-AND-CONCORDANCE"
        four = "GAP-MRC-PROTECTED-ORDINARY-FOUR"
        witness = "GAP-MRC-PROTECTED-SUBGROUP-BETTI"
        baseline = self.graph.evaluate()
        for key in (mixed, cyclic, sphere, asymmetry, rank, genus):
            self.assertEqual(baseline[key]["state"], "proved", key)
        for key in (four, witness):
            self.assertEqual(baseline[key]["state"], "open", key)
        absent = self.graph.evaluate({"SRC-MRC-PROTECTED-SYMMETRY": "open"})
        for key in (asymmetry, rank):
            self.assertEqual(absent[key]["state"], "open", key)
        for key in (mixed, cyclic, sphere, genus):
            self.assertEqual(absent[key]["state"], "proved", key)
        no_weight = self.graph.evaluate({"SRC-MRC-PROTECTED-VOLTAGE": "open"})
        self.assertEqual(no_weight[sphere]["state"], "open")
        for key in (mixed, cyclic, asymmetry, rank, genus):
            self.assertEqual(no_weight[key]["state"], "proved", key)
        assumed = self.graph.evaluate({witness: "proved"})
        self.assertEqual(assumed[four]["state"], "conditional")
        self.assertEqual(assumed[four]["assumptions"], [witness])

    def test_plane_block_actions_trace_and_affine_profiles_have_separate_inputs(self):
        partners = "JAC-PLANE-DISJOINT-BLOCK-MERIDIANS"
        primitive = "JAC-PLANE-PRIMITIVE-BLOCK-MONODROMY"
        simple = "JAC-PLANE-ALMOST-SIMPLE-NATURAL-ACTION"
        five = "JAC-PLANE-A5-ALL-ACTIONS-EXCLUDED"
        affine = "JAC-PLANE-PRIMITIVE-AFFINE-WIDTH"
        cutoff = "JAC-PLANE-ALTERNATING-AND-AFFINE-CONDITIONAL-DEGREES"
        odd = "HESS-GAP-CUBIC-TRACE-REGULARITY"
        blocks = "GAP-JAC-ODD-INERTIA-ALTERNATING-BLOCK-EXCLUSION"
        even = "GAP-HESS-AUTOMATIC-T2-PERFECTION"
        general = "JAC-PLANE-ALTERNATING-POLYNOMIAL-REALIZATION"
        baseline = self.graph.evaluate()
        for key in (partners, primitive, simple, five, affine,
                    "HESS-HC4-ALMOST-SIMPLE-MONODROMY", "DIX-POSITIONAL-ALMOST-SIMPLE-MONODROMY"):
            self.assertEqual(baseline[key]["state"], "proved", key)
        self.assertEqual(baseline[cutoff]["state"], "conditional")
        self.assertEqual(baseline[cutoff]["assumptions"],
                         baseline["JC2-GENERIC-DEGREE-THROUGH-EIGHT"]["assumptions"])
        for key in (odd, blocks, even, general, "GOAL-JC2"):
            self.assertEqual(baseline[key]["state"], "open", key)
        withdrawn = self.graph.evaluate({"EXT-GURALNICK-PERKINSON-PRIMITIVE-DECOMPOSABLE": "open"})
        for key in (primitive, simple):
            self.assertEqual(withdrawn[key]["state"], "open", key)
        for key in (five, partners, affine):
            self.assertEqual(withdrawn[key]["state"], "proved", key)
        odd_only = self.graph.evaluate({blocks: "proved"})
        self.assertEqual(odd_only[odd]["assumptions"], [blocks])
        self.assertEqual(odd_only["GOAL-JC2"]["state"], "open")
        self.assertEqual(odd_only[general]["state"], "open")
        both = self.graph.evaluate({blocks: "proved", even: "proved"})
        self.assertEqual(both["GOAL-JC2"]["state"], "conditional")
        self.assertEqual(set(both["GOAL-JC2"]["assumptions"]), {blocks, even})
        self.assertEqual(both[general]["state"], "conditional")

    def test_individual_squarefree_box_does_not_decide_the_all_order_question(self):
        support = "FACTORIAL-ORDINARY-SQUAREFREE-EXPLICIT-SUPPORT-BOX"
        prefix = "FACTORIAL-ORDINARY-INDIVIDUAL-SQUAREFREE-THROUGH-EIGHT"
        cutoff = "GAP-ORDINARY-BINOMIAL-EXPLICIT-SQUAREFREE-CUTOFF"
        order = "GAP-ORDINARY-BINOMIAL-EFFECTIVE-ORDER-ONLY"
        decision = "GAP-ORDINARY-BINOMIAL-ALL-ORDER-SQUAREFREENESS"
        positive = "GAP-ORDINARY-BINOMIAL-REPEATED-FACTOR-EXCLUSION"
        witness = "GAP-ORDINARY-BINOMIAL-REPEATED-FACTOR-WITNESS"
        baseline = self.graph.evaluate()
        for key in (support, prefix):
            self.assertEqual(baseline[key]["state"], "proved", key)
        for key in (cutoff, order, decision, positive, witness):
            self.assertEqual(baseline[key]["state"], "open", key)
        no_box = self.graph.evaluate({"SRC-ORDINARY-SQUAREFREE-EIGHT-BOX-REDUCTIONS": "open"})
        self.assertEqual(no_box[prefix]["state"], "open")
        self.assertEqual(no_box[support]["state"], "proved")
        known_order = self.graph.evaluate({order: "proved"})
        self.assertEqual(known_order[cutoff]["assumptions"], [order])
        self.assertEqual(known_order[decision]["state"], "open")
        counterexample = self.graph.evaluate({witness: "proved"})
        self.assertEqual(counterexample[decision]["assumptions"], [witness])
        self.assertEqual(counterexample[cutoff]["state"], "open")
        exclusion = self.graph.evaluate({positive: "proved"})
        for key in (cutoff, order, decision):
            self.assertEqual(exclusion[key]["assumptions"], [positive], key)

    def test_colored_paths_and_split_degrees_have_different_inputs(self):
        prefix = "ARITH-POLYNOMIAL-"
        counts = "GAP-" + prefix + "SINGLE-CYCLE-TAIL-SPLIT-DEGREES"
        factors = "GAP-" + prefix + "FIRST-DEFICIT-DETERMINANT-FACTORS"
        lifts = prefix + "ODD-TAIL-REDUCED-DOUBLE-COVER"
        paths = prefix + "INDIVIDUAL-CYCLE-INDEX-THRESHOLD"
        sign = prefix + "GROUPED-ODD-ORIENTATION"
        baseline = self.graph.evaluate()
        for key in (counts, factors, lifts, paths, sign):
            self.assertEqual(baseline[key]["state"], "proved")
        for key in ("PRIMITIVE-SN-AN-COMPONENTS", "REDUCED-LIFTING-CLASSIFICATION",
                    "PERIOD-DIAGONAL-COMPONENT-CLASSIFICATION"):
            self.assertEqual(baseline["GAP-" + prefix + key]["state"], "open")
        small = self.graph.evaluate({"SRC-POLYNOMIAL-SMALL-COLORED-PATHS": "open"})
        for key in (factors, paths):
            self.assertEqual(small[key]["state"], "open")
        self.assertEqual(small[counts]["state"], "proved")
        geo = self.graph.evaluate({"EXT-CGPT-ISORESIDUAL-GENUS-ZERO-COMPONENT-THEOREM": "open"})
        for key in (counts, factors, lifts, paths):
            self.assertEqual(geo[key]["state"], "open")
        self.assertEqual(geo[sign]["state"], "proved")
        cover = self.graph.evaluate({"EXT-SYMMETRIC-SCHUR-COVER-MULTIPLIER-AND-COMMUTATORS": "open"})
        self.assertEqual(cover[lifts]["state"], "open")
        self.assertEqual(cover[counts]["state"], "proved")
        diagonal = "GAP-" + prefix + "PERIOD-DIAGONAL-COMPONENT-CLASSIFICATION"
        goal = "GAP-ARITH-HIGHER-INDEX-DISCONNECTED-TREE-FACTORS"
        self.assertEqual(baseline[goal]["state"], "open")
        classified = self.graph.evaluate({diagonal: "proved"})
        self.assertEqual(classified[goal]["assumptions"], [diagonal])
        self.assertEqual(classified["GAP-" + prefix + "IMPRIMITIVE-LIFT-GLUING"]["state"], "open")

    def test_mordell_companion_and_common_linear_limits(self):
        a = "ARITH-GENUS-THREE-"
        gap = "GAP-" + a
        rank = gap + "UNBOUNDED-THREE-SHA-GLUING"
        family = gap + "INFINITE-MAXIMAL-THREE-TORSION-FAMILY"
        example = a + "COMPANION-RANK-ZERO-785615"
        elliptic = a + "MORDELL-RANK-ONE-785615"
        obstruction = a + "COMMON-LINEAR-SMOOTH-FIVE-OBSTRUCTION"
        base = self.graph.evaluate()
        for key in (rank, family, gap + "THIRD-NORM-INDEPENDENT-ONLY"):
            self.assertEqual(base[key]["state"], "open")
        for key in (example, elliptic, obstruction):
            self.assertEqual(base[key]["state"], "proved")
        without = self.graph.evaluate({
            "ARITH-MORDELL-NONSINGULAR-TARGET-RANK-ONE-UNDER-RAMIFIED-CM-CONVERSE": "open"
        })
        self.assertEqual(without[elliptic]["state"], "open")
        for key in (example, a + "MORDELL-PRIMARY-DECOMPOSITION"):
            self.assertEqual(without[key]["state"], "proved")
        controls = self.graph.evaluate({
            "EVIDENCE-" + a + "MORDELL-785615": "open",
            "EVIDENCE-" + a + "COMMON-LINEAR-FIVE": "open",
        })
        for key in (example, elliptic, obstruction):
            self.assertEqual(controls[key]["state"], "open")
        self.assertEqual(controls[a + "COMPANION-RESIDUE-MATRIX-BOUND"]["state"], "proved")
        route = self.graph.evaluate({
            gap + "COMPANION-ACTIVE-PRIMES-AND-CLASS-RANK": "proved",
            gap + "THIRD-NORM-INFINITE-RATIONAL-TUPLES": "proved",
        })
        for key in (rank, family, gap + "THIRD-NORM-INDEPENDENT-ONLY"):
            self.assertEqual(route[key]["state"], "conditional")
        self.assertEqual(route[gap + "THIRD-NORM-FOUR-EQUATION-RATIONAL-POINT"]["state"], "open")

    def test_invariant_core_propagates_through_neutral_support_only(self):
        flat = "GAUSSIAN-INVARIANT-CONSTANT-TOP"
        nonflat = "GAUSSIAN-INVARIANT-NONCONSTANT-TOP"
        core = "GAUSSIAN-INVARIANT-CORE-SCALAR-CLASSIFICATION"
        mixed = "GAP-GMC3-MIXED-SIGN-REMAINING-MAXIMA"
        four = "GAP-GMC3-FOUR-TERM-ALL-DEGREES"
        consequences = (
            "MOMENTS-INVARIANT-MIXED-PARITY-CORE",
            "MOMENTS-INVARIANT-SEXTIC-FINITE-FRONTIER",
            "MOMENTS-QUADRATIC-RADIAL-HIGH-MULTIPLICITY-COEFFICIENT",
            "GAP-GMC3-NEUTRAL-SPARSE-DEGREE-TIES",
        )
        state = self.graph.evaluate()
        for key in (flat, nonflat, core, *consequences):
            self.assertEqual(state[key]["state"], "proved", key)
        for key in (mixed, four):
            self.assertEqual(state[key]["state"], "proved", key)
        for key in ("GAP-GAUSSIAN-CUBIC-RADIAL-RELATIVE-FRAME",
                    "VERIFY-GAUSSIAN-INVARIANT-CORE-CONTOURS"):
            self.assertEqual(state[key]["state"], "open", key)
        state = self.graph.evaluate({"GAUSSIAN-WEIGHTED-RADIAL-CONTOURS": "open"})
        for key in (nonflat, core, *consequences):
            self.assertEqual(state[key]["state"], "open", key)
        self.assertEqual(state[flat]["state"], "proved")
        state = self.graph.evaluate({"EXT-LONG-EIT-I-SINGLE": "open"})
        self.assertEqual(state[nonflat]["state"], "proved")
        self.assertEqual(state[flat]["state"], "open")
        self.assertEqual(state[core]["state"], "open")

    def test_gaussian_quartic_orbits_and_unbounded_supports(self):
        orbits = "GAP-GMC3-QUARTIC-ORBITS"
        four = "GAP-GMC3-FOUR-TERM-ALL-DEGREES"
        boundary = "GMC3-SHARP-DEGREE-FOUR-SPARSE-BOUNDARY"
        state = self.graph.evaluate()
        self.assertEqual(state[orbits]["state"], "proved")
        self.assertEqual(state[boundary]["state"], "proved")
        self.assertEqual(state[four]["state"], "proved")
        state = self.graph.evaluate({"MOMENTS-TERNARY-CUBIC": "open"})
        self.assertEqual(state[boundary]["state"], "open")
        self.assertEqual(state[orbits]["state"], "proved")
        state = self.graph.evaluate({"EVIDENCE-GMC3-QUARTIC-SUPPORTS-AND-LOCAL-RANKS": "open"})
        self.assertEqual(state[orbits]["state"], "open")
        self.assertEqual(state["GMC3-RANKONE-TEMPLATE"]["state"], "proved")

    def test_joint_volume_and_four_term_threshold(self):
        volume = "GMC3-JOINT-VOLUME-OBSTRUCTION"
        mixed = "GAP-GMC3-MIXED-SIGN-REMAINING-MAXIMA"
        four = "GAP-GMC3-FOUR-TERM-ALL-DEGREES"
        sharp = "GMC3-SHARP-CIRCULAR-SUPPORT-ALL-DEGREES"
        bounded = "GMC3-SHARP-DEGREE-FOUR-SPARSE-BOUNDARY"
        state = self.graph.evaluate()
        for key in (volume, mixed, four, sharp, bounded):
            self.assertEqual(state[key]["state"], "proved", key)
        self.assertEqual(state["VERIFY-GMC3-JOINT-VOLUME-AND-FOUR-TERM-SAFETY"]["state"], "open")
        for key in ("EXT-V-GRAPH-GENERATOR-B-FUNCTIONS",
                    "GMC3-TWISTED-RESTRICTION-AND-FORMAL-PERIOD",
                    "EVIDENCE-GMC3-TRIPLE-ROOT-AND-FORWARD-DIFFERENCES",
                    "GAUSSIAN-INVARIANT-CORE-SCALAR-CLASSIFICATION"):
            state = self.graph.evaluate({key: "open"})
            for dependent in (mixed, four, sharp):
                self.assertEqual(state[dependent]["state"], "open", (key, dependent))
            self.assertEqual(state[bounded]["state"], "proved")
        state = self.graph.evaluate({"GMC3-RANKONE-TEMPLATE": "open"})
        self.assertEqual(state[four]["state"], "proved")
        self.assertEqual(state[sharp]["state"], "open")

    def test_orevkov_rulings_counts_and_assumption_boundaries(self):
        floor = "JAC-OREVKOV-TWENTY-ONE-SHEETS"
        higher = "JAC-OREVKOV-TWENTY-TWO-SHEETS"
        target = "JAC-OREVKOV-TWENTY-FOUR-SHEETS"
        gh = "GAP-JAC-OREVKOV-TWENTY-ONE-PROFILES"
        pencil = "EXT-ADACHI-OREVKOV-PENCIL-MINIMUM"
        local = "EXT-ADACHI-OREVKOV-THREE-LOCAL-TESTS"
        count = "JAC-OREVKOV-BOTH-DEGREES-WITHOUT-LOCAL-COUNT-120-"
        state = self.graph.evaluate()
        with_minimum = sorted(set(state[floor]["assumptions"] + state[pencil]["assumptions"]))
        for key in (higher, target):
            self.assertEqual(state[key]["state"], "conditional")
            self.assertEqual(state[key]["assumptions"], state[floor]["assumptions"])
        self.assertEqual(state["GAP-JAC-OREVKOV-TWENTY-ONE-PROFILE-J-WITHOUT-MINIMUM"]["state"],
                         "proved")
        self.assertEqual(state["GAP-JAC-OREVKOV-TWENTY-TWO-PROFILE"]["state"], "proved")
        for source in ("SRC-OREVKOV-TWENTY-ONE-RULINGS",
                       "SRC-OREVKOV-TWENTY-ONE-POLYNOMIAL-SYSTEMS"):
            missing = self.graph.evaluate({source: "open"})
            self.assertEqual(missing[gh]["state"], "open")
            self.assertEqual(missing["JAC-OREVKOV-GGV-J3-NORMAL-FORM-EXCLUSION"]["state"],
                             "proved" if source.endswith("RULINGS") else "open")
            self.assertEqual(missing[higher]["state"], "open")
            self.assertEqual(missing[floor]["state"], "conditional")
            for family, bounds in (("RULING", (389, 352, 350, 349)),
                                   ("PARTIAL-DEGREE", (386, 349, 347, 346))):
                for n in bounds:
                    key = f"JAC-OREVKOV-AFTER-GH-{family}-COUNT-120-{n}"
                    self.assertEqual(state[key]["state"], "conditional")
                    self.assertEqual(missing[key]["state"], "open")
            self.assertEqual(missing[count + "383"]["state"], "open")
            self.assertEqual(missing[count + "346"]["state"], "open")
        plain = self.graph.evaluate({pencil: "open", local: "open"})
        self.assertEqual(plain[gh]["state"], "proved")
        self.assertEqual(plain[floor]["state"], "conditional")
        self.assertEqual(plain[higher]["state"], "conditional")
        self.assertEqual(plain[target]["state"], "conditional")
        self.assertEqual(plain[count + "383"]["assumptions"], state[floor]["assumptions"])
        self.assertEqual(plain[count + "346"]["state"], "open")
        simple = self.graph.evaluate({local: "open"})
        self.assertEqual(simple[count + "346"]["assumptions"], with_minimum)
        # DD recovers all three numerical exclusions without the local input of III.
        legacy = "JAC-OREVKOV-AFTER-GH-PARTIAL-DEGREE-COUNT-120-346"
        triplet = "JAC-OREVKOV-THREE-PATTERNS-BY-DIFFERENTIAL"
        self.assertEqual(simple[triplet]["state"], "proved")
        self.assertEqual(simple[legacy]["assumptions"], with_minimum)
        neither = self.graph.evaluate({local: "open", "SRC-OREVKOV-DIFFERENTIAL-BOUND": "open"})
        self.assertEqual(neither[triplet]["state"], "open")
        self.assertEqual(neither[legacy]["state"], "open")
        self.assertEqual(neither[count + "346"]["state"], "conditional")
        updated = "JAC-OREVKOV-AFTER-DIFFERENTIAL-BOTH-COUNT-120-"
        self.assertEqual(plain[updated + "342"]["assumptions"], state[floor]["assumptions"])
        self.assertEqual(plain[updated + "334"]["state"], "open")
        self.assertEqual(simple[updated + "334"]["assumptions"], with_minimum)
        sp = "SRC-OREVKOV-SIMPLE-POLE-PENCIL"
        alternate = self.graph.evaluate({sp: "open"})
        self.assertEqual(alternate[target]["assumptions"], with_minimum)
        self.assertEqual(alternate[updated + "342"]["state"], "open")
        self.assertEqual(alternate[updated + "334"]["state"], "conditional")
        missing = self.graph.evaluate({sp: "open", pencil: "open"})
        self.assertEqual(missing[higher]["state"], "open")
        for source in ("SRC-OREVKOV-TWENTY-TWO-EQUALITY", "SRC-OREVKOV-DIFFERENTIAL-BOUND",
                       "EXT-POPESCU-PAMPU-HIRZEBRUCH-JUNG-CHAIN"):
            missing = self.graph.evaluate({source: "open"})
            self.assertEqual(missing[higher]["state"], "conditional")
            self.assertEqual(missing[target]["state"], "open")
            self.assertEqual(missing[updated + "342"]["state"], "open")
            self.assertEqual(missing[updated + "334"]["state"], "open")
        next_floor = "JAC-OREVKOV-TWENTY-FIVE-SHEETS"
        gap = "GAP-JAC-OREVKOV-TWENTY-FOUR-PROFILE"
        # The ruling at twenty-four sheets closes the gap. The floor keeps
        # the conditional inputs of the earlier floors.
        self.assertEqual(state[gap]["state"], "proved")
        self.assertEqual(state[next_floor]["state"], "conditional")
        self.assertEqual(state[next_floor]["assumptions"], state[higher]["assumptions"])
        for source in ("SRC-OREVKOV-TWENTY-FOUR-RULING",
                       "SRC-OREVKOV-TWENTY-FOUR-POLYNOMIAL-SYSTEM"):
            missing = self.graph.evaluate({source: "open"})
            self.assertEqual(missing[gap]["state"], "open")
            self.assertEqual(missing[next_floor]["state"], "open")
            self.assertEqual(missing[higher]["state"], "conditional")
        self.assertEqual(state["GAP-JAC-OREVKOV-TWENTY-FIVE-PROFILES"]["state"], "open")

    def test_laurent_averages_and_displaced_square_have_distinct_inputs(self):
        average = "MOM-LAURENT-EXPONENTIAL-LINEAR-SPECIALIZATION"
        mono = "GAUSSIAN-W-SQUARE-QUADRATIC-MONOMIAL"
        double = "GAUSSIAN-W-SQUARE-DOUBLE-ORIGIN"
        displaced = "GAUSSIAN-W-SQUARE-DISPLACED-ORIGIN"
        scalar = "GAUSSIAN-W-SQUARE-HIGH-DEGREE-SCALAR-CLASSIFICATION"
        finite = "GAUSSIAN-VARIABLE-W-SQUARE-UNRESTRICTED-FINITE-CLASSIFICATION"
        complete = "GAUSSIAN-QUADRATIC-W-COMPLETE-SCALAR-CLASSIFICATION"
        support = "GAUSSIAN-QUADRATIC-W-PURE-CUTOFF-AND-SUPPORT"
        low = "GAUSSIAN-QUADRATIC-W-LOW-GCD-SCALAR-EXCLUSION"
        high = "GAUSSIAN-W-SQUARE-DEGREE-AT-LEAST-THREE"
        state = self.graph.evaluate()
        for key in (average, mono, double, displaced, scalar, finite, complete, support, low, high):
            self.assertEqual(state[key]["state"], "proved", key)
        self.assertEqual(state["GAP-H21-SPATIALLY-VARYING-DETERMINANT"]["state"], "open")
        self.assertEqual(state["VERIFY-GAUSSIAN-H21-CURRENT-PROOF"]["state"], "open")
        missing = self.graph.evaluate({"EXT-EIT-BEUKERS-POLYNOMIAL-LIFTING": "open"})
        for key in (average, mono, complete, support):
            self.assertEqual(missing[key]["state"], "open", key)
        for key in (displaced, double, finite, low, high, scalar):
            self.assertEqual(missing[key]["state"], "proved", key)
        missing = self.graph.evaluate({"GAUSSIAN-SIMPLE-POLE-ANNULUS": "open"})
        for key in (displaced, scalar, high, complete, support):
            self.assertEqual(missing[key]["state"], "open", key)
        for key in (average, mono, double, finite, low):
            self.assertEqual(missing[key]["state"], "proved", key)
        missing = self.graph.evaluate({"SRC-MOM-LAURENT-EXPONENTIAL-LINEAR-SPECIALIZATION": "open"})
        self.assertEqual(missing[mono]["state"], "open")
        for key in (low, high, scalar, complete, support):
            self.assertEqual(missing[key]["state"], "proved", key)
        missing = self.graph.evaluate({low: "open"})
        for key in (complete, support):
            self.assertEqual(missing[key]["state"], "open", key)
        for key in (high, finite, scalar):
            self.assertEqual(missing[key]["state"], "proved", key)

    def test_rational_abc_import_and_numerical_height_routes(self):
        alpoge = "EXT-ARITH-ALPOGE-ABC-RATIONALS-STATEMENT"
        logarithmic = "EXT-ARITH-OPENAI-LOG-RADICAL-0A7D702B"
        common = (
            "ARITH-ABC-NUMERICAL-LOG-RADICAL",
            "ARITH-ABC-LOG-TO-MAXIMUM",
            "ARITH-ERDOS935-EFFECTIVE-WIDTH",
            "ARITH-ERDOS137-SIXTH-ROOT-CUTOFF",
        )
        sharper = (
            "ARITH-ABC-ALPOGE-MAX-FORM",
            "ARITH-ERDOS939-ABC-HEIGHT-ALPOGE",
            "ARITH-ERDOS364-ABC-CENTER-HEIGHT-ALPOGE",
            "ARITH-ERDOS935-THREE-LEVEL-WIDTH",
            "ARITH-ERDOS137-THREE-LEVEL-CUTOFF",
        )
        for missing in ((), (alpoge,), (logarithmic,), (alpoge, logarithmic)):
            state = self.graph.evaluate({key: "open" for key in missing})
            for key in common:
                self.assertEqual(state[key]["state"], "open" if len(missing) == 2 else "proved", key)
            for key in sharper:
                self.assertEqual(state[key]["state"], "open" if alpoge in missing else "proved", key)
                self.assertFalse(self.graph.nodes[key]["formal_verification"], key)
            for key in ("EXT-ARITH-OPENAI-EFFECTIVE-ABC-MAXIMUM-BOUND",
                        "GAP-ARITH-ERDOS137-POWERFUL-PRODUCT-EXISTENCE",
                        "GAP-ARITH-ERDOS364-POWERFUL-TRIPLE-EXISTENCE"):
                self.assertEqual(state[key]["state"], "open", key)

    def test_constant_fibre_outer_faces_and_gate_equivalence(self):
        gate = "MOMENTS-TWO-BASE-GATE"
        safety = "MOMENTS-TWO-BASE-SAFETY"
        circular = "GAP-H21-SPATIALLY-VARYING-DETERMINANT"
        nine = "GAUSSIAN-H21-DEGREE-NINE-AND-HOMOGENEOUS"
        face = "GAUSSIAN-H21-DEGREE-TEN-NECESSARY-FACE"
        column = "GAP-H21-DEGREE-TEN-TWO-ROOT-COLUMN"
        ten = "GAUSSIAN-H21-SAFETY-THROUGH-TEN"
        boundary = "GAUSSIAN-H21-DEGREE-ELEVEN-NECESSARY-FACE"
        angular = "GAUSSIAN-ANGULAR-TWO-ROOT-COLUMNS"
        neutral = "GAUSSIAN-ANGULAR-ZERO-LOWEST-CHARGE"
        three_column = "GAP-H21-DEGREE-ELEVEN-THREE-ROOT-COLUMN"
        eleven = "GAUSSIAN-H21-SAFETY-THROUGH-ELEVEN"
        three = "GAUSSIAN-ANGULAR-THREE-ROOT-COLUMN"
        forms = "GAUSSIAN-H21-DEGREE-TWELVE-NECESSARY-FACES"
        remaining = "GAP-H21-DEGREE-TWELVE-FIVE-FORMS"
        twelve = "GAUSSIAN-H21-SAFETY-THROUGH-TWELVE"
        reduced = "GAP-H21-DEGREE-TWELVE-THREE-FORMS"
        profiles = "GAUSSIAN-ANGULAR-FIVE-THREE-ROOT-PROFILES"
        four_roots = "GAP-H21-DEGREE-TWELVE-FOUR-ROOT-COLUMN"
        last_form = "GAUSSIAN-H21-DEGREE-TWELVE-FOUR-ROOT-REDUCTION"
        two_poles = "GAUSSIAN-H21-DEGREE-TWELVE-TWO-POLE-REDUCTION"
        stationary = "GAUSSIAN-ANGULAR-STATIONARY-ZERO-CHARGE"
        positive = "GAUSSIAN-WEIGHT-FIVE-POSITIVE-LOWEST-CHARGE"
        transform = "GAUSSIAN-TWO-POLE-MOMENT-TRANSFORM"
        restriction = "GAUSSIAN-H21-CONSTANT-FACE-NONNEGATIVE-CHARGES"
        state = self.graph.evaluate()
        for key in (gate, safety, circular,
                    "VERIFY-GAUSSIAN-VERTICAL-DIVISOR-AND-OUTER-FACES"):
            self.assertEqual(state[key]["state"], "open", key)
        for key in (nine, face, column, ten, boundary, angular, neutral,
                    three, three_column, eleven, forms, two_poles, stationary,
                    positive, profiles, last_form, transform, restriction,
                    reduced, remaining, four_roots, twelve):
            self.assertEqual(state[key]["state"], "proved", key)
        for source in (circular, gate):
            state = self.graph.evaluate({source: "proved"})
            for key in (gate, safety, circular):
                self.assertEqual(state[key]["state"], "conditional", key)
                self.assertEqual(state[key]["assumptions"], [source])
            for key in (column, ten, three_column, eleven,
                        remaining, reduced, twelve, four_roots):
                self.assertEqual(state[key]["state"], "proved", key)
        for premise in ("GAUSSIAN-ANGULAR-INVERSE-LOGARITHMIC-SPAN",
                        "GAUSSIAN-TWO-RADIAL-LOOP",
                        "GAUSSIAN-TRANSVERSE-WEIGHTED-RAYS",
                        "GAUSSIAN-WEIGHTED-RADIAL-CONTOURS"):
            state = self.graph.evaluate({premise: "open"})
            for key in (transform, restriction, four_roots, reduced, remaining, twelve):
                self.assertEqual(state[key]["state"], "open", (premise, key))
        state = self.graph.evaluate({transform: "open"})
        for key in (eleven, profiles, two_poles, last_form):
            self.assertEqual(state[key]["state"], "proved", key)
        for source in (reduced, twelve, four_roots):
            state = self.graph.evaluate({source: "proved", transform: "open"})
            for key in (remaining, reduced, twelve, four_roots):
                self.assertEqual(state[key]["assumptions"], [source])
            self.assertEqual(state[circular]["state"], "open")
        state = self.graph.evaluate({four_roots: "proved", profiles: "open",
                                     transform: "open"})
        for key in (last_form, reduced, remaining, twelve):
            self.assertEqual(state[key]["state"], "open", key)
        for key in (two_poles, eleven, forms):
            self.assertEqual(state[key]["state"], "proved", key)
        for dep, affected in (
                ("GAUSSIAN-NEUTRAL-LAURENT-LIMIT", stationary),
                ("GAUSSIAN-WEIGHT-FOUR-THREE-TERM-TIE", positive)):
            state = self.graph.evaluate({dep: "open"})
            for key in (affected, two_poles, remaining, twelve):
                self.assertEqual(state[key]["state"], "open", key)
            for key in (neutral, eleven, forms, reduced, four_roots):
                self.assertEqual(state[key]["state"], "proved", key)
        generation = "MOM-GAUSSIAN-CONSTANT-FIBRE-BASE-MARKER-CERTIFICATES-THM-ACTUAL"
        state = self.graph.evaluate({gate: "proved", generation: "open"})
        self.assertEqual(state[safety]["state"], "open")
        evidence = "EVIDENCE-GAUSSIAN-ANGULAR-COLLISIONS"
        state = self.graph.evaluate({evidence: "open"})
        for key in (three, profiles, eleven, twelve, last_form):
            self.assertEqual(state[key]["state"], "proved", key)
        self.assertEqual(state["GAUSSIAN-ANGULAR-THREE-ROOT-COLLISION-PROFILES"]["state"], "open")
        state = self.graph.evaluate({evidence: "open", transform: "open"})
        for key in (three, three_column, eleven, forms, profiles, last_form):
            self.assertEqual(state[key]["state"], "open", key)
        for key in (ten, boundary, "GAUSSIAN-ANGULAR-MULTIPLE-CONTACT"):
            self.assertEqual(state[key]["state"], "proved", key)
        state = self.graph.evaluate({angular: "open"})
        for key in (column, ten, boundary):
            self.assertEqual(state[key]["state"], "open", key)
        for key in (nine, face, neutral):
            self.assertEqual(state[key]["state"], "proved", key)
        state = self.graph.evaluate({neutral: "open"})
        self.assertEqual(state[ten]["state"], "proved")
        self.assertEqual(state[boundary]["state"], "open")
        state = self.graph.evaluate({"GMC3-VERTICAL-DIVISOR-OBSTRUCTION": "open"})
        for key in (nine, face, ten, boundary, eleven, forms):
            self.assertEqual(state[key]["state"], "open", key)
        for key in (column, three_column, three, angular, neutral,
                    "GMC3-FOUR-TERM-SAFETY-ALL-DEGREES"):
            self.assertEqual(state[key]["state"], "proved", key)

    def test_gaussian_loop_scalar_and_full_image_routes_are_distinct(self):
        affine = "GAUSSIAN-W-AFFINE-SCALAR-CLASSIFICATION"
        rank = "GAUSSIAN-W-AFFINE-UNIT-DIVERGENCE-AND-RANK"
        finite = "GAUSSIAN-W-AFFINE-UNRESTRICTED-FINITE-CLASSIFICATION"
        square = "GAUSSIAN-VARIABLE-W-SQUARE-LOOP-OBSTRUCTION"
        origin = "GAUSSIAN-VARIABLE-W-SQUARE-COMMON-ORIGIN"
        gap = "GAP-H21-SHARED-HIGH-MULTIPLICITY"
        state = self.graph.evaluate()
        for key in (rank, affine, finite, square, origin, gap,
                    "GAUSSIAN-W-AFFINE-ALL-C-SCALAR-CRITERION"):
            self.assertEqual(state[key]["state"], "proved", key)
        self.assertEqual(state["GAP-H21-SPATIALLY-VARYING-DETERMINANT"]["state"], "open")
        self.assertEqual(state["VERIFY-GAUSSIAN-H21-CURRENT-PROOF"]["state"], "open")
        missing = self.graph.evaluate({"EXT-EIT-BEUKERS-POLYNOMIAL-LIFTING": "open"})
        for key in (rank, affine, gap):
            self.assertEqual(missing[key]["state"], "open", key)
        for key in (finite, square, origin):
            self.assertEqual(missing[key]["state"], "proved", key)
        missing = self.graph.evaluate({"SRC-GAUSSIAN-WICK-LOOP-ESTIMATE": "open"})
        for key in (rank, affine, gap, square, origin):
            self.assertEqual(missing[key]["state"], "open", key)
        self.assertEqual(missing[finite]["state"], "proved")
        missing = self.graph.evaluate({"GAUSSIAN-RADIAL-CONSTANT-FIBRE-SCALAR-RIGIDITY": "open"})
        self.assertEqual(missing[origin]["state"], "open")
        self.assertEqual(missing[square]["state"], "proved")

    def test_every_principal_scope_has_a_route_and_local_proof_closure(self):
        for topic in self.data["topics"]:
            self.assertTrue(topic["scope_notes"], topic["id"])
            for result in topic["results"]:
                self.assertTrue(self.graph.incoming[result["id"]], result["id"])
                self.assertIn(result["dependency_coverage"], {"partial", "complete"})
        self.assertEqual(missing_source_closure(self.graph), [])

    def test_puiseux_routes_keep_separate_hypotheses_and_the_published_floor(self):
        # Isolate the older conditional routes by withdrawing the paired pole proof.
        paired = "EVIDENCE-JAC-PLANE-PAIRED-POLE-GROUPS"
        full = "EXT-JASWAL-V1-GENERIC-DEGREE-NINE"
        factor = "EXT-JASWAL-V1-ALL-FIBERS-FACTOR-OBSTRUCTION"
        six = "GAP-JAC-PLANE-SIX-SHEET-ADMISSION"
        eight = "JC2-GENERIC-DEGREE-THROUGH-EIGHT"
        remaining = self.graph.evaluate({paired: "open", full: "open", factor: "open"}, distinct_blockers=True)
        self.assertEqual(remaining[six]["state"], "conditional")
        self.assertEqual(remaining[eight]["state"], "open")
        self.assertEqual(remaining["JAC-NINE-SHEET-THREE-EIGHTHS-EXCLUSION"]["state"], "conditional")
        separation = "GAP-JAC-NINE-SHEET-THREE-VERTEX-SEPARATION"
        genus = "JAC-NINE-SHEET-GENUS"
        self.assertEqual(remaining[separation]["state"], "conditional")
        self.assertEqual(remaining[genus]["state"], "open")
        without_roots = self.graph.evaluate(
            {paired: "open", "EXT-JASWAL-V1-GENERAL-SPLIT-AND-ROOT-ESTIMATES": "open"}, distinct_blockers=True)
        self.assertEqual(without_roots[separation]["state"], "conditional")
        self.assertEqual(without_roots[genus]["state"], "open")
        self.assertEqual(without_roots["JAC-NINE-SHEET-THREE-EIGHTHS-EXCLUSION"]["state"], "open")
        self.assertEqual(self.graph.evaluate()[genus]["state"], "conditional")
        rows = [row for row in bounds_records(self.graph, remaining)
                if row.get("domain_excluded_by") == six]
        self.assertTrue(rows)
        self.assertFalse(any(row["domain_excluded"] for row in rows))
        withdrawn = self.graph.evaluate(
            {node: "open" for node in self.graph.nodes
             if node == paired or node.startswith("EXT-JASWAL-V1-")},
            distinct_blockers=True)
        self.assertEqual(withdrawn["JC2-GENERIC-DEGREE-THROUGH-FOUR"]["state"], "proved")
        for claim in (six, eight, separation, genus, "HESS-HC4-GENERIC-DEGREE-THROUGH-EIGHT",
                      "DIX-RANK2-POSITIONAL-GENERIC-DEGREE-THROUGH-EIGHT"):
            self.assertEqual(withdrawn[claim]["state"], "open", claim)

    def test_coupled_slices_without_jaswal_and_cost_without_pencil(self):
        external = {node: "open" for node in self.graph.nodes
                    if node.startswith("EXT-JASWAL-V1-")}
        six = "GAP-JAC-PLANE-SIX-SHEET-ADMISSION"
        cost = "JAC-PLANE-SIX-SHEET-ROTATION-COST"
        ratio = "JAC-PLANE-REDUCED-RATIO-SHEET-BOUND"
        strict = "JAC-PLANE-STRICT-REDUCED-RATIO-SHEET-BOUND"
        double = "JAC-PLANE-INTEGRAL-DOUBLE-PENCIL"
        integral = "JAC-PLANE-FULL-PENCIL-INTEGRALITY"
        odd = "JAC-PLANE-ODD-TWO-POLE-EXCLUSION"
        genus = "JAC-PLANE-COUPLED-PENCIL-GENUS"
        separation = "GAP-JAC-NINE-SHEET-THREE-VERTEX-SEPARATION"
        state = self.graph.evaluate(external)
        for key in (cost, ratio, strict, double, integral, odd, genus, six, separation,
                    "JAC-NINE-SHEET-THREE-EIGHTHS-EXCLUSION",
                    "JC2-GENERIC-DEGREE-THROUGH-SIX", "HESS-HC4-GENERIC-DEGREE-THROUGH-SIX",
                    "DIX-RANK2-POSITIONAL-GENERIC-DEGREE-THROUGH-SIX"):
            self.assertEqual(state[key]["state"], "proved", key)
        for key in ("JC2-GENERIC-DEGREE-THROUGH-EIGHT", "JAC-NINE-SHEET-GENUS",
                    "JAC-SIX-SHEET-PENCIL-PRIMITIVITY-EXCLUSION"):
            self.assertEqual(state[key]["state"], "open", key)
        rows = [r for r in bounds_records(self.graph, state) if r.get("domain_excluded_by") == six]
        self.assertTrue(rows)
        self.assertTrue(all(r["domain_excluded"] for r in rows))
        no_pencil = self.graph.evaluate({**external, "EVIDENCE-JAC-PLANE-SEPARATED-PENCIL": "open"})
        for key in (cost, separation, double, integral, "JAC-PLANE-COUPLED-SLICE-ROTATION"):
            self.assertEqual(no_pencil[key]["state"], "proved", key)
        for key in (ratio, strict, odd, genus, six):
            self.assertEqual(no_pencil[key]["state"], "open", key)
        # Either the cap/genus argument or the integral double cover suffices at six.
        caps = "EVIDENCE-JAC-PLANE-COUPLED-SLICE-ROTATION"
        no_caps = self.graph.evaluate({**external, caps: "open"})
        for key in (cost, ratio, strict, six):
            self.assertEqual(no_caps[key]["state"], "proved", key)
        self.assertEqual(no_caps[genus]["state"], "open")
        for missing in ("EVIDENCE-" + double, "EVIDENCE-" + integral):
            no_double = self.graph.evaluate({**external, missing: "open"})
            for key in (integral, strict, odd):
                self.assertEqual(no_double[key]["state"], "open", key)
            for key in (genus, ratio, six):
                self.assertEqual(no_double[key]["state"], "proved", key)
            neither = self.graph.evaluate({**external, caps: "open", missing: "open"})
            self.assertEqual(neither[six]["state"], "open")
            self.assertEqual(neither[cost]["state"], "proved")

    def test_orevkov_series_is_separate_from_general_plane_degree(self):
        finite = "JAC-OREVKOV-SIX-POLYNOMIAL-OBSTRUCTIONS"
        series = "JAC-OREVKOV-SERIES-DEGREE-180"
        ten = "JAC-OREVKOV-TEN-SHEETS"
        first = "EXT-ADACHI-OREVKOV-SERIES-ONE-MOD-THREE"
        geometry = "EXT-ADACHI-OREVKOV-ELLIPTIC-REDUCTION"
        normal = "EXT-ADACHI-OREVKOV-CF-TO-NORMAL-FORM"
        boundary = "EXT-ADACHI-OREVKOV-BOUNDARY-TO-A"
        surface = "JAC-OREVKOV-CF-EXCLUSION"
        compactification = "JAC-OREVKOV-A-EXCLUSION"
        uniform = "JAC-OREVKOV-UNIFORM-POLYNOMIAL-OBSTRUCTION"
        gap = "GAP-JAC-OREVKOV-SERIES-TWO-MOD-THREE"
        goal = "JAC-OREVKOV-SERIES-EXCLUSION"
        audit = "GAP-JAC-OREVKOV-ELLIPTIC-REDUCTION-AUDIT"
        reduced = "JAC-OREVKOV-SERIES-REDUCTION"
        incidence = "JAC-OREVKOV-ELLIPTIC-INCIDENCE-EXCLUSION"
        six_maps = "JAC-OREVKOV-SIX-SERIES-EXCLUSIONS"
        small = "EXT-ADACHI-OREVKOV-SMALL-DATA"
        preprint = (boundary, "EXT-ADACHI-OREVKOV-A-TO-CF", normal)
        written = ("SRC-OREVKOV-BOUNDARY-TO-ELEVEN-CURVES",
                   "SRC-OREVKOV-ELEVEN-TO-ELLIPTIC-DATA",
                   "SRC-OREVKOV-ELLIPTIC-DATA-TO-EQUATION")

        def scenario(*withdrawn):
            return self.graph.evaluate({node: "open" for node in withdrawn},
                                       distinct_blockers=True)

        def excluded(state):
            rows = [r for r in bounds_records(self.graph, state)
                    if r.get("domain_excluded_by") == goal]
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["value"], 180)
            return rows[0]["domain_excluded"]

        state = scenario()
        for node in (finite, uniform, gap, audit, reduced, surface, incidence,
                     compactification, six_maps, series, goal):
            self.assertEqual(state[node]["state"], "proved", node)
        self.assertTrue(excluded(state))
        self.assertEqual(state["GOAL-JC2"]["state"], "open")
        self.assertEqual(state[ten]["state"], "conditional")
        self.assertEqual(state[ten]["assumptions"], state[small]["assumptions"])
        self.assertEqual(scenario(small)[ten]["state"], "open")

        internal = scenario(*preprint, first, "EXT-ADACHI-OREVKOV-COORDINATE-DEGREES")
        self.assertEqual(internal[geometry]["state"], "open")
        for node in (surface, incidence, compactification, audit, goal, six_maps, series):
            self.assertEqual(internal[node]["state"], "proved", node)
        self.assertEqual(internal[ten]["state"], "conditional")
        self.assertEqual(internal[ten]["assumptions"], internal[small]["assumptions"])

        inner = scenario(boundary, written[0])
        for node in (goal, audit, series):
            self.assertEqual(inner[node]["state"], "open", node)
        for node in (incidence, surface, compactification):
            self.assertEqual(inner[node]["state"], "proved", node)

        fallback = scenario(*written)
        self.assertEqual(fallback[audit]["state"], "open")
        self.assertEqual(fallback[incidence]["state"], "open")
        for node, count in ((surface, 1), (compactification, 2), (goal, 3)):
            self.assertEqual(fallback[node]["state"], "conditional", node)
            self.assertEqual(len(fallback[node]["assumptions"]), count)
        self.assertEqual(fallback[goal]["assumptions"], fallback[geometry]["assumptions"])
        self.assertEqual(fallback[series]["state"], "conditional")
        self.assertFalse(excluded(fallback))

        original = scenario("SRC-OREVKOV-UNIFORM-POLYNOMIAL-OBSTRUCTION")
        for node in (audit, finite, six_maps):
            self.assertEqual(original[node]["state"], "proved", node)
        self.assertEqual(original[series]["state"], "conditional")
        self.assertEqual(original[series]["assumptions"], original[first]["assumptions"])
        for node in (uniform, gap, goal):
            self.assertEqual(original[node]["state"], "open", node)

    def test_prime_prefix_lower_bounds_and_information_have_their_own_inputs(self):
        pnt = "EXT-CLASSICAL-FIXED-MODULUS-PNT-AP"
        count = "ARITH-RANDOM-PRIME-MULTIPLIER-COUNT"
        rate = "ARITH-RANDOM-PRIME-PREFIX-EXACT-INFORMATION-RATE"
        decider = "ARITH-RANDOM-PRIME-NONCOMPUTABLE-MEMBERSHIP"
        widths = ("ARITH-RANDOM-PRIME-COMPLETE-READ-ONCE-WIDTH",
                  "ARITH-RANDOM-PRIME-BOUNDED-GRAMMAR-PREFIX-SIZE")
        lower = tuple(node + "-LOWER" for node in widths)
        exact = self.graph.evaluate(distinct_blockers=True)
        for node in (*widths, *lower, rate, decider):
            self.assertEqual(exact[node]["state"], "proved", node)
        no_primes = self.graph.evaluate({pnt: "open"}, distinct_blockers=True)
        for node in (*widths, *lower, rate, decider):
            self.assertEqual(no_primes[node]["state"], "open", node)
        # The prime labels suffice for the lower bounds and the subset code.
        # Only the matching upper bounds use the count of all semigroup words.
        no_count = self.graph.evaluate({count: "open"}, distinct_blockers=True)
        for node in (*lower, rate, decider):
            self.assertEqual(no_count[node]["state"], "proved", node)
        for node in widths:
            self.assertEqual(no_count[node]["state"], "open", node)
        for node in lower:
            self.assertTrue(self.graph.nodes[node]["bounds"])
            self.assertTrue(all(b["sense"] == "lower" for b in self.graph.nodes[node]["bounds"]))

    def test_orevkov_profiles_keep_geometric_inputs_separate(self):
        arithmetic = "JAC-OREVKOV-INTEGER-ROWS-120"
        relations = "EXT-ADACHI-OREVKOV-BOUNDARY-RELATIONS"
        coprime = "EXT-ADACHI-OREVKOV-COPRIMALITY"
        pencil = "EXT-ADACHI-OREVKOV-PENCIL-MINIMUM"
        formula = "EXT-ADACHI-OREVKOV-DEGREE-FORMULA"
        row = "JAC-OREVKOV-TEN-SHEET-PROFILE"
        gap = "GAP-JAC-OREVKOV-TEN-SHEET-REALIZATION"
        tail = "JAC-OREVKOV-AFFINE-CHAIN-BOUND"
        twelve = "JAC-OREVKOV-TWELVE-SHEETS"
        fourteen = "JAC-OREVKOV-FOURTEEN-SHEETS"
        fifteen = "JAC-OREVKOV-FIFTEEN-SHEETS"
        eighteen = "JAC-OREVKOV-EIGHTEEN-SHEETS"
        profile_f = "GAP-JAC-OREVKOV-FIFTEEN-PROFILE-F"
        pair = "GAP-JAC-OREVKOV-EIGHTEEN-PROFILES"
        twenty = "JAC-OREVKOV-TWENTY-SHEETS"
        count = "JAC-OREVKOV-PROFILE-COUNT-120-"
        state = self.graph.evaluate(distinct_blockers=True)
        for node in (arithmetic, gap, tail, "JAC-OREVKOV-TWO-PENCIL-EXCLUSIONS"):
            self.assertEqual(state[node]["state"], "proved", node)
        for node in (row, twelve, fourteen, fifteen, count + "394"):
            self.assertEqual(state[node]["state"], "conditional", node)
            self.assertEqual(state[node]["assumptions"], state[relations]["assumptions"], node)
        self.assertEqual(state[profile_f]["state"], "proved")
        self.assertEqual(state[eighteen]["state"], "conditional")
        self.assertEqual(set(state[eighteen]["assumptions"]), set(
            state[relations]["assumptions"] + state[formula]["assumptions"]
            + state["JC2-DEGREE-124"]["assumptions"]))
        self.assertEqual(state[pair]["state"], "proved")
        self.assertEqual(state[twenty]["state"], "conditional")
        self.assertEqual(state[twenty]["assumptions"], state[eighteen]["assumptions"])
        twenty_one = "JAC-OREVKOV-TWENTY-ONE-SHEETS"
        self.assertEqual(state[twenty_one]["state"], "conditional")
        self.assertEqual(state[twenty_one]["assumptions"], state[eighteen]["assumptions"])
        next_profile = "GAP-JAC-OREVKOV-TWENTY-ONE-PROFILES"
        next_bound = "JAC-OREVKOV-TWENTY-TWO-SHEETS"
        self.assertEqual(state[next_profile]["state"], "proved")
        self.assertEqual(state[next_bound]["state"], "conditional")
        self.assertEqual(state["JAC-OREVKOV-AFTER-RULING-COUNT-120-351"]["state"], "conditional")
        filtered = "JAC-OREVKOV-AFTER-PARTIAL-DEGREE-COUNT-120-348"
        self.assertEqual(state[filtered]["state"], "conditional")
        no_cap = self.graph.evaluate({"JAC-PLANE-COMMON-PARTIAL-DEGREE-TWENTY-THREE": "open"},
                                     distinct_blockers=True)
        self.assertEqual(no_cap["JAC-OREVKOV-COMMON-PARTIAL-DEGREE-FORMULA"]["state"], "conditional")
        self.assertEqual(no_cap[twenty]["state"], "conditional")
        self.assertEqual(no_cap[twenty_one]["state"], "open")
        self.assertEqual(no_cap[filtered]["state"], "open")
        scenario = self.graph.evaluate({coprime: "open", pencil: "open", formula: "open"},
                                       distinct_blockers=True)
        self.assertEqual(scenario[fifteen]["assumptions"], state[relations]["assumptions"])
        self.assertEqual(scenario[fifteen]["state"], "conditional")
        self.assertEqual(scenario[eighteen]["state"], "open")
        self.assertEqual(scenario[twenty]["state"], "open")
        self.assertEqual(scenario[pair]["state"], "proved")
        self.assertEqual(scenario["JAC-OREVKOV-AFTER-RULING-COUNT-120-391"]["state"], "conditional")
        self.assertEqual(scenario["JAC-OREVKOV-AFTER-RULING-COUNT-120-351"]["state"], "open")
        self.assertEqual(scenario["JAC-OREVKOV-AFTER-SQUARE-COUNT-120-393"]["state"], "conditional")
        self.assertEqual(scenario[count + "357"]["state"], "open")
        self.assertEqual(scenario["JAC-OREVKOV-TEN-SHEET-DEGREES"]["state"], "open")
        weaker = self.graph.evaluate({"SRC-OREVKOV-TWELVE-PROFILE-EXCLUSION": "open",
                                      "SRC-OREVKOV-AFFINE-CHAIN-BOUND": "open"})
        # The index-two smoothness route survives without the new inequality.
        self.assertEqual(weaker[gap]["state"], "proved")
        self.assertEqual(weaker[twelve]["state"], "conditional")
        self.assertEqual(weaker[fourteen]["state"], "open")
        self.assertEqual(weaker[fifteen]["state"], "open")
        self.assertEqual(weaker[count + "394"]["state"], "open")
        independent = self.graph.evaluate({relations: "open"})
        self.assertEqual(independent[fifteen]["state"], "open")
        self.assertEqual(independent["JAC-OREVKOV-TWO-PENCIL-EXCLUSIONS"]["state"], "proved")
        withdrawn = self.graph.evaluate({"SRC-OREVKOV-QUARTIC-SQUARE-OBSTRUCTION": "open"})
        self.assertEqual(withdrawn[fifteen]["state"], "conditional")
        self.assertEqual(withdrawn[profile_f]["state"], "open")
        self.assertEqual(withdrawn[eighteen]["state"], "open")
        for source in ("SRC-OREVKOV-RULED-SURFACE", "SRC-OREVKOV-QUARTIC-GRAPH"):
            missing = self.graph.evaluate({source: "open"}, distinct_blockers=True)
            self.assertEqual(missing[eighteen]["state"], "conditional")
            # DD excludes both eighteen-sheet markings independently.
            self.assertEqual(missing[pair]["state"], "proved")
            self.assertEqual(missing[twenty]["state"], "conditional")
            self.assertEqual(missing["JAC-OREVKOV-AFTER-RULING-COUNT-120-351"]["state"],
                             "conditional")
            both = self.graph.evaluate({source: "open", "SRC-OREVKOV-DIFFERENTIAL-BOUND": "open"})
            self.assertEqual(both[pair]["state"], "open")
            self.assertEqual(both[twenty]["state"], "open")
            self.assertEqual(both["JAC-OREVKOV-AFTER-RULING-COUNT-120-351"]["state"], "open")
        # Force the original route through the G/H endpoint and the minimum.
        extended = self.graph.evaluate({
            next_profile: "proved", "SRC-OREVKOV-SIMPLE-POLE-PENCIL": "open",
        }, distinct_blockers=True)
        self.assertEqual(extended[next_bound]["state"], "conditional")
        self.assertIn(next_profile, extended[next_bound]["assumptions"])
        self.assertEqual(extended["GOAL-JC2"]["state"], "open")

    def test_elliptic_hasse_bounds_compare_only_after_normalization(self):
        aggregate = "ARITH-ELLIPTIC-LOCAL-GLOBAL-COUNT-BOUNDS"
        six = "ARITH-ELLIPTIC-EXACT-SIX-PRIME-LOCAL-COUNT"
        five = "ARITH-ELLIPTIC-EXACT-Q2-Q3-Q5-Q11-Q17-LOCAL-COUNT"
        older = ("ARITH-ELLIPTIC-THREE-ADIC-QUOTIENT-UPPER-COUNT",
                 "ARITH-ELLIPTIC-THREE-ADIC-LIMSUP-UPPER",
                 "ARITH-ELLIPTIC-JOINT-17-FINITE-UPPER",
                 "ARITH-ELLIPTIC-SHARP-JOINT-HASSE-UPPER")
        state = self.graph.evaluate({n: "open" for n in older})
        self.assertEqual(state[aggregate]["state"], "proved")
        self.assertEqual(state[six]["state"], "proved")
        rows = bounds_records(self.graph, state)
        for node, total, certified in ((five, "116302241/531619620", "1/8"),
                                       (six, "2081912199403/9893175318390", "13361/114520")):
            local, = [r for r in rows if r["id"] == node and r["sense"] == "exact"]
            self.assertNotIn("superseded_by", local)
            # Every Hasse failure passes the finite prefix. Normalize all
            # four field counts by the same C_E log B, before summing.
            limits = [r for r in rows if r["id"] == node and r["sense"] == "upper"]
            whole, = [r for r in limits if not r.get("parameters")]
            parts = {r["parameters"]["K"]: Fraction(r["expression"])
                     for r in limits if r.get("parameters")}
            self.assertEqual(len(parts), 4)
            self.assertEqual(parts["Q(sqrt(-81275190))"], Fraction(certified))
            self.assertEqual(sum(parts.values()), Fraction(total))
            self.assertEqual(whole["expression"], total)
            if node == five:
                self.assertEqual(whole["superseded_by"], six)
        withdrawn = self.graph.evaluate({six: "open"})
        self.assertEqual(withdrawn[five]["state"], "proved")
        self.assertEqual(withdrawn[aggregate]["state"], "open")

    def test_real_power_lower_band_does_not_require_the_near_one_estimate(self):
        persistence = "PIS-REAL-POWER-TRIPOD-COMPACT-OPENNESS"
        lower = "PIS-THREE-CELL-REAL-POWER-NEIGHBORHOOD-092"
        upper = "PIS-REAL-POWER-TRIPOD-COMPACT-NEAR-ONE-96"
        quadratic = "PIS-THREE-CELL-DIRECT-GLOBAL-THROUGH-23-25"
        previous = "PIS-REAL-POWER-TRIPOD-GLOBAL-NEAR-TWO"
        state = self.graph.evaluate({
            "PIS-THREE-CELL-DIRECT-GLOBAL-THROUGH-18073-20000": "open",
            "PIS-THREE-CELL-NEAR-ONE-COMPOSED-WIDTH-330": "open",
            "PIS-THREE-CELL-NEAR-ONE-COMPOSED-WIDTH-96": "open"},
            distinct_blockers=True)
        for node in (persistence, quadratic, lower):
            self.assertEqual(state[node]["state"], "proved", node)
        self.assertEqual(state[upper]["state"], "open")
        without_extension = self.graph.evaluate({quadratic: "open"}, distinct_blockers=True)
        self.assertEqual(without_extension[lower]["state"], "open")
        self.assertEqual(without_extension[previous]["state"], "proved")
        self.assertEqual(without_extension[upper]["state"], "proved")
        # Both endpoints have a long chain of historical bounds. Keep
        # each chain intact when the newest quadratic proof is withdrawn.
        for evaluated, expected in ((self.graph.evaluate(), "23/25"),
                                    (without_extension, "18073/20000")):
            groups = [g for g in bound_comparisons(self.graph, evaluated)
                      if "PIS-THREE-CELL-DIRECT-GLOBAL-THROUGH-18073-20000" in g["claims"]]
            self.assertEqual(len(groups), 2)
            for group in groups:
                self.assertGreaterEqual(Fraction(group["best_lower"]), Fraction(expected))
                self.assertFalse(group["opportunities"])

    def test_three_cell_summary_tracks_both_unrestricted_endpoints(self):
        state = self.graph.evaluate()
        groups = bound_comparisons(self.graph, state)

        def best(node):
            endpoints = {g["best_lower"] for g in groups if node in g["claims"]}
            self.assertEqual(len(endpoints), 1)
            return endpoints.pop()

        lower = best("PIS-THREE-CELL-DIRECT-GLOBAL-THROUGH-23-25")
        width = best("PIS-THREE-CELL-NEAR-ONE-COMPOSED-WIDTH-48")
        self.assertEqual(width, best("PIS-REAL-POWER-TRIPOD-COMPACT-NEAR-ONE-48"))
        topic = next(t for t in self.data["topics"] if t["id"] == "moments")
        for text in (topic["status"], " ".join(topic["scope_notes"])):
            self.assertIn(f"0<rho<={lower} and 1-{width}<=rho<1", text)
        gap = self.graph.nodes["GAP-PIS-THREE-CELL-INTERMEDIATE-UNRESTRICTED"]
        self.assertIn(f"{lower}<rho<1-{width}", gap["scope"])

    def test_fermat_large_prime_example_survives_without_all_prime_formula(self):
        changed = self.graph.evaluate({"EXT-HERNANDEZ-FERMAT-THRESHOLD-AND-JUMP": "open"},
                                      distinct_blockers=True)
        self.assertEqual(changed["GAP-CM-HASSE-HIGHER-DIMENSIONAL-CONE-APPLICATION"]["state"],
                         "proved")
        self.assertEqual(changed["CM-HASSE-FERMAT-ALL-GOOD-PRIMES"]["state"], "open")

    def test_all_seed_witt_criterion_and_fixed_seed_have_different_scopes(self):
        all_seeds = "JAC-WITT-ALL-SEED-UNIFORM-DEPTH"
        fixed_seed = "GAP-JAC-BGV-UNRESTRICTED-WITT-DEGREE-GROWTH"
        broad = self.graph.evaluate({all_seeds: "proved"}, distinct_blockers=True)
        self.assertEqual(broad["GOAL-JC2"]["state"], "conditional")
        self.assertEqual(broad[fixed_seed]["state"], "conditional")
        narrow = self.graph.evaluate({fixed_seed: "proved"}, distinct_blockers=True)
        self.assertEqual(narrow["GOAL-JC2"]["state"], "open")
        self.assertEqual(narrow["JAC-WITT-EVENTUAL-DEGREE-105"]["state"], "proved")
        self.assertEqual(narrow["JAC-WITT-EVENTUAL-DEGREE-125"]["state"], "proved")

    def test_degree_124_has_a_route_independent_of_the_later_shape_checks(self):
        earlier = "JC2-DEGREE-124"
        bound = "JAC-PLANE-TOTAL-DEGREE-134"
        later = ["JAC-PLANE-F24-TRACE-EXCLUSION", "JAC-PLANE-DEGREE-132-SYSTEM-EXCLUSION"]
        state = self.graph.evaluate(distinct_blockers=True)
        for node in (earlier, bound):
            self.assertEqual(state[node]["state"], "proved")
            self.assertFalse(state[node]["assumptions"])
        self.assertEqual(state["GOAL-JC2"]["state"], "open")
        for missing in later:
            changed = self.graph.evaluate({missing: "open"}, distinct_blockers=True)
            self.assertEqual(changed[earlier]["state"], "proved")
            self.assertEqual(changed[bound]["state"], "open")

    def test_included_arithmetic_proof_changes_reach_the_stated_consequence(self):
        path = "../unpublished/common-arithmetic-fibers/sections/01-keller-fibers.tex"
        affected = self.graph.source_impact(path)
        self.assertIn("ARITHMETIC-COMMON-ARITHMETIC-FIBERS", affected)
        self.assertIn("ARITHMETIC-JC-NEGATION", affected)
        changed = deepcopy(self.data)
        for node in changed["graph"]["nodes"]:
            for source in node.get("sources", []):
                if source["path"] == path:
                    source["sha256"] = "0" * 64
        graph = DependencyGraph(changed, ROOT, copy_data=False)
        actual = graph.evaluate(distinct_blockers=True)
        self.assertEqual(actual["ARITHMETIC-COMMON-ARITHMETIC-FIBERS"]["state"], "stale")
        # An independent cubic collision may continue to support the same negated
        # conjecture, so its conclusion must not be unconditionally downgraded here.
        self.assertTrue(any(route["state"] == "stale"
                            for route in actual["ARITHMETIC-JC-NEGATION"]["routes"]))

    def test_known_tang_and_trace_inputs_cannot_be_bypassed(self):
        cases = [
            ("HESS-TANG", "HESSIAN-RICCI-FLAT"),
            ("HESS-LW", "HESSIAN-MOMENT-TRACE"),
            ("HESS-LY", "HESSIAN-MOMENT-TRACE"),
            ("HESS-KN", "HESSIAN-MOMENT-TRACE"),
        ]
        for premise, conclusion in cases:
            with self.subTest(premise=premise):
                scenario = self.graph.simulate({premise: "stale"})
                self.assertEqual(scenario["nodes"][conclusion]["state"], "stale")

    def test_squarefree_quartic_bounds_retire_only_with_the_full_exclusion(self):
        exclusion = "JAC-SEXTIC-KELLER-SQUAREFREE-QUARTIC-EXCLUSION"
        inversion = "JAC-SEXTIC-KELLER-QUARTIC-AFFINE-SOURCE-INVERSION"
        bound_node = "JAC-SEXTIC-KELLER-SQUAREFREE-QUARTIC-MATE-SOURCE-DEGREES"
        broader_goal = "GAP-JAC-THREE-VARIABLE-SEXTIC-INVERSION"
        actual = self.graph.evaluate(distinct_blockers=True)
        self.assertEqual(actual[exclusion]["state"], "proved")
        self.assertEqual(actual[inversion]["state"], "proved")
        self.assertEqual(actual[broader_goal]["state"], "open")
        retained = [row for row in bounds_records(self.graph, actual) if row["id"] == bound_node]
        self.assertEqual(len(retained), 2)
        self.assertTrue(all(row["domain_excluded"] for row in retained))

        for case in ("COMMON", "MIXED"):
            with self.subTest(case=case):
                premise = ("JAC-SEXTIC-KELLER-SQUAREFREE-QUARTIC-" + case
                           + "-CUBIC-QUADRATIC-LEADING-EXCLUSION")
                changed = self.graph.evaluate({premise: "stale"}, distinct_blockers=True)
                self.assertEqual(changed[exclusion]["state"], "stale")
                self.assertEqual(changed[inversion]["state"], "stale")
                self.assertEqual(changed[bound_node]["state"], "proved")
                self.assertEqual(changed[broader_goal]["state"], "open")
                restored = [row for row in bounds_records(self.graph, changed)
                            if row["id"] == bound_node]
                self.assertTrue(all(not row["domain_excluded"] for row in restored))

    def test_high_value_stability_and_reverse_planar_consequence(self):
        stronger = "GAP-PIS-FULL-RANK-STATIONARY-STABILITY"
        high_value = "GAP-PIS-HIGH-VALUE-FULL-RANK-STABILITY"
        global_bound = "GAP-PIS-FOUR-CELL-GLOBAL-FIRST-HERMITE"
        planar = "GAP-PIS-PLANAR-BALANCED-AFFINE-VALUE"
        boundary = "PIS-RANK-DEFICIENT-GLOBAL-MAXIMUM-EXCLUSION"
        external = "EXT-PIS-ZHANG-ALL-CELL-COVARIANCE-ARGUMENT"
        # Lower-valued stationary tuples are not an obligation of the global route.
        # Withdraw the new independent external route when testing this fallback.
        # These assertions use states and assumptions, so one path per blocker is enough.
        restricted = self.graph.evaluate({
            external: "stale", stronger: "stale", high_value: "proved"},
            distinct_blockers=True)
        self.assertEqual(restricted[global_bound]["state"], "conditional")
        self.assertEqual(restricted[planar]["state"], "conditional")
        self.assertNotIn(stronger, restricted[global_bound]["assumptions"])
        # A planar equality would become a forbidden rank-deficient maximizer.
        reverse = self.graph.evaluate({
            external: "stale", global_bound: "proved", high_value: "stale"},
            distinct_blockers=True)
        self.assertEqual(reverse[planar]["state"], "conditional")
        withdrawn = self.graph.evaluate({
            external: "stale", global_bound: "proved", boundary: "stale"},
            distinct_blockers=True)
        self.assertEqual(withdrawn[planar]["state"], "stale")
        # The preprint also proves strict lower-dimensional comparison directly.
        # With it available, neither the optional classification nor the old
        # boundary argument is required for the global or planar endpoint.
        imported = self.graph.evaluate({
            stronger: "stale", high_value: "stale", boundary: "stale"},
            distinct_blockers=True)
        self.assertEqual(imported[global_bound]["state"], "proved")
        self.assertEqual(imported[planar]["state"], "proved")

    def test_terminal_mass_tree_proof_does_not_require_its_finite_example(self):
        controls = "SRC-HURWITZ-TERMINAL-MASS-DESCENT"
        written = "SRC-HURWITZ-TERMINAL-MASS-WRITTEN-LEMMA-CORE"
        plateau = "GAP-ARITH-HURWITZ-TERMINAL-MASS-PLATEAU-ESCAPE"
        extraction = "GAP-ARITH-HURWITZ-UNIFORM-REMOVABLE-DT-REPRESENTATIVE"
        lemmas = ("ARITH-HURWITZ-TERMINAL-MASS-LOCUS",
                  "ARITH-HURWITZ-OUTER-OVERLAP-STRICT-DESCENT",
                  "ARITH-HURWITZ-FIVE-WEIGHT-PAIR-ROTATIONS")
        without_controls = self.graph.evaluate({controls: "stale", plateau: "proved"})
        for lemma in lemmas:
            self.assertEqual(without_controls[lemma]["state"], "proved")
        # The terminal-mass route itself still waits only for the plateau escape.
        terminal = next(r for r in without_controls[extraction]["routes"]
                        if r["id"] == "HURWITZ-TERMINAL-PLATEAU-ESCAPE-TO-EXTRACTION")
        self.assertEqual(terminal["state"], "conditional")
        self.assertEqual(terminal["assumptions"], [plateau])
        # Independent written routes now prove the extraction without these controls.
        self.assertEqual(without_controls[extraction]["state"], "proved")
        self.assertEqual(without_controls[
            "ARITH-HURWITZ-A15-CHANGING-CANDIDATE-CAPTURE"]["state"], "stale")
        without_proof = self.graph.evaluate({written: "stale", plateau: "proved"})
        for lemma in lemmas:
            self.assertEqual(without_proof[lemma]["state"], "stale")
        self.assertEqual(without_proof[extraction]["state"], "stale")

    def test_mordell_termination_closes_existence_without_quantitative_claims(self):
        algorithm = "ARITH-MORDELL-RAY-UNRESTRICTED-MATRIX-TERMINATION"
        endpoint = "GAP-ARITH-MORDELL-ARBITRARY-RAY-PAIRING-MATRIX"
        finite = "EVIDENCE-ARITH-MORDELL-RAY-FULL-MATRIX-CERTIFICATES"
        norm_proof = "ARITH-MORDELL-GENERAL-NORM-AND-LOCAL-SYMBOL-REDUCTION"
        quantitative = "GAP-ARITH-MORDELL-RAY-QUANTITATIVE-MATRIX-GENERATION"
        frobenius = "GAP-ARITH-MORDELL-RAY-FROBENIUS-ONLY-PAIRING-FORMULA"
        without_fixtures = self.graph.evaluate({finite: "stale"})
        for conclusion in (algorithm, endpoint):
            self.assertEqual(without_fixtures[conclusion]["state"], "proved")
        for stronger in (quantitative, frobenius):
            self.assertEqual(without_fixtures[stronger]["state"], "open")
        without_norms = self.graph.evaluate({norm_proof: "stale"})
        for conclusion in (algorithm, endpoint):
            self.assertEqual(without_norms[conclusion]["state"], "stale")

    def test_mordell_one_prime_realization_uses_joint_group_without_matrix_generation(self):
        realization = "ARITH-MORDELL-RAY-ONE-MOVING-PRIME-ARBITRARY-BLOCK"
        joint_group = "ARITH-MORDELL-RAY-JOINT-TAME-GOVERNING-GROUP"
        tame_variation = "ARITH-MORDELL-RAY-NORMALIZED-TAME-PAIRWISE-VARIATION"
        # The existence proof translates an unevaluated base block. Its written
        # MCT4 route must survive withdrawal of generators and finite matrices.
        without_computations = self.graph.evaluate({
            "ARITH-MORDELL-RAY-UNRESTRICTED-MATRIX-TERMINATION": "stale",
            "EVIDENCE-ARITH-MORDELL-RAY-PAIRING-EXACT": "stale",
            "EVIDENCE-ARITH-MORDELL-RAY-PAIRING-DIRECT-LOCAL": "stale",
            "EVIDENCE-ARITH-MORDELL-RAY-FULL-MATRIX-CERTIFICATES": "stale",
        })
        for conclusion in (tame_variation, joint_group, realization):
            self.assertEqual(without_computations[conclusion]["state"], "proved")
        for premise in (joint_group, tame_variation,
                        "EXT-CHEBOTAREV-NATURAL-FROBENIUS-DENSITY"):
            with self.subTest(premise=premise):
                withdrawn = self.graph.evaluate({premise: "stale"})
                self.assertEqual(withdrawn[realization]["state"], "stale")

    def test_mordell_point_controls_do_not_close_the_infinite_rank_one_route(self):
        controls = "EVIDENCE-ARITH-MORDELL-ONE-PRIME-POINT-CERTIFICATES"
        family = "ARITH-MORDELL-ONE-PRIME-QUADRATIC-POINT-FAMILY-AND-RANK-ONE-CONTROLS"
        structure = "ARITH-MORDELL-NONSINGULAR-BLOCK-THREE-PRIMARY-DICHOTOMY-AND-CORANK-ONE"
        goal = "GAP-ARITH-MORDELL-ONE-MOVING-PRIME-EXACT-RANK-ONE"
        prime_values = "GAP-ARITH-MORDELL-QUADRATIC-PRIME-VALUES-NONSINGULAR-FROBENIUS"
        converse = "HYP-ARITH-MORDELL-RAMIFIED-CM-THREE-CONVERSE"
        actual = self.graph.evaluate()
        self.assertEqual(actual[family]["state"], "proved")
        self.assertEqual(actual[structure]["state"], "proved")
        self.assertEqual(actual[prime_values]["state"], "open")
        # The accepted external converse resolves the former hypothesis; the
        # goal is closed by the corank-one route, not by the point controls.
        self.assertEqual(actual[converse]["state"], "proved")
        self.assertEqual(actual[goal]["state"], "proved")
        self.assertEqual(actual[goal]["assumptions"], [])
        without_points = self.graph.evaluate({controls: "stale"})
        self.assertEqual(without_points[family]["state"], "stale")
        self.assertEqual(without_points[structure]["state"], "proved")
        self.assertEqual(without_points[goal]["state"], "proved")
        without_converse = self.graph.evaluate({converse: "stale"})
        self.assertEqual(without_converse[goal]["state"], "conditional")
        self.assertEqual(without_converse[goal]["assumptions"],
                         ["HYP-ARITH-MORDELL-LOW-CORANK-EXACT-BSD"])
        prime_hypothesis = self.graph.evaluate({controls: "stale", prime_values: "proved"})
        point_route = next(r for r in prime_hypothesis[goal]["routes"]
                           if r["id"] == "MORDELL-QUADRATIC-PRIME-FROBENIUS-GATE-TO-INFINITE-EXACT-RANK-ONE")
        self.assertEqual(point_route["state"], "conditional")
        self.assertEqual(point_route["assumptions"], [prime_values])

    def test_primitive_leading_factor_route_does_not_assume_a_small_root(self):
        small_root_formula = "DIX-POLYNOMIAL-WEYL-SMALL-ROOT-FRACTIONAL-POWER-MATE"
        general_resultant = "DIX-POLYNOMIAL-WEYL-PRIMITIVE-LEADING-RESULTANT"
        general_exclusion = "DIX-POLYNOMIAL-WEYL-PRIMITIVE-LEADING-FACTOR-SINGLE-SMALL-ROOT"
        corner = "DIX-POLYNOMIAL-WEYL-CENTERED-CORNER-NONCOPRIME"
        # The new proof repeats the ordinary-point phase argument without a
        # small-root hypothesis; its general e=1 scope must survive that
        # specialized statement's withdrawal.
        without_special_case = self.graph.evaluate({small_root_formula: "stale"})
        for conclusion in (general_resultant, general_exclusion, corner):
            self.assertEqual(without_special_case[conclusion]["state"], "proved")
        without_general_proof = self.graph.evaluate({general_resultant: "stale"})
        for conclusion in (general_exclusion, corner):
            self.assertEqual(without_general_proof[conclusion]["state"], "stale")

    def test_weyl_order_twelve_bound_retains_the_previous_bound_on_withdrawal(self):
        new_bound = "DIX-POLYNOMIAL-WEYL-PROPER-ORDER-TWELVE-BOUND"
        old_bound = "DIX-POLYNOMIAL-WEYL-ORDER-EIGHT-GENERATION"
        actual = self.graph.evaluate()
        rows = {row["id"]: row for row in bounds_records(self.graph, actual)
                if row["id"] in (new_bound, old_bound)}
        self.assertEqual(rows[new_bound]["state"], "proved")
        self.assertEqual(rows[new_bound]["value"], 12)
        self.assertEqual(rows[old_bound]["value"], 10)
        self.assertEqual(rows[old_bound]["superseded_by"], new_bound)
        withdrawn = self.graph.evaluate({
            "DIX-POLYNOMIAL-WEYL-PRIMITIVE-LEADING-RESULTANT": "stale"})
        self.assertEqual(withdrawn[new_bound]["state"], "stale")
        self.assertEqual(withdrawn[old_bound]["state"], "proved")

    def test_wirtinger_verification_reaches_named_equalities_without_blocking_lift_bounds(self):
        equality_claims = (
            "MRC-ALL-CHARACTERISTIC-LIFTS-THM-PANEL",
            "MRC-FINAL-FIVE-DOUBLE-COVERS-SHARP-FOUR-THM-FIVE",
            "MRC-FINAL-FIVE-DOUBLE-COVERS-SHARP-FOUR-COROLLARY-2",
            "MRC-FOUR-PIECE-DOUBLE-COVERS-SHARP-FOUR-THM-KNOTS",
            "MRC-THREE-PIECE-DOUBLE-COVERS-SHARP-FOUR-THEOREM-1",
            "MRC-MUTATION-COMMON-DOUBLE-COVERS-THM-BLOCKS",
            "MRC-ORIGINAL-SIXTEEN-KNOWN-GRAPH-COVER-FAMILY-THM-FAMILY",
            "MRC-GENERAL-COVER-THM-TWENTYFOUR",
        )
        # The published upper-bound theorem is now cached and its coloring
        # definition checked. Revoking that input must still block equalities,
        # while leaving purely algebraic lower bounds available.
        actual = self.graph.evaluate(distinct_blockers=True)
        self.assertEqual(actual["EXT-WIRTINGER-BRIDGE"]["state"], "proved")
        scenario = self.graph.simulate({"EXT-WIRTINGER-BRIDGE": "stale"})
        for conclusion in equality_claims:
            with self.subTest(conclusion=conclusion):
                self.assertEqual(actual[conclusion]["state"], "proved")
                self.assertEqual(scenario["nodes"][conclusion]["state"], "stale")
        for lower_bound in ("MRC-ALL-CHARACTERISTIC-LIFTS-THM-FIELD",
                            "MRC-GENERAL-COVER-THM-GENERAL",
                            "MRC-RESTRICTED-CAPACITY-THM-SEVEN"):
            with self.subTest(lower_bound=lower_bound):
                self.assertEqual(actual[lower_bound]["state"], "proved")
                self.assertEqual(scenario["nodes"][lower_bound]["state"], "proved")

    def test_seven_sheet_data_cannot_be_bypassed_or_invalidate_uniform_bound(self):
        changed = deepcopy(self.data)
        source = next(n for n in changed["graph"]["nodes"]
                      if n["id"] == "SRC-MRC-SEVEN-SHEET-CERTIFICATES")
        for pin in source["sources"]:
            if pin["path"].endswith("seven_sheet_cover_inputs.json"):
                pin["sha256"] = "0" * 64
        graph = DependencyGraph(changed, ROOT, copy_data=False)
        states = graph.evaluate(distinct_blockers=True)
        self.assertEqual(states["MRC-SEVEN-SHEET-EXAMPLES"]["state"], "stale")
        self.assertEqual(states["MRC-GENERAL-COVER-THM-GENERAL"]["state"], "proved")
        self.assertEqual(states["MRC-RESTRICTED-CAPACITY-THM-SEVEN"]["state"], "proved")

    def test_twisted_family_import_does_not_underwrite_the_new_equalities(self):
        scenario = self.graph.simulate({"EXT-BBK-TWISTED-BRIDGE": "stale"})
        self.assertEqual(scenario["nodes"]["MRC-TWISTED-FAMILY-SCOPE"]["state"], "stale")
        self.assertEqual(scenario["nodes"]["MRC-SEVEN-SHEET-EXAMPLES"]["state"], "proved")
        self.assertEqual(scenario["nodes"]["MRC-FISHNET-AND-PLAT-SCOPE"]["state"], "proved")

    def test_generalized_sum_rank_import_is_separate_from_finite_exclusion(self):
        scenario = self.graph.simulate({"EXT-GRUSHKO": "stale"})
        self.assertEqual(scenario["nodes"]["MRC-NORMALIZED-COVER-ADDITIVITY"]["state"], "stale")
        self.assertEqual(scenario["nodes"]["MRC-NO-SHARP-FINITE-COXETER"]["state"], "proved")
        self.assertEqual(scenario["nodes"]["MRC-SEVEN-SHEET-EXAMPLES"]["state"], "proved")

    def test_scoped_family_exclusions_do_not_close_global_priority_or_mrc(self):
        actual = self.graph.evaluate(distinct_blockers=True)
        for result in ("MRC-FISHNET-AND-PLAT-SCOPE", "MRC-TWISTED-FAMILY-SCOPE",
                       "MRC-NO-SHARP-FINITE-COXETER", "MRC-NORMALIZED-COVER-ADDITIVITY"):
            self.assertEqual(actual[result]["state"], "proved")
        self.assertEqual(actual["GOAL-MRC"]["state"], "open")
        self.assertEqual(actual["GAP-MERIDIONAL-RANK-3"]["state"], "open")

    def test_canonical_coxeter_import_does_not_underwrite_field_obstruction_or_equality(self):
        actual = self.graph.evaluate(distinct_blockers=True)
        self.assertEqual(actual["MRC-NO-SHARP-COXETER"]["state"], "proved")
        self.assertEqual(actual["GAP-MRC-RATIONAL-REPLACEMENTS"]["state"], "proved")
        scenario = self.graph.simulate({"EXT-COXETER-CANONICAL": "stale"})
        for conclusion in ("MRC-NO-SHARP-COXETER", "MRC-UNIVERSAL-REFLECTION-COR-BBK"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "stale")
        for conclusion in ("MRC-UNIVERSAL-REFLECTION-THM-REFLECTION",
                           "MRC-SEVEN-SHEET-EXAMPLES", "MRC-GENERAL-COVER-THM-GENERAL"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")
        self.assertEqual(actual["GOAL-MRC"]["state"], "open")
        self.assertEqual(actual["GAP-MERIDIONAL-RANK-3"]["state"], "open")
        # The independent four-face topology argument still closes the narrow
        # replacement comparison when the Coxeter import is revoked.
        self.assertEqual(scenario["nodes"]["GAP-MRC-RATIONAL-REPLACEMENTS"]["state"], "proved")

    def test_optional_reflection_discovery_certificates_are_not_a_field_scope_premise(self):
        scenario = self.graph.simulate({"SRC-MRC-REFLECTION-ALGEBRA": "stale"})
        # The retained identities15 are useful independent controls; the direct
        # coefficient proof and exact diagram identity establish the theorem.
        self.assertEqual(scenario["nodes"]["MRC-NO-SHARP-COXETER"]["state"], "proved")
        scenario = self.graph.simulate({"SRC-MRC-REFLECTION-DIAGRAM": "stale"})
        self.assertEqual(scenario["nodes"]["MRC-NO-SHARP-COXETER"]["state"], "stale")
        self.assertEqual(scenario["nodes"]["MRC-UNIVERSAL-REFLECTION-LEM-SPAN"]["state"], "proved")

    def test_classical_filling_import_blocks_topology_but_not_coxeter_or_equalities(self):
        scenario = self.graph.simulate({"EXT-MARTELLI-M6-FILLINGS": "stale"})
        self.assertEqual(scenario["nodes"]["MRC-RATIONAL-REPLACEMENT-TOPOLOGY"]["state"], "stale")
        self.assertEqual(scenario["nodes"]["MRC-NO-SHARP-COXETER"]["state"], "proved")
        self.assertEqual(scenario["nodes"]["MRC-SEVEN-SHEET-EXAMPLES"]["state"], "proved")
        self.assertEqual(scenario["nodes"]["GAP-MRC-RATIONAL-REPLACEMENTS"]["state"], "proved")
        both = self.graph.simulate({"EXT-MARTELLI-M6-FILLINGS": "stale",
                                    "EXT-COXETER-CANONICAL": "stale"})
        self.assertEqual(both["nodes"]["GAP-MRC-RATIONAL-REPLACEMENTS"]["state"], "stale")

    def test_exterior_hyperbolicity_is_separate_from_cover_topology_and_reflections(self):
        scenario = self.graph.simulate({"EXT-MENASCO-ALTERNATING-HYPERBOLIC": "stale"})
        self.assertEqual(scenario["nodes"]["MRC-FOUR-ALTERNATING-HYPERBOLIC"]["state"], "stale")
        for conclusion in ("MRC-SEED-COVER-TOPOLOGY", "MRC-NO-SHARP-COXETER",
                           "MRC-RATIONAL-REPLACEMENT-TOPOLOGY", "MRC-SEVEN-SHEET-EXAMPLES"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_finite_affine_route_survives_cover_group_revocation(self):
        scenario = self.graph.simulate({"SRC-MRC-SEVEN-SHEET-CERTIFICATES": "stale"})
        for conclusion in ("MRC-TERNARY-AFFINE-QUOTIENTS",
                           "MRC-GENERAL-COVER-THM-TWENTYFOUR",
                           "MRC-RANK3-THM-RANK",
                           "MRC-REFLECTIVE-AUGMENTATION-THM-UPPER"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")
        # The older principal also asserts58 specific cover groups, so that
        # broader data claim cannot inherit just the alternative equalities.
        self.assertEqual(scenario["nodes"]["MRC-SEVEN-SHEET-EXAMPLES"]["state"], "stale")

    def test_affine_controls_are_separate_from_uniform_realization_and_old_covers(self):
        scenario = self.graph.simulate({"SRC-MRC-TERNARY-AFFINE-CONTROLS": "stale"})
        self.assertEqual(scenario["nodes"]["MRC-TERNARY-AFFINE-QUOTIENTS"]["state"], "stale")
        self.assertEqual(scenario["nodes"]["MRC-FINITE-AFFINE-COVER-REALIZATION"]["state"], "proved")
        self.assertEqual(scenario["nodes"]["MRC-SEVEN-SHEET-EXAMPLES"]["state"], "proved")
        scenario = self.graph.simulate({"SRC-MRC-TERNARY-AFFINE-DIAGRAMS": "stale"})
        self.assertEqual(scenario["nodes"]["MRC-TERNARY-AFFINE-THM-KNOTS"]["state"], "stale")
        self.assertEqual(scenario["nodes"]["MRC-TERNARY-AFFINE-THM-GROUP"]["state"], "proved")

    def test_ordinary_rank_import_is_not_a_meridional_or_augmentation_premise(self):
        scenario = self.graph.simulate({"EXT-SNAPPY332-CELL-AND-PD": "stale"})
        self.assertEqual(scenario["nodes"]["MRC-RANK3-LEM-UPPER"]["state"], "stale")
        for conclusion in ("MRC-TERNARY-AFFINE-QUOTIENTS",
                           "MRC-REFLECTIVE-AUGMENTATION-GAP",
                           "MRC-NO-SHARP-COXETER"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_deck_character_argument_does_not_import_cord_identification(self):
        scenario = self.graph.simulate({"EXT-CORNWELL-REFLECTIVE-CORD-PRESENTATION": "stale"})
        self.assertEqual(scenario["nodes"]["MRC-REFLECTIVE-AUGMENTATION-THM-UPPER"]["state"], "stale")
        self.assertEqual(scenario["nodes"]["MRC-REFLECTIVE-AUGMENTATION-THM-DECK"]["state"], "proved")
        self.assertEqual(scenario["nodes"]["MRC-TERNARY-AFFINE-QUOTIENTS"]["state"], "proved")

    def test_a6_equalities_do_not_import_the_cover_family_exclusion(self):
        scenario = self.graph.simulate({"SRC-MRC-A6-TOPOLOGY-CERTIFICATES": "stale"})
        self.assertEqual(scenario["nodes"]["MRC-A6-COVER-TOPOLOGY"]["state"], "stale")
        for conclusion in ("MRC-A6-AFFINE-EXAMPLES", "MRC-SIXTY-EIGHT-NAMED-EQUALITIES",
                           "MRC-A6-AFFINE-THM-GROUPS", "MRC-UNIVERSAL-REFLECTION-THM-A6EIGHT"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_a6_class_rank_is_separate_from_geometric_bridge_import(self):
        scenario = self.graph.simulate({"EXT-WIRTINGER-BRIDGE": "stale"})
        self.assertEqual(scenario["nodes"]["MRC-A6-AFFINE-THM-SHARP"]["state"], "stale")
        for conclusion in ("MRC-A6-AFFINE-LEM-QUOTIENT", "MRC-A6-AFFINE-THM-GROUPS",
                           "MRC-TERNARY-AFFINE-THM-ALLPRIMES"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_uniform_integral_control_is_not_a_named_knot_premise(self):
        scenario = self.graph.simulate({"SRC-MRC-UNIFORM-AFFINE-CERTIFICATES": "stale"})
        self.assertEqual(scenario["nodes"]["MRC-TERNARY-AFFINE-THM-ALLPRIMES"]["state"], "stale")
        for conclusion in ("MRC-TERNARY-AFFINE-THM-KNOTS", "MRC-A6-AFFINE-EXAMPLES",
                           "MRC-SIXTY-EIGHT-NAMED-EQUALITIES"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_kch_correspondence_only_underwrites_the_augmentation_consequence(self):
        scenario = self.graph.simulate({"EXT-CORNWELL-KCH-AUGMENTATION-CORRESPONDENCE": "stale"})
        self.assertEqual(scenario["nodes"]["MRC-INVOLUTORY-KCH-COR-AUGMENTATION"]["state"], "stale")
        for conclusion in ("MRC-INVOLUTORY-KCH-THM-SIXTEEN", "MRC-NO-SHARP-COXETER",
                           "MRC-A7-BINARY-EXAMPLES"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_generic_kch_correspondence_only_supports_augmentation_outputs(self):
        scenario = self.graph.simulate({"EXT-CORNWELL-KCH-AUGMENTATION-CORRESPONDENCE": "stale"})
        self.assertEqual(scenario["nodes"]["MRC-GENERIC-KCH-THM-GENERIC"]["state"], "proved")
        for conclusion in ("MRC-GENERIC-KCH-COR-AUGMENTATION", "MRC-GENERIC-KCH-COR-GAP",
                           "MRC-GENERIC-KCH-COR-SUMS"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "stale")
        self.assertEqual(scenario["nodes"]["MRC-INVOLUTION-SUMS-SHARP-FAMILIES"]["state"], "proved")

    def test_generic_augmentation_upper_does_not_require_positive_attainment(self):
        scenario = self.graph.simulate({"MRC-REFLECTIVE-AUGMENTATION-THM-POSITIVE": "stale"})
        for conclusion in ("MRC-GENERIC-KCH-THM-GENERIC", "MRC-GENERIC-KCH-COR-AUGMENTATION"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")
        for conclusion in ("MRC-GENERIC-KCH-COR-GAP", "MRC-GENERIC-KCH-COR-SUMS"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "stale")

    def test_augmentation_sum_import_is_separate_from_seed_and_cover_sums(self):
        scenario = self.graph.simulate({"EXT-CORNWELL-AUGMENTATION-SUM": "stale"})
        self.assertEqual(scenario["nodes"]["MRC-GENERIC-KCH-COR-SUMS"]["state"], "stale")
        for conclusion in ("MRC-GENERIC-KCH-COR-GAP", "MRC-GENERIC-KCH-COR-AUGMENTATION",
                           "MRC-INVOLUTION-SUMS-SHARP-FAMILIES"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_generic_sixteen_upper_is_independent_of_new_a6_attainment(self):
        scenario = self.graph.simulate({"SRC-MRC-A6-RANK-THREE-CERTIFICATES": "stale"})
        for conclusion in ("MRC-GENERIC-KCH-EXT-THM-ALL16", "MRC-GENERIC-KCH-EXT-COR-SEMISIMPLE",
                           "MRC-FINITE-COMPLEX-COR-KNOTS", "MRC-GENERIC-KCH-EXT-COR-AUGMENTATION"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")
        for conclusion in ("MRC-A6-RANK-THREE-THM-ATTAINMENT", "MRC-GENERIC-KCH-EXT-COR-GAP",
                           "MRC-GENERIC-KCH-EXT-COR-SUMS"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "stale")

    def test_generic_sixteen_group_bounds_do_not_need_augmentation_correspondence(self):
        scenario = self.graph.simulate({"EXT-CORNWELL-KCH-AUGMENTATION-CORRESPONDENCE": "stale"})
        for conclusion in ("MRC-GENERIC-KCH-EXT-THM-ALL16", "MRC-GENERIC-KCH-EXT-COR-SEMISIMPLE",
                           "MRC-FINITE-COMPLEX-COR-KNOTS", "MRC-A6-RANK-THREE-COR-REFLECTIVE"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")
        for conclusion in ("MRC-GENERIC-KCH-EXT-COR-AUGMENTATION", "MRC-GENERIC-KCH-EXT-COR-GAP",
                           "MRC-A6-RANK-THREE-COR-AUGMENTATION"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "stale")

    def test_finite_reflection_class_reduction_does_not_import_classification(self):
        scenario = self.graph.simulate({"EXT-SHEPHARD-TODD-LOW-RANK-GENERATION": "stale"})
        for conclusion in ("MRC-FINITE-COMPLEX-LEM-CLASS", "MRC-GENERIC-KCH-EXT-THM-ALL16",
                           "MRC-GENERIC-KCH-EXT-COR-SEMISIMPLE"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")
        self.assertEqual(scenario["nodes"]["MRC-FINITE-COMPLEX-THM-LOWRANK"]["state"], "stale")
        # The new global capacity proof is a second route to the knot bound.
        self.assertEqual(scenario["nodes"]["MRC-FINITE-COMPLEX-COR-KNOTS"]["state"], "proved")

    def test_reduced_core_is_a_separate_premise_of_both_generic_proofs(self):
        scenario = self.graph.simulate({"MRC-GENERIC-KCH-CORE-373": "stale"})
        for conclusion in ("MRC-GENERIC-KCH-THM-GENERIC", "MRC-GENERIC-KCH-EXT-LEM-CORES",
                           "MRC-GENERIC-KCH-EXT-THM-ALL16"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "stale")
        for conclusion in ("MRC-A6-RANK-THREE-THM-ATTAINMENT", "MRC-FINITE-COMPLEX-THM-LOWRANK"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_same_parameter_trefoil_input_only_blocks_augmentation_sum_families(self):
        scenario = self.graph.simulate({"MRC-TREFOIL-MINUS-ONE-AUGMENTATION": "stale"})
        for conclusion in ("MRC-GENERIC-KCH-COR-SUMS", "MRC-GENERIC-KCH-EXT-COR-SUMS"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "stale")
        for conclusion in ("MRC-GENERIC-KCH-EXT-COR-GAP", "MRC-INVOLUTION-SUMS-SHARP-FAMILIES"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_finite_complex_knot_application_is_separate_from_class_theorem(self):
        scenario = self.graph.simulate({"MRC-GENERIC-KCH-EXT-COR-SEMISIMPLE": "stale"})
        self.assertEqual(scenario["nodes"]["MRC-FINITE-COMPLEX-COR-KNOTS"]["state"], "proved")
        both = self.graph.simulate({"MRC-GENERIC-KCH-EXT-COR-SEMISIMPLE": "stale",
                                    "MRC-COMPLEX-DOMINATION-LEM-CAPACITY": "stale"})
        self.assertEqual(both["nodes"]["MRC-FINITE-COMPLEX-COR-KNOTS"]["state"], "stale")
        for conclusion in ("MRC-FINITE-COMPLEX-THM-LOWRANK", "MRC-GENERIC-KCH-EXT-THM-ALL16",
                           "MRC-A6-RANK-THREE-COR-AUGMENTATION"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_paired_span_and_form_bounds_do_not_require_irreducibility_consequence(self):
        scenario = self.graph.simulate({"MRC-GENERIC-KCH-EXT-THM-ALL16": "stale"})
        for conclusion in ("MRC-GENERIC-KCH-EXT-THM-PAIREDSPANS", "MRC-GENERIC-KCH-EXT-COR-FORMS"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")
        for conclusion in ("MRC-GENERIC-KCH-EXT-COR-SEMISIMPLE", "MRC-GENERIC-KCH-EXT-COR-AUGMENTATION"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "stale")

    def test_paired_span_revocation_does_not_revoke_positive_augmentation_witnesses(self):
        scenario = self.graph.simulate({"MRC-GENERIC-KCH-EXT-THM-PAIREDSPANS": "stale"})
        self.assertEqual(scenario["nodes"]["MRC-GENERIC-KCH-EXT-COR-FORMS"]["state"], "stale")
        self.assertEqual(scenario["nodes"]["MRC-A6-RANK-THREE-THM-ATTAINMENT"]["state"], "proved")

    def test_simple_a8_route_preserves_numeric_twentyfour_without_old_affine_or_cover_data(self):
        scenario = self.graph.simulate({"SRC-MRC-TERNARY-AFFINE-CONTROLS": "stale",
                                       "SRC-MRC-SEVEN-SHEET-CERTIFICATES": "stale"})
        for conclusion in ("MRC-A8-THM-SHARP", "MRC-GENERAL-COVER-THM-TWENTYFOUR"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")
        self.assertEqual(scenario["nodes"]["MRC-SEVEN-SHEET-EXAMPLES"]["state"], "stale")

    def test_simple_a8_group_bound_is_separate_from_bridge_import(self):
        scenario = self.graph.simulate({"EXT-WIRTINGER-BRIDGE": "stale"})
        self.assertEqual(scenario["nodes"]["MRC-A8-THM-SHARP"]["state"], "stale")
        self.assertEqual(scenario["nodes"]["MRC-A8-THM-GROUP"]["state"], "proved")
        scenario = self.graph.simulate({"SRC-MRC-A8-CERTIFICATES": "stale"})
        self.assertEqual(scenario["nodes"]["MRC-A8-LEM-TRANSITIVE"]["state"], "proved")
        self.assertEqual(scenario["nodes"]["MRC-GENERAL-COVER-THM-TWENTYFOUR"]["state"], "proved")

    def test_g31_explicit_group_proof_is_separate_from_its_published_name(self):
        scenario = self.graph.simulate({"EXT-KONISHI-MINABE-G31-MODEL": "stale"})
        for conclusion in ("MRC-G31-THM-QUOTIENT", "MRC-G31-COR-CLASSRANK", "MRC-G31-COR-DOMINANCE"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")
        self.assertEqual(scenario["nodes"]["MRC-G31-ROUTE-DOMINATED"]["state"], "stale")

    def test_g31_augmentation_import_is_separate_from_group_class_bound(self):
        scenario = self.graph.simulate({"EXT-CORNWELL-KCH-AUGMENTATION-CORRESPONDENCE": "stale"})
        for conclusion in ("MRC-G31-THM-QUOTIENT", "MRC-G31-COR-CLASSRANK", "MRC-A8-THM-GROUP"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")
        self.assertEqual(scenario["nodes"]["MRC-G31-COR-DOMINANCE"]["state"], "stale")

    def test_new17_analytic_import_is_not_a_finite_or_crossing_premise(self):
        scenario = self.graph.simulate({"EXT-NEW17-KRAWCZYK-INTERVAL": "stale"})
        for conclusion in ("MRC-NEW17-THM-HYPERBOLIC", "MRC-NEW17-CLOSED-REPRESENTATION-VOLUME",
                           "MRC-NEW17-THM-NONGRAPH"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "stale")
        for conclusion in ("MRC-NEW17-THM-SHARP", "MRC-NEW17-ALEXANDER", "MRC-NEW17-THM-CROSSING",
                           "MRC-NEW17-COR-TREFOILS", "MRC-NEW17-REFLECTION-COR-COXETER"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_new17_actual_cover_and_cusped_hyperbolicity_are_separate(self):
        scenario = self.graph.simulate({"EXT-NEW17-COVER-PERIPHERAL": "stale"})
        for conclusion in ("MRC-NEW17-ACTUAL-DOUBLE-COVER", "MRC-NEW17-THM-NONGRAPH"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "stale")
        for conclusion in ("MRC-NEW17-THM-HYPERBOLIC", "MRC-NEW17-THM-SHARP",
                           "MRC-NEW17-COR-TREFOILS"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_new17_graph_volume_vanishing_has_an_independent_all_parameter_route(self):
        scenario = self.graph.simulate({"EXT-LTY-GRAPH-REPRESENTATION-VOLUME": "stale"})
        for conclusion in ("MRC-NEW17-THM-NONGRAPH", "MRC-ALL-COVERS-THM-ALLCOVERS",
                           "MRC-NEW17-CLOSED-REPRESENTATION-VOLUME", "MRC-NEW17-THM-HYPERBOLIC",
                           "MRC-NEW17-THM-SHARP", "MRC-NEW17-REFLECTION-COR-COXETER"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")
        both = self.graph.simulate({"EXT-LTY-GRAPH-REPRESENTATION-VOLUME": "stale",
                                    "MRC-ALL-COVERS-ALL-NONGRAPH": "stale"})
        self.assertEqual(both["nodes"]["MRC-NEW17-THM-NONGRAPH"]["state"], "stale")

    def test_new17_yamada_only_supplies_the_crossing_minimality_route(self):
        scenario = self.graph.simulate({"EXT-YAMADA-SEIFERT-BRAID": "stale"})
        self.assertEqual(scenario["nodes"]["MRC-NEW17-THM-CROSSING"]["state"], "stale")
        for conclusion in ("MRC-NEW17-ALEXANDER", "MRC-NEW17-THM-SHARP", "MRC-NEW17-COR-TREFOILS",
                           "MRC-NEW17-THM-NONGRAPH"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_new17_universal_certificate_does_not_underwrite_numeric_or_topology_proofs(self):
        scenario = self.graph.simulate({"SRC-MRC-NEW17-REFLECTION-CERTIFICATES": "stale"})
        for conclusion in ("MRC-NEW17-REFLECTION-COR-COXETER", "MRC-NEW17-REFLECTION-COR-SUMS"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "stale")
        for conclusion in ("MRC-NEW17-THM-SHARP", "MRC-NEW17-THM-CROSSING", "MRC-NEW17-THM-HYPERBOLIC",
                           "MRC-NEW17-THM-NONGRAPH", "MRC-NEW17-COR-TREFOILS"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_new17_sum_cover_bound_is_separate_from_coxeter_sum_obstruction(self):
        scenario = self.graph.simulate({"MRC-GENERAL-COVER-THM-GENERAL": "stale"})
        self.assertEqual(scenario["nodes"]["MRC-NEW17-COR-TREFOILS"]["state"], "stale")
        for conclusion in ("MRC-NEW17-REFLECTION-COR-SUMS", "MRC-NEW17-THM-SHARP",
                           "MRC-NEW17-THM-NONGRAPH"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_new17_symmetric_augmentation_comparison_does_not_underwrite_coxeter_or_mr(self):
        scenario = self.graph.simulate({"EXT-CORNWELL-MAXIMAL-BRAID": "stale"})
        self.assertEqual(scenario["nodes"]["MRC-NEW17-FAMILY-COR-SYMMETRIC"]["state"], "stale")
        for conclusion in ("MRC-NEW17-REFLECTION-COR-COXETER", "MRC-NEW17-THM-SHARP",
                           "MRC-NEW17-FAMILY-PROP-RASMUSSEN"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_new17_abe_formula_is_separate_from_meridional_and_coxeter_bounds(self):
        scenario = self.graph.simulate({"EXT-ABE-HOMOGENEOUS-RASMUSSEN": "stale"})
        self.assertEqual(scenario["nodes"]["MRC-NEW17-FAMILY-PROP-RASMUSSEN"]["state"], "stale")
        for conclusion in ("MRC-NEW17-THM-SHARP", "MRC-NEW17-REFLECTION-COR-COXETER",
                           "MRC-NEW17-FAMILY-PROP-COXETERFAMILIES"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_new17_comparison_imports_both_seed_and_sum_coxeter_bounds(self):
        scenario = self.graph.simulate({"MRC-NEW17-REFLECTION-COR-SUMS": "stale"})
        self.assertEqual(scenario["nodes"]["MRC-NEW17-COR-COMPARISON"]["state"], "stale")
        for conclusion in ("MRC-NEW17-REFLECTION-COR-COXETER", "MRC-NEW17-COR-TREFOILS",
                           "MRC-NEW17-THM-SHARP"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_new17_generic_upper_uses_only_the_independent_392_core(self):
        scenario = self.graph.simulate({"MRC-GENERIC-KCH-CORE-373": "stale"})
        self.assertEqual(scenario["nodes"]["MRC-GENERIC-KCH-EXT-LEM-CORES"]["state"], "stale")
        for conclusion in ("MRC-GENERIC-KCH-CORE-392", "MRC-NEW17-GENERIC-THM-PAIREDSPANS",
                           "MRC-NEW17-GENERIC-COR-AUGMENTATION", "MRC-NEW17-GENERIC-EXACT-AUGMENTATION"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_new17_392_revocation_preserves_independent_positive_and_symmetric_proofs(self):
        scenario = self.graph.simulate({"MRC-GENERIC-KCH-CORE-392": "stale"})
        for conclusion in ("MRC-NEW17-GENERIC-THM-PAIREDSPANS", "MRC-NEW17-GENERIC-COR-AUGMENTATION"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "stale")
        for conclusion in ("MRC-NEW17-GENERIC-THM-ATTAINMENT", "MRC-NEW17-GENERIC-POSITIVE-CLASS",
                           "MRC-NEW17-REFLECTION-COR-COXETER", "MRC-NEW17-THM-SHARP"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_new17_augmentation_import_is_not_a_representation_or_finite_class_premise(self):
        scenario = self.graph.simulate({"EXT-CORNWELL-KCH-AUGMENTATION-CORRESPONDENCE": "stale"})
        for conclusion in ("MRC-NEW17-GENERIC-THM-PAIREDSPANS", "MRC-NEW17-GENERIC-COR-FORMS",
                           "MRC-NEW17-GENERIC-COR-FINITECLASS", "MRC-NEW17-GENERIC-THM-ATTAINMENT",
                           "MRC-NEW17-GENERIC-COR-FINITEATTAINMENT", "MRC-NEW17-COR-TREFOILS"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")
        for conclusion in ("MRC-NEW17-GENERIC-COR-AUGMENTATION", "MRC-NEW17-GENERIC-EXACT-AUGMENTATION",
                           "MRC-NEW17-GENERIC-COR-GAP", "MRC-NEW17-GENERIC-AUGMENTATION-SUMS"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "stale")

    def test_new17_generic_upper_does_not_require_positive_attainment(self):
        scenario = self.graph.simulate({"MRC-NEW17-GENERIC-THM-ATTAINMENT": "stale"})
        for conclusion in ("MRC-NEW17-GENERIC-THM-PAIREDSPANS", "MRC-NEW17-GENERIC-COR-AUGMENTATION",
                           "MRC-NEW17-GENERIC-COR-FINITECLASS"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")
        for conclusion in ("MRC-NEW17-GENERIC-EXACT-AUGMENTATION", "MRC-NEW17-GENERIC-COR-GAP",
                           "MRC-NEW17-GENERIC-AUGMENTATION-SUMS"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "stale")

    def test_new17_augmentation_sum_is_separate_from_meridional_cover_sums(self):
        scenario = self.graph.simulate({"EXT-CORNWELL-AUGMENTATION-SUM": "stale"})
        self.assertEqual(scenario["nodes"]["MRC-NEW17-GENERIC-AUGMENTATION-SUMS"]["state"], "stale")
        for conclusion in ("MRC-NEW17-GENERIC-EXACT-AUGMENTATION", "MRC-NEW17-COR-TREFOILS"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")
        scenario = self.graph.simulate({"MRC-NEW17-THM-SHARP": "stale"})
        for conclusion in ("MRC-NEW17-GENERIC-EXACT-AUGMENTATION", "MRC-NEW17-GENERIC-AUGMENTATION-SUMS"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")
        self.assertEqual(scenario["nodes"]["MRC-NEW17-GENERIC-COR-SUMS"]["state"], "stale")

    def test_new17_finite_class_attainment_is_separate_from_the_classification_upper(self):
        scenario = self.graph.simulate({"MRC-FINITE-COMPLEX-THM-LOWRANK": "stale"})
        for conclusion in ("MRC-NEW17-GENERIC-COR-FINITECLASS", "MRC-NEW17-GENERIC-COR-FINITEATTAINMENT"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")
        scenario = self.graph.simulate({"MRC-FINITE-COMPLEX-THM-LOWRANK": "stale",
                                       "MRC-COMPLEX-DOMINATION-LEM-CAPACITY": "stale"})
        for conclusion in ("MRC-NEW17-GENERIC-COR-FINITECLASS", "MRC-NEW17-GENERIC-COR-FINITEATTAINMENT"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "stale")
        for conclusion in ("MRC-NEW17-GENERIC-POSITIVE-CLASS", "MRC-NEW17-GENERIC-THM-ATTAINMENT",
                           "MRC-NEW17-GENERIC-EXACT-AUGMENTATION"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_global_complex_capacity_is_separate_from_augmentation_conversion(self):
        scenario = self.graph.simulate({"EXT-CORNWELL-KCH-AUGMENTATION-CORRESPONDENCE": "stale"})
        for conclusion in ("MRC-COMPLEX-DOMINATION-LEM-CAPACITY", "MRC-COMPLEX-DOMINATION-COR-FINITECAPACITY",
                           "MRC-COMPLEX-DOMINATION-LEM-ADJOINT"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")
        for conclusion in ("MRC-COMPLEX-DOMINATION-THM-DOMINATION", "MRC-COMPLEX-DOMINATION-COR-KNOTS"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "stale")

    def test_global_complex_theorem_has_no_specific_new17_premise(self):
        scenario = self.graph.simulate({"MRC-NEW17-GENERIC-EXACT-AUGMENTATION": "stale"})
        for conclusion in ("MRC-COMPLEX-DOMINATION-LEM-CAPACITY", "MRC-COMPLEX-DOMINATION-THM-DOMINATION",
                           "MRC-COMPLEX-DOMINATION-COR-FINITECAPACITY"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")
        self.assertEqual(scenario["nodes"]["MRC-COMPLEX-DOMINATION-COR-KNOTS"]["state"], "stale")

    def test_global_complex_classification_import_does_not_underwrite_adjoint_algebra(self):
        scenario = self.graph.simulate({"EXT-ST54-GLOBAL-GENERATION": "stale"})
        for conclusion in ("MRC-COMPLEX-DOMINATION-LEM-ACTIVE", "MRC-COMPLEX-DOMINATION-LEM-DETERMINANT",
                           "MRC-COMPLEX-DOMINATION-LEM-ADJOINT", "MRC-NEW17-GENERIC-POSITIVE-CLASS"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")
        self.assertEqual(scenario["nodes"]["MRC-COMPLEX-DOMINATION-LEM-CAPACITY"]["state"], "stale")

    def test_global_complex_capacity_needs_the_exceptional_group_quotient(self):
        scenario = self.graph.simulate({"MRC-G31-THM-QUOTIENT": "stale"})
        for conclusion in ("MRC-COMPLEX-DOMINATION-LEM-CAPACITY", "MRC-COMPLEX-DOMINATION-THM-DOMINATION"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "stale")
        for conclusion in ("MRC-COMPLEX-DOMINATION-LEM-ADJOINT", "MRC-NEW17-GENERIC-COR-FINITECLASS",
                           "MRC-NEW17-THM-SHARP"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_global_capacity_and_lowrank_routes_fail_independently(self):
        scenario = self.graph.simulate({"MRC-FINITE-COMPLEX-THM-LOWRANK": "stale"})
        for conclusion in ("MRC-FINITE-COMPLEX-COR-KNOTS", "MRC-NEW17-GENERIC-COR-FINITECLASS"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")
        scenario = self.graph.simulate({"MRC-COMPLEX-DOMINATION-LEM-CAPACITY": "stale"})
        for conclusion in ("MRC-FINITE-COMPLEX-COR-KNOTS", "MRC-NEW17-GENERIC-COR-FINITECLASS"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")
        scenario = self.graph.simulate({"MRC-COMPLEX-DOMINATION-LEM-CAPACITY": "stale",
                                       "MRC-FINITE-COMPLEX-THM-LOWRANK": "stale"})
        for conclusion in ("MRC-FINITE-COMPLEX-COR-KNOTS", "MRC-NEW17-GENERIC-COR-FINITECLASS"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "stale")

    def test_rank_one_quotient_reduction_is_independent_of_the_finite_panel(self):
        scenario = self.graph.simulate({"SRC-MRC-RANKONE-BINARY-CERTIFICATES": "stale"})
        self.assertEqual(scenario["nodes"]["MRC-RANKONE-BINARY-LEM-REDUCTION"]["state"], "proved")
        self.assertEqual(scenario["nodes"]["MRC-RANKONE-BINARY-COR-BOUNDARY"]["state"], "stale")
        self.assertEqual(scenario["nodes"]["MRC-A7-BINARY-EXAMPLES"]["state"], "proved")

    def test_projective_numeric_bound_is_separate_from_known_family_membership(self):
        scenario = self.graph.simulate({"MRC-GENERAL-COVER-THM-GENERAL": "stale"})
        self.assertEqual(scenario["nodes"]["MRC-SL3-PROJECTIVE-THM-EQUALITIES"]["state"], "stale")
        for conclusion in ("MRC-SL3-PROJECTIVE-THM-GRAPH", "MRC-SL3-PROJECTIVE-COR-KNOWN",
                           "MRC-A7-BINARY-EXAMPLES", "MRC-INVOLUTORY-KCH-THM-SIXTEEN"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_finite_lifts_are_separate_from_augmentation_conversion(self):
        scenario = self.graph.simulate({"EXT-CORNWELL-KCH-AUGMENTATION-CORRESPONDENCE": "stale"})
        for conclusion in ("MRC-FINITE-LIFTS-LEM-UNIQUE", "MRC-FINITE-LIFTS-LEM-CLASS",
                           "MRC-FINITE-LIFTS-THM-LIFTS", "MRC-FINITE-LIFTS-FORTY-EIGHT-POSITIVE"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")
        self.assertEqual(scenario["nodes"]["MRC-FINITE-LIFTS-COR-SIXTEEN"]["state"], "stale")

    def test_finite_lift_lower_bounds_do_not_require_generic_upper(self):
        scenario = self.graph.simulate({"MRC-GENERIC-KCH-EXT-THM-ALL16": "stale"})
        self.assertEqual(scenario["nodes"]["MRC-FINITE-LIFTS-FORTY-EIGHT-POSITIVE"]["state"], "proved")
        self.assertEqual(scenario["nodes"]["MRC-FINITE-LIFTS-COR-SIXTEEN"]["state"], "stale")

    def test_prime_family_visual_primeness_is_separate_from_sharp_group_bound(self):
        scenario = self.graph.simulate({"EXT-FLO-HOMOGENEOUS-VISUAL-PRIMENESS": "stale"})
        for conclusion in ("MRC-PRIME-GAP-PRIMENESS", "MRC-ALT-PRIME-PRIMENESS"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "stale")
        for conclusion in ("MRC-PRIME-GAP-SHARP", "MRC-PRIME-GAP-THM-PAIRED",
                           "MRC-PRIME-GAP-AUGMENTATION", "MRC-ALT-PRIME-SHARP",
                           "MRC-ALT-PRIME-COR-SUMS"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_prime_family_crossing_minimality_is_separate_from_mr_and_primeness(self):
        scenario = self.graph.simulate({"EXT-YAMADA-SEIFERT-BRAID": "stale"})
        for conclusion in ("MRC-PRIME-GAP-CROSSING", "MRC-ALT-PRIME-CROSSING"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "stale")
        for conclusion in ("MRC-PRIME-GAP-SHARP", "MRC-PRIME-GAP-PRIMENESS",
                           "MRC-PRIME-GAP-LEM-ALEXANDER", "MRC-ALT-PRIME-SHARP"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_uniform_prime_gap_uses_only_the_independent_392_core(self):
        scenario = self.graph.simulate({"MRC-GENERIC-KCH-CORE-373": "stale"})
        self.assertEqual(scenario["nodes"]["MRC-PRIME-GAP-THM-PAIRED"]["state"], "proved")
        scenario = self.graph.simulate({"MRC-GENERIC-KCH-CORE-392": "stale"})
        for conclusion in ("MRC-PRIME-GAP-THM-PAIRED", "MRC-PRIME-GAP-AUGMENTATION",
                           "MRC-PRIME-GAP-COR-COXETER", "MRC-PRIME-GAP-FINITECLASS"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "stale")
        for conclusion in ("MRC-PRIME-GAP-SHARP", "MRC-PRIME-GAP-POSITIVE",
                           "MRC-PRIME-GAP-LEM-LIFT", "MRC-ALT-PRIME-THM-FAMILY"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_singular_gram_extension_is_an_essential_separate_coxeter_premise(self):
        scenario = self.graph.simulate({"MRC-PRIME-GAP-LEM-LIFT": "stale"})
        self.assertEqual(scenario["nodes"]["MRC-PRIME-GAP-COR-COXETER"]["state"], "stale")
        for conclusion in ("MRC-PRIME-GAP-AUGMENTATION", "MRC-PRIME-GAP-FINITECLASS",
                           "MRC-PRIME-GAP-SHARP", "MRC-NEW17-REFLECTION-COR-COXETER"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_prime_family_finite_class_bound_has_a_pure_group_capacity_route(self):
        scenario = self.graph.simulate({"EXT-CORNWELL-KCH-AUGMENTATION-CORRESPONDENCE": "stale"})
        self.assertEqual(scenario["nodes"]["MRC-PRIME-GAP-AUGMENTATION"]["state"], "stale")
        for conclusion in ("MRC-PRIME-GAP-FINITECLASS", "MRC-PRIME-GAP-COR-COXETER",
                           "MRC-PRIME-GAP-POSITIVE", "MRC-ALT-PRIME-THM-FAMILY"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_uniform_prime_sum_numeric_equality_has_an_independent_simple_target_route(self):
        scenario = self.graph.simulate({"MRC-GENERAL-COVER-THM-GENERAL": "stale"})
        self.assertEqual(scenario["nodes"]["MRC-PRIME-GAP-SUM-MERIDIONAL"]["state"], "stale")
        for conclusion in ("MRC-ALT-PRIME-UNIFORM-TWIST-SUMS", "MRC-PRIME-GAP-COR-SUMS",
                           "MRC-ALT-PRIME-COR-SUMS"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_general_a8_seed_sum_method_does_not_require_prime_or_genus_imports(self):
        scenario = self.graph.simulate({"EXT-FLO-HOMOGENEOUS-VISUAL-PRIMENESS": "stale",
                                       "EXT-CROMWELL-HOMOGENEOUS-GENUS": "stale",
                                       "EXT-YAMADA-SEIFERT-BRAID": "stale"})
        for conclusion in ("MRC-ALT-PRIME-COR-SUMS", "MRC-ALT-PRIME-THM-TARGETS"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")
        self.assertEqual(scenario["nodes"]["MRC-ALT-PRIME-THM-FAMILY"]["state"], "stale")

    def test_alternating_target_written_ordinary_argument_is_separate_from_literal_controls(self):
        scenario = self.graph.simulate({"SRC-MRC-ALT-PRIME-CERTIFICATES": "stale"})
        for conclusion in ("MRC-ALT-PRIME-LEM-ORDINARY", "MRC-ALT-PRIME-LEM-SEESAWS",
                           "MRC-PRIME-GAP-SHARP"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")
        for conclusion in ("MRC-ALT-PRIME-THM-TARGETS", "MRC-ALT-PRIME-LEM-CLOSURE"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "stale")

    def test_cofinite_topology_has_an_independent_all_parameter_route(self):
        scenario = self.graph.simulate({"EXT-BC-ONE-BOUNDARY-NONGRAPH-FILLING": "stale"})
        for conclusion in ("MRC-COFINITE-LEM-PERSISTENCE", "MRC-COFINITE-THM-ONEFILLING"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "stale")
        for conclusion in ("MRC-COFINITE-THM-COFINITE", "MRC-COFINITE-LEM-TANGLE",
                           "MRC-COFINITE-SPHERE-VOLUME-ADDITIVITY", "MRC-COFINITE-LEM-SUMVOLUME",
                           "MRC-PRIME-GAP-THM-MAIN", "MRC-ALL-COVERS-THM-ALLCOVERS"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")
        both = self.graph.simulate({"EXT-BC-ONE-BOUNDARY-NONGRAPH-FILLING": "stale",
                                    "MRC-ALL-COVERS-ALL-NONGRAPH": "stale"})
        self.assertEqual(both["nodes"]["MRC-COFINITE-THM-COFINITE"]["state"], "stale")

    def test_cofinite_initial_volume_is_not_a_general_or_all_parameter_topology_premise(self):
        scenario = self.graph.simulate({"MRC-NEW17-CLOSED-REPRESENTATION-VOLUME": "stale"})
        for conclusion in ("MRC-NEW17-CLOSED-REPRESENTATION-VOLUME", "MRC-COFINITE-LEM-SUMVOLUME"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "stale")
        for conclusion in ("MRC-NEW17-THM-NONGRAPH", "MRC-COFINITE-THM-COFINITE",
                           "MRC-COFINITE-LEM-PERSISTENCE", "MRC-COFINITE-THM-ONEFILLING",
                           "MRC-COFINITE-GRAPH-TYPE-VOLUME-ZERO", "MRC-PRIME-GAP-THM-MAIN",
                           "MRC-ALL-COVERS-THM-ALLCOVERS"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")
        both = self.graph.simulate({"MRC-NEW17-CLOSED-REPRESENTATION-VOLUME": "stale",
                                    "MRC-ALL-COVERS-ALL-NONGRAPH": "stale"})
        for conclusion in ("MRC-NEW17-THM-NONGRAPH", "MRC-COFINITE-THM-COFINITE"):
            self.assertEqual(both["nodes"][conclusion]["state"], "stale")

    def test_cofinite_topology_is_separate_from_augmentation_gap_consequences(self):
        scenario = self.graph.simulate({"EXT-CORNWELL-KCH-AUGMENTATION-CORRESPONDENCE": "stale"})
        for conclusion in ("MRC-COFINITE-THM-COFINITE", "MRC-COFINITE-TREFOIL-TOPOLOGY"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")
        for conclusion in ("MRC-COFINITE-PRIME-GAP-KNOTS", "MRC-COFINITE-GAP-SUMS"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "stale")

    def test_original_cgls_context_is_not_an_indispensable_cofinite_premise(self):
        scenario = self.graph.simulate({"SRC-MRC-CGLS-ORIGINAL-CONTEXT": "stale"})
        for conclusion in ("MRC-COFINITE-LEM-PERSISTENCE", "MRC-COFINITE-THM-ONEFILLING",
                           "MRC-COFINITE-THM-COFINITE", "MRC-COFINITE-PRIME-GAP-KNOTS"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_fixed_rational_tangle_binding_has_an_independent_all_parameter_route(self):
        scenario = self.graph.simulate({"EXT-MZ-RATIONAL-TANGLE-FILLINGS": "stale"})
        self.assertEqual(scenario["nodes"]["MRC-COFINITE-LEM-TANGLE"]["state"], "stale")
        for conclusion in ("MRC-COFINITE-THM-COFINITE", "MRC-COFINITE-LEM-SUMVOLUME",
                           "MRC-COFINITE-THM-ONEFILLING", "MRC-PRIME-GAP-THM-MAIN",
                           "MRC-ALL-COVERS-THM-BINDING", "MRC-ALL-COVERS-THM-ALLCOVERS"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")
        both = self.graph.simulate({"EXT-MZ-RATIONAL-TANGLE-FILLINGS": "stale",
                                    "MRC-ALL-COVERS-ALL-NONGRAPH": "stale"})
        self.assertEqual(both["nodes"]["MRC-COFINITE-THM-COFINITE"]["state"], "stale")

    def test_all_parameter_binding_is_separate_from_fixed_parent_geometry(self):
        for premise in ("MRC-ALL-COVERS-THM-BINDING", "SRC-MRC-ALL-COVERS-TOPOLOGY-CERTIFICATES",
                        "EXT-SNAPPY332-ORIENTED-CURVE-BASIS", "EXT-SNAPPY332-MARKED-PERMANENT-FILL"):
            with self.subTest(premise=premise):
                scenario = self.graph.simulate({premise: "stale"})
                for conclusion in ("MRC-ALL-COVERS-THM-BINDING", "MRC-ALL-COVERS-THM-ALLCOVERS",
                                   "MRC-ALL-COVERS-ALL-NONGRAPH", "MRC-ALL-COVERS-COR-FAMILY",
                                   "MRC-ALL-COVERS-GAP-SUMS"):
                    self.assertEqual(scenario["nodes"][conclusion]["state"], "stale")
                for conclusion in ("MRC-ALL-COVERS-COMPLETE-PARENT", "MRC-ALL-COVERS-EMBEDDED-CUSP-LENGTH",
                                   "MRC-ALL-COVERS-LEM-GEOMETRY", "MRC-NEW17-THM-NONGRAPH",
                                   "MRC-COFINITE-THM-COFINITE", "MRC-PRIME-GAP-SHARP"):
                    self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_all_parameter_six_theorem_is_not_a_rank_or_fixed_geometry_premise(self):
        scenario = self.graph.simulate({"EXT-LACKENBY-SIX-THEOREM": "stale"})
        for conclusion in ("MRC-ALL-COVERS-THM-ALLCOVERS", "MRC-ALL-COVERS-ALL-NONGRAPH",
                           "MRC-ALL-COVERS-COR-FAMILY", "MRC-ALL-COVERS-GAP-SUMS"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "stale")
        for conclusion in ("MRC-ALL-COVERS-THM-BINDING", "MRC-ALL-COVERS-COMPLETE-PARENT",
                           "MRC-ALL-COVERS-EMBEDDED-CUSP-LENGTH", "MRC-ALL-COVERS-LEM-GEOMETRY",
                           "MRC-PRIME-GAP-SHARP", "MRC-PRIME-GAP-AUGMENTATION",
                           "MRC-NEW17-CLOSED-REPRESENTATION-VOLUME", "MRC-NEW17-THM-NONGRAPH",
                           "MRC-COFINITE-THM-COFINITE"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_all_parameter_cusp_import_is_separate_from_complete_shapes_and_ranks(self):
        scenario = self.graph.simulate({"EXT-SNAPPY332-EMBEDDED-CUSP": "stale"})
        for conclusion in ("MRC-ALL-COVERS-EMBEDDED-CUSP-LENGTH", "MRC-ALL-COVERS-LEM-GEOMETRY",
                           "MRC-ALL-COVERS-THM-ALLCOVERS", "MRC-ALL-COVERS-COR-FAMILY",
                           "MRC-ALL-COVERS-GAP-SUMS"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "stale")
        for conclusion in ("MRC-ALL-COVERS-THM-BINDING", "MRC-ALL-COVERS-COMPLETE-PARENT",
                           "MRC-PRIME-GAP-SHARP", "MRC-PRIME-GAP-AUGMENTATION",
                           "MRC-NEW17-THM-NONGRAPH", "MRC-COFINITE-THM-COFINITE"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_all_parameter_new_analytic_imports_preserve_the_old_qualitative_route(self):
        for premise in ("EXT-SNAPPY332-VERIFIED-COMPLETE", "SRC-MRC-ALL-COVERS-GEOMETRY-CERTIFICATES"):
            with self.subTest(premise=premise):
                scenario = self.graph.simulate({premise: "stale"})
                for conclusion in ("MRC-ALL-COVERS-COMPLETE-PARENT", "MRC-ALL-COVERS-EMBEDDED-CUSP-LENGTH",
                                   "MRC-ALL-COVERS-LEM-GEOMETRY", "MRC-ALL-COVERS-THM-ALLCOVERS",
                                   "MRC-ALL-COVERS-ALL-NONGRAPH"):
                    self.assertEqual(scenario["nodes"][conclusion]["state"], "stale")
                for conclusion in ("MRC-ALL-COVERS-THM-BINDING", "MRC-NEW17-CLOSED-REPRESENTATION-VOLUME",
                                   "MRC-NEW17-THM-NONGRAPH", "MRC-COFINITE-LEM-PERSISTENCE",
                                   "MRC-COFINITE-THM-ONEFILLING", "MRC-COFINITE-THM-COFINITE"):
                    self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_all_parameter_theorem_does_not_use_old_seed_volume_or_qualitative_fillings(self):
        scenario = self.graph.simulate({"MRC-NEW17-CLOSED-REPRESENTATION-VOLUME": "stale",
                                       "EXT-BC-ONE-BOUNDARY-NONGRAPH-FILLING": "stale",
                                       "EXT-MZ-RATIONAL-TANGLE-FILLINGS": "stale"})
        for conclusion in ("MRC-ALL-COVERS-THM-BINDING", "MRC-ALL-COVERS-LEM-GEOMETRY",
                           "MRC-ALL-COVERS-THM-ALLCOVERS", "MRC-ALL-COVERS-ALL-NONGRAPH",
                           "MRC-ALL-COVERS-COR-FAMILY", "MRC-ALL-COVERS-GAP-SUMS",
                           "MRC-NEW17-THM-NONGRAPH", "MRC-COFINITE-THM-COFINITE"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")
        for conclusion in ("MRC-NEW17-CLOSED-REPRESENTATION-VOLUME", "MRC-COFINITE-LEM-SUMVOLUME",
                           "MRC-COFINITE-LEM-PERSISTENCE", "MRC-COFINITE-THM-ONEFILLING",
                           "MRC-COFINITE-LEM-TANGLE"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "stale")

    def test_all_parameter_augmentation_import_affects_gap_consequences_not_cover_topology(self):
        scenario = self.graph.simulate({"EXT-CORNWELL-KCH-AUGMENTATION-CORRESPONDENCE": "stale"})
        for conclusion in ("MRC-ALL-COVERS-COR-FAMILY", "MRC-ALL-COVERS-GAP-SUMS"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "stale")
        for conclusion in ("MRC-ALL-COVERS-THM-BINDING", "MRC-ALL-COVERS-LEM-GEOMETRY",
                           "MRC-ALL-COVERS-THM-ALLCOVERS", "MRC-ALL-COVERS-ALL-NONGRAPH",
                           "MRC-ALL-COVERS-TREFOIL-TOPOLOGY", "MRC-PRIME-GAP-SHARP",
                           "MRC-NEW17-THM-NONGRAPH", "MRC-COFINITE-THM-COFINITE"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_all_parameter_shared_krawczyk_and_cover_imports_are_real_premises(self):
        for premise in ("EXT-NEW17-KRAWCZYK-INTERVAL", "EXT-NEW17-COVER-PERIPHERAL"):
            with self.subTest(premise=premise):
                scenario = self.graph.simulate({premise: "stale"})
                for conclusion in ("MRC-ALL-COVERS-THM-ALLCOVERS", "MRC-ALL-COVERS-ALL-NONGRAPH",
                                   "MRC-ALL-COVERS-COR-FAMILY", "MRC-ALL-COVERS-GAP-SUMS",
                                   "MRC-NEW17-THM-NONGRAPH"):
                    self.assertEqual(scenario["nodes"][conclusion]["state"], "stale")
                for conclusion in ("MRC-PRIME-GAP-SHARP", "MRC-PRIME-GAP-AUGMENTATION"):
                    self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")
                if premise == "EXT-NEW17-KRAWCZYK-INTERVAL":
                    self.assertEqual(scenario["nodes"]["MRC-ALL-COVERS-THM-BINDING"]["state"], "proved")
                    self.assertEqual(scenario["nodes"]["MRC-ALL-COVERS-COMPLETE-PARENT"]["state"], "stale")
                else:
                    self.assertEqual(scenario["nodes"]["MRC-ALL-COVERS-THM-BINDING"]["state"], "stale")
                    self.assertEqual(scenario["nodes"]["MRC-ALL-COVERS-LEM-GEOMETRY"]["state"], "proved")

    def test_all_parameter_revocation_preserves_old_volume_and_general_filling_proofs(self):
        scenario = self.graph.simulate({"MRC-ALL-COVERS-THM-ALLCOVERS": "stale"})
        for conclusion in ("MRC-ALL-COVERS-ALL-NONGRAPH", "MRC-ALL-COVERS-COR-FAMILY",
                           "MRC-ALL-COVERS-GAP-SUMS"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "stale")
        for conclusion in ("MRC-NEW17-CLOSED-REPRESENTATION-VOLUME", "MRC-NEW17-THM-NONGRAPH",
                           "MRC-COFINITE-LEM-SUMVOLUME", "MRC-COFINITE-LEM-PERSISTENCE",
                           "MRC-COFINITE-THM-ONEFILLING", "MRC-COFINITE-THM-COFINITE"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_uniform_fox_literal_source_is_a_real_presentation_premise(self):
        scenario = self.graph.simulate({"SRC-MRC-FOX-MODELS-LITERAL": "stale"})
        for conclusion in ("MRC-FOX-MODELS-LEM-PRESENTATION", "MRC-FOX-MODELS-THM-SCALAR",
                           "MRC-FOX-MODELS-THM-A8", "MRC-FOX-MODELS-COR-CHARACTERISTIC",
                           "MRC-FOX-MODELS-COR-LIFTS", "MRC-UNIFORM-FOX-IDEAL-MODEL-BARRIERS"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "stale")
        for conclusion in ("MRC-PRIME-GAP-THM-MAIN", "MRC-PRIME-SCOPE-THM-HOMOLOGY",
                           "MRC-PRIME-SCOPE-THM-TORSION", "MRC-ALL-COVERS-THM-ALLCOVERS"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_uniform_fox_a8_certificate_is_not_a_scalar_or_geometry_premise(self):
        scenario = self.graph.simulate({"SRC-MRC-FOX-MODELS-A8-CERTIFICATE": "stale"})
        for conclusion in ("MRC-FOX-MODELS-THM-A8", "MRC-FOX-MODELS-COR-CHARACTERISTIC",
                           "MRC-FOX-MODELS-COR-LIFTS", "MRC-UNIFORM-FOX-IDEAL-MODEL-BARRIERS"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "stale")
        for conclusion in ("MRC-FOX-MODELS-LEM-PRESENTATION", "MRC-FOX-MODELS-THM-SCALAR",
                           "MRC-PRIME-SCOPE-THM-HOMOLOGY", "MRC-PRIME-SCOPE-THM-TORSION"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_uniform_fox_scalar_identity_is_not_an_a8_or_lifting_premise(self):
        scenario = self.graph.simulate({"MRC-FOX-MODELS-THM-SCALAR": "stale"})
        self.assertEqual(scenario["nodes"]["MRC-UNIFORM-FOX-IDEAL-MODEL-BARRIERS"]["state"], "stale")
        for conclusion in ("MRC-FOX-MODELS-LEM-PRESENTATION", "MRC-FOX-MODELS-THM-A8",
                           "MRC-FOX-MODELS-COR-CHARACTERISTIC", "MRC-FOX-MODELS-COR-LIFTS"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_uniform_fox_full_algebra_unit_is_a_real_lift_and_determinant_premise(self):
        scenario = self.graph.simulate({"MRC-FOX-MODELS-THM-A8": "stale"})
        for conclusion in ("MRC-FOX-MODELS-COR-CHARACTERISTIC", "MRC-FOX-MODELS-COR-LIFTS",
                           "MRC-UNIFORM-FOX-IDEAL-MODEL-BARRIERS"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "stale")
        for conclusion in ("MRC-FOX-MODELS-LEM-PRESENTATION", "MRC-FOX-MODELS-THM-SCALAR",
                           "MRC-PRIME-SCOPE-THM-TORSION", "MRC-PRIME-SCOPE-THM-EXTERIOR"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_uniform_fox_determinant_and_nilpotent_lifts_are_separate(self):
        for premise, surviving in (("MRC-FOX-MODELS-COR-CHARACTERISTIC", "MRC-FOX-MODELS-COR-LIFTS"),
                                   ("MRC-FOX-MODELS-COR-LIFTS", "MRC-FOX-MODELS-COR-CHARACTERISTIC")):
            with self.subTest(premise=premise):
                scenario = self.graph.simulate({premise: "stale"})
                self.assertEqual(scenario["nodes"]["MRC-UNIFORM-FOX-IDEAL-MODEL-BARRIERS"]["state"], "stale")
                for conclusion in (surviving, "MRC-FOX-MODELS-THM-A8", "MRC-FOX-MODELS-THM-SCALAR"):
                    self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_uniform_fox_identities_do_not_require_old_family_or_augmentation_imports(self):
        for premise in ("MRC-PRIME-GAP-THM-MAIN", "EXT-CORNWELL-KCH-AUGMENTATION-CORRESPONDENCE",
                        "MRC-PRIME-SCOPE-THM-HOMOLOGY", "MRC-ALL-COVERS-THM-ALLCOVERS"):
            with self.subTest(premise=premise):
                scenario = self.graph.simulate({premise: "stale"})
                for conclusion in ("MRC-FOX-MODELS-LEM-PRESENTATION", "MRC-FOX-MODELS-THM-SCALAR",
                                   "MRC-FOX-MODELS-THM-A8", "MRC-FOX-MODELS-COR-CHARACTERISTIC",
                                   "MRC-FOX-MODELS-COR-LIFTS", "MRC-UNIFORM-FOX-IDEAL-MODEL-BARRIERS"):
                    self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_uniform_fox_source_context_is_not_an_algebra_identity_premise(self):
        scenario = self.graph.simulate({"SRC-MRC-FOX-MODELS-SOURCE-AUDIT": "stale"})
        self.assertEqual(scenario["nodes"]["MRC-UNIFORM-FOX-IDEAL-MODEL-BARRIERS"]["state"], "stale")
        for conclusion in ("MRC-FOX-MODELS-LEM-PRESENTATION", "MRC-FOX-MODELS-THM-SCALAR",
                           "MRC-FOX-MODELS-THM-A8", "MRC-FOX-MODELS-COR-CHARACTERISTIC",
                           "MRC-FOX-MODELS-COR-LIFTS"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_prime_scope_homology_source_is_not_a_geometry_or_old_family_premise(self):
        scenario = self.graph.simulate({"SRC-MRC-PRIME-SCOPE-HOMOLOGY": "stale"})
        for conclusion in ("MRC-PRIME-SCOPE-LEM-PARENT", "MRC-PRIME-SCOPE-THM-HOMOLOGY",
                           "MRC-PRIME-SCOPE-THM-CRITERIA", "MRC-PRIME-FAMILY-GEOMETRY-SCOPE"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "stale")
        for conclusion in ("MRC-PRIME-SCOPE-LEM-ORBIFOLD", "MRC-PRIME-SCOPE-THM-EXTERIOR",
                           "MRC-PRIME-SCOPE-THM-TORSION", "MRC-PRIME-SCOPE-COR-BRIDGE",
                           "MRC-PRIME-SCOPE-COR-ARBORESCENT", "MRC-PRIME-SCOPE-LEM-FOX",
                           "MRC-ALL-COVERS-THM-BINDING", "MRC-ALL-COVERS-THM-ALLCOVERS",
                           "MRC-PRIME-GAP-THM-MAIN", "MRC-PRIME-GAP-COR-SUMS"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_prime_scope_actual_homology_requires_binding_but_parent_homology_does_not(self):
        scenario = self.graph.simulate({"MRC-ALL-COVERS-THM-BINDING": "stale"})
        self.assertEqual(scenario["nodes"]["MRC-PRIME-SCOPE-THM-HOMOLOGY"]["state"], "stale")
        for conclusion in ("MRC-PRIME-SCOPE-LEM-PARENT", "MRC-PRIME-SCOPE-LEM-FOX",
                           "MRC-ALL-COVERS-COMPLETE-PARENT", "MRC-ALL-COVERS-EMBEDDED-CUSP-LENGTH"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_prime_scope_parent_and_filling_homology_are_real_criteria_premises(self):
        for premise in ("MRC-PRIME-SCOPE-LEM-PARENT", "MRC-PRIME-SCOPE-THM-HOMOLOGY"):
            with self.subTest(premise=premise):
                scenario = self.graph.simulate({premise: "stale"})
                for conclusion in ("MRC-PRIME-SCOPE-THM-HOMOLOGY", "MRC-PRIME-SCOPE-THM-CRITERIA"):
                    self.assertEqual(scenario["nodes"][conclusion]["state"], "stale")
                for conclusion in ("MRC-PRIME-SCOPE-LEM-FOX", "MRC-PRIME-SCOPE-THM-EXTERIOR",
                                   "MRC-PRIME-SCOPE-THM-TORSION", "MRC-PRIME-SCOPE-COR-ARBORESCENT"):
                    self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")
                if premise == "MRC-PRIME-SCOPE-THM-HOMOLOGY":
                    self.assertEqual(scenario["nodes"]["MRC-PRIME-SCOPE-LEM-PARENT"]["state"], "proved")

    def test_prime_scope_closed_hyperbolicity_is_not_an_integral_homology_premise(self):
        scenario = self.graph.simulate({"MRC-ALL-COVERS-THM-ALLCOVERS": "stale"})
        for conclusion in ("MRC-PRIME-SCOPE-LEM-ORBIFOLD", "MRC-PRIME-SCOPE-THM-EXTERIOR",
                           "MRC-PRIME-SCOPE-THM-TORSION", "MRC-PRIME-SCOPE-COR-BRIDGE",
                           "MRC-PRIME-SCOPE-COR-ARBORESCENT"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "stale")
        for conclusion in ("MRC-PRIME-SCOPE-LEM-PARENT", "MRC-PRIME-SCOPE-THM-HOMOLOGY",
                           "MRC-PRIME-SCOPE-LEM-FOX", "MRC-PRIME-SCOPE-THM-CRITERIA"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_prime_scope_finite_action_import_is_not_an_arborescent_or_homology_premise(self):
        scenario = self.graph.simulate({"EXT-DINKELBACH-LEEB-FINITE-ACTION": "stale"})
        for conclusion in ("MRC-PRIME-SCOPE-LEM-ORBIFOLD", "MRC-PRIME-SCOPE-THM-EXTERIOR",
                           "MRC-PRIME-SCOPE-THM-TORSION", "MRC-PRIME-SCOPE-COR-BRIDGE"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "stale")
        for conclusion in ("MRC-PRIME-SCOPE-LEM-PARENT", "MRC-PRIME-SCOPE-THM-HOMOLOGY",
                           "MRC-PRIME-SCOPE-COR-ARBORESCENT", "MRC-PRIME-SCOPE-LEM-FOX",
                           "MRC-PRIME-SCOPE-THM-CRITERIA", "MRC-ALL-COVERS-THM-ALLCOVERS"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_prime_scope_cone_complement_import_is_not_a_torsion_generation_premise(self):
        scenario = self.graph.simulate({"EXT-KOJIMA-CONE-COMPLEMENT": "stale"})
        self.assertEqual(scenario["nodes"]["MRC-PRIME-SCOPE-THM-EXTERIOR"]["state"], "stale")
        for conclusion in ("MRC-PRIME-SCOPE-LEM-ORBIFOLD", "MRC-PRIME-SCOPE-THM-TORSION",
                           "MRC-PRIME-SCOPE-COR-BRIDGE", "MRC-PRIME-SCOPE-LEM-PARENT",
                           "MRC-PRIME-SCOPE-THM-HOMOLOGY", "MRC-PRIME-SCOPE-COR-ARBORESCENT",
                           "MRC-PRIME-SCOPE-LEM-FOX", "MRC-PRIME-SCOPE-THM-CRITERIA",
                           "MRC-ALL-COVERS-THM-ALLCOVERS"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_prime_scope_torsion_bound_requires_the_separate_a8_rank_bound(self):
        scenario = self.graph.simulate({"MRC-PRIME-GAP-SHARP": "stale"})
        for conclusion in ("MRC-PRIME-SCOPE-THM-TORSION", "MRC-PRIME-SCOPE-COR-BRIDGE"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "stale")
        for conclusion in ("MRC-PRIME-SCOPE-LEM-PARENT", "MRC-PRIME-SCOPE-THM-HOMOLOGY",
                           "MRC-PRIME-SCOPE-LEM-ORBIFOLD", "MRC-PRIME-SCOPE-THM-EXTERIOR",
                           "MRC-PRIME-SCOPE-COR-ARBORESCENT", "MRC-PRIME-SCOPE-LEM-FOX",
                           "MRC-ALL-COVERS-THM-ALLCOVERS"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_prime_scope_arborescent_domination_import_is_not_a_torsion_or_exterior_premise(self):
        scenario = self.graph.simulate({"EXT-BKN3-ARBORESCENT-DOMINATION": "stale"})
        self.assertEqual(scenario["nodes"]["MRC-PRIME-SCOPE-COR-ARBORESCENT"]["state"], "stale")
        for conclusion in ("MRC-PRIME-SCOPE-LEM-PARENT", "MRC-PRIME-SCOPE-THM-HOMOLOGY",
                           "MRC-PRIME-SCOPE-LEM-ORBIFOLD", "MRC-PRIME-SCOPE-THM-EXTERIOR",
                           "MRC-PRIME-SCOPE-THM-TORSION", "MRC-PRIME-SCOPE-COR-BRIDGE",
                           "MRC-PRIME-SCOPE-LEM-FOX", "MRC-PRIME-SCOPE-THM-CRITERIA"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_prime_scope_trefoil_topology_is_a_real_separate_arborescent_premise(self):
        scenario = self.graph.simulate({"MRC-ALL-COVERS-TREFOIL-TOPOLOGY": "stale"})
        self.assertEqual(scenario["nodes"]["MRC-PRIME-SCOPE-COR-ARBORESCENT"]["state"], "stale")
        for conclusion in ("MRC-PRIME-SCOPE-THM-HOMOLOGY", "MRC-PRIME-SCOPE-THM-EXTERIOR",
                           "MRC-PRIME-SCOPE-THM-TORSION", "MRC-PRIME-SCOPE-COR-BRIDGE",
                           "MRC-PRIME-SCOPE-THM-CRITERIA"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_prime_scope_augmentation_import_only_reaches_the_combined_criteria_claim(self):
        scenario = self.graph.simulate({"EXT-CORNWELL-KCH-AUGMENTATION-CORRESPONDENCE": "stale"})
        for conclusion in ("MRC-PRIME-SCOPE-THM-CRITERIA", "MRC-PRIME-FAMILY-GEOMETRY-SCOPE"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "stale")
        for conclusion in ("MRC-PRIME-SCOPE-LEM-PARENT", "MRC-PRIME-SCOPE-THM-HOMOLOGY",
                           "MRC-PRIME-SCOPE-LEM-ORBIFOLD", "MRC-PRIME-SCOPE-THM-EXTERIOR",
                           "MRC-PRIME-SCOPE-THM-TORSION", "MRC-PRIME-SCOPE-COR-BRIDGE",
                           "MRC-PRIME-SCOPE-COR-ARBORESCENT", "MRC-PRIME-SCOPE-LEM-FOX",
                           "MRC-ALL-COVERS-THM-ALLCOVERS"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_prime_scope_fox_lemma_is_not_a_homology_or_geometry_premise(self):
        scenario = self.graph.simulate({"MRC-PRIME-SCOPE-LEM-FOX": "stale"})
        self.assertEqual(scenario["nodes"]["MRC-PRIME-SCOPE-THM-CRITERIA"]["state"], "stale")
        for conclusion in ("MRC-PRIME-SCOPE-LEM-PARENT", "MRC-PRIME-SCOPE-THM-HOMOLOGY",
                           "MRC-PRIME-SCOPE-LEM-ORBIFOLD", "MRC-PRIME-SCOPE-THM-EXTERIOR",
                           "MRC-PRIME-SCOPE-THM-TORSION", "MRC-PRIME-SCOPE-COR-BRIDGE",
                           "MRC-PRIME-SCOPE-COR-ARBORESCENT", "MRC-PRIME-SCOPE-PROP-ELEMENTARY"):
            self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_prime_scope_elementary_and_bridge_consequences_are_not_core_proof_premises(self):
        for premise in ("MRC-PRIME-SCOPE-PROP-ELEMENTARY", "MRC-PRIME-SCOPE-COR-BRIDGE"):
            with self.subTest(premise=premise):
                scenario = self.graph.simulate({premise: "stale"})
                self.assertEqual(scenario["nodes"]["MRC-PRIME-FAMILY-GEOMETRY-SCOPE"]["state"], "stale")
                for conclusion in ("MRC-PRIME-SCOPE-LEM-PARENT", "MRC-PRIME-SCOPE-THM-HOMOLOGY",
                                   "MRC-PRIME-SCOPE-LEM-ORBIFOLD", "MRC-PRIME-SCOPE-THM-EXTERIOR",
                                   "MRC-PRIME-SCOPE-THM-TORSION", "MRC-PRIME-SCOPE-COR-ARBORESCENT",
                                   "MRC-PRIME-SCOPE-LEM-FOX", "MRC-PRIME-SCOPE-THM-CRITERIA"):
                    self.assertEqual(scenario["nodes"][conclusion]["state"], "proved")

    def test_real_multistep_progress_stays_hypothetical_and_preserves_assurance(self):
        before = deepcopy(self.data)
        # Fine decomposition exposes a retained-input verification gap. A
        # hypothetical proof must carry that assumption too, rather than bypass it.
        overrides = {"GAP-AUTOMATIC-T3-PERFECTION": "proved"}
        for blocker in self.graph.blockers("HESS-LZ", distinct=True):
            if blocker["type"] == "node":
                overrides[blocker["id"]] = "proved"
        result = self.graph.simulate(overrides)
        for conclusion in ("GOAL-JC2", "GOAL-HC4"):
            self.assertEqual(result["nodes"][conclusion]["state"], "conditional")
            self.assertIn("GAP-AUTOMATIC-T3-PERFECTION",
                          result["nodes"][conclusion]["assumptions"])
        self.assertEqual(self.data, before)
        self.assertFalse(self.graph.evaluate(distinct_blockers=True)["GOAL-HC4"]["hypothetical"])

    def test_reverse_hessian_equivalence_propagates_without_extra_tang_context(self):
        result = self.graph.simulate({"GOAL-HC4": "proved"})
        self.assertEqual(result["nodes"]["GOAL-JC2"]["state"], "conditional")
        self.assertEqual(result["nodes"]["GOAL-JC2"]["assumptions"], ["GOAL-HC4"])


if __name__ == "__main__":
    unittest.main()
