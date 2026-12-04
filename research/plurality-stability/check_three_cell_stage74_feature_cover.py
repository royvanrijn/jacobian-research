"""Replay directed Stage 74 signed-feature bounds and check their exact cover."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
import lzma
from pathlib import Path
from unittest.mock import patch

from flint import arb, arb_poly, ctx
import numpy as np

import check_three_cell_stage74_wide_angular as stage74

RECEIPT = Path(__file__).with_name("three_cell_stage74_feature_cover.json.xz")
LOW_AMPLITUDE = Fraction(12, 125)
ANGLE_MAX = Fraction(1, 3)
CUTOFF = 6
SCALE = 2**23


def exact(value):
    fraction = Fraction(value)
    return arb(fraction.numerator) / fraction.denominator


def dyadic(interval):
    lower = int((interval.lower() * SCALE).floor().unique_fmpz())
    upper = int((interval.upper() * SCALE).ceil().unique_fmpz())
    if not -(2**62) < lower <= upper < 2**62:
        raise ValueError("Excessive fixed-point coefficient")
    return lower, upper


def read_receipts(path):
    if path.suffix == ".xz":
        return json.loads(lzma.decompress(path.read_bytes()))
    return json.loads(path.read_text())


def scope_of(spec, amplitude_max):
    scope = spec["scope"]
    if tuple(scope[:2]) != (str(stage74.RATE), "74") or len(scope) != 8:
        raise ValueError("Unexpected Stage 74 scope")
    lo, hi, left, right, raw_lo, raw_hi = map(Fraction, scope[2:])
    if not (0 < lo < hi <= amplitude_max and 0 <= left < right <= ANGLE_MAX
            and 0 <= raw_lo < raw_hi <= stage74.CEILING):
        raise ValueError("Scope is outside the pinned Stage 74 state")
    return lo, hi, left, right, raw_lo, raw_hi


def uncovered_cells(scopes, amplitude_max):
    """Report exact open arrangement cells that lack any verified rectangle."""
    endpoints = [
        sorted({lo, hi} | {x for box in scopes for x in box[i:i+2] if lo < x < hi})
        for i, lo, hi in ((0, LOW_AMPLITUDE, amplitude_max),
                          (2, Fraction(0), ANGLE_MAX),
                          (4, Fraction(0), stage74.CEILING))
    ]
    open_cells = []
    for lo, hi in zip(endpoints[0], endpoints[0][1:]):
        active = [box for box in scopes if box[0] <= lo and hi <= box[1]]
        for left, right in zip(endpoints[1], endpoints[1][1:]):
            raw = [(box[4], box[5]) for box in active if box[2] <= left and right <= box[3]]
            for rlo, rhi in zip(endpoints[2], endpoints[2][1:]):
                if not any(a <= rlo and rhi <= b for a, b in raw):
                    open_cells.append((lo, hi, left, right, rlo, rhi))
    return open_cells


def poly_gaussian_curvature(poly, decay):
    y = arb_poly([0, 1])
    derivative = poly.derivative()
    return (derivative.derivative() - 4*decay*y*derivative
            + (4*decay**2*y*y-2*decay)*poly)


class Oracle:
    def __init__(self, grid_order, panels):
        stage, _ = stage74.read_receipt()
        self.state_sha256 = sha256(stage74.RECEIPT.read_bytes()).hexdigest()
        self.amplitude_max = Fraction(stage["amplitude_bound"])
        if self.amplitude_max != Fraction(2552619, 10000000):
            raise ValueError("Unexpected Stage 74 amplitude cap")
        self.norm_cap = 1+exact(stage["squared_ratio_upper"])
        with patch.object(stage74.prior.c, "F1", stage74.FIRST):
            data = stage74.prepare(stage)
        _, _, r, self.delta, self.raw_cost, pg, cg, pf, cf, self.growth, _, _, _, _, _, row, _ = data
        with patch.object(stage74.prior.c.mode.signed, "RESERVE", Fraction(0)):
            _, _, _, self.g_norm_sq = stage74.prior.c.mode.metric(stage)
        self.alpha = r/(2*arb.pi())
        d = 1-r*r
        theta = stage74.prior.c.previous.theta
        xi = stage74.prior.c.previous.xi
        self.feature_weights = c = ((1+theta)/2, (1-theta)/2, xi/8, -xi/8)
        root3 = arb(3).sqrt()
        self.feature_origin = (root3/2, arb(1)/2, root3/2, -arb(1)/2)
        derivative = (arb.pi()/2, -arb.pi()*root3/2, -arb.pi(), -arb.pi()*root3)
        self.weighted_derivative = [weight*slope for weight, slope in zip(c, derivative)]
        mean_cost = exact(stage74.FIRST)+5*theta/4+2*(1-theta)-27*xi/16
        slack = mean_cost - sum(weight*slope**2 for weight, slope in zip(c, derivative))
        if not (slack > 0 and c[-1] < 0 and all(weight > 0 for weight in c[:-1])):
            raise ValueError("Unexpected signed completion signs")
        self.sqrt_slack = slack.sqrt()
        self.radius = (arb(2)/3).sqrt()
        self.omega_sq = (arb.pi()**2, arb.pi()**2, 4*arb.pi()**2, 4*arb.pi()**2)
        self.grid_order = grid_order
        self.panel_width = arb(CUTOFF)/panels
        self.support_cache = {}

        y = arb_poly([0, 1])
        densities = (
            ((2*y, d),),
            (((4/arb.pi().sqrt())*y*y, arb(1)),),
            (((arb(1)/2)*y*y*row, arb(1)),),
            ((2*y*pf, arb(1)), (-2*y*cf, d)),
            ((2*y*pg, arb(1)), (-2*y*cg, d)),
        )
        self.endpoint_densities = [
            [self.density(parts, self.panel_width*j) for parts in densities]
            for j in range(panels+1)
        ]
        curves = [tuple((poly_gaussian_curvature(poly, decay), decay) for poly, decay in parts)
                  for parts in densities]
        # Bound the integral of each fixed width score by its endpoint
        # interpolant plus the integrated second-derivative error.
        curve_sums = [arb(0) for _ in densities]
        for j in range(panels):
            panel = (j*self.panel_width).union((j+1)*self.panel_width).nonnegative_part()
            for k, pieces in enumerate(curves):
                curve_sums[k] += abs(self.density(pieces, panel)).upper()
        self.trap_error = [self.panel_width**3*bound/12 for bound in curve_sums]

        self.tail_dn = (-d*CUTOFF**2).exp()/d
        self.tail_tilt = 2*arb(CUTOFF**2).gamma_upper(arb(3)/2)/arb.pi().sqrt()
        self.tail_modal = self.absolute_tail(pf, cf)
        self.tail_field = self.absolute_tail(pg, cg)
        self.grid_points = [(i, j, grid_order-i-j) for i in range(grid_order+1)
                            for j in range(grid_order+1-i)]
        self.width_offsets = []
        self.remainders = []
        for i in range(grid_order+1):
            p = arb(i)/grid_order
            centered = p-arb(1)/3
            angle = arb.pi()*p
            values = (angle.sin(), angle.cos(), (2*angle).sin(), (2*angle).cos())
            self.width_offsets.append(centered)
            self.remainders.append([v-v0-slope*centered for v, v0, slope in
                                    zip(values, self.feature_origin, derivative)])
        base = []
        for ids in self.grid_points:
            x, y, z = [self.width_offsets[k] for k in ids]
            base.append([dyadic(v) for v in
                         (x*x+y*y+z*z, (2*x-y-z)/arb(6).sqrt(), (y-z)/arb(2).sqrt())])
        self.base_grid = np.asarray(base, dtype=np.int64)

    @staticmethod
    def density(parts, y):
        return sum(poly(y)*(-decay*y*y).exp() for poly, decay in parts)

    def absolute_tail(self, poly, center):
        return (sum(abs(c)*arb(CUTOFF**2).gamma_upper(arb(j)/2+1)
                    for j, c in enumerate(poly.coeffs())) + abs(center)*self.tail_dn)

    def score_grid(self, positive, negative):
        coeff = [[arb(0) for _ in range(4)] for _ in range(3)]
        linear = [arb(0) for _ in range(3)]
        mean_positive = sum(positive[9:])/3
        for i in range(3):
            for j in range(4):
                coeff[i][j] = ((positive[9+i]-mean_positive)
                               *self.weighted_derivative[j]/self.sqrt_slack)
                if j < 3:
                    coeff[i][j] += self.feature_weights[j].sqrt()*positive[3*i+j]
        if negative is not None:
            mean_negative = sum(negative[3:])/3
            for i in range(3):
                linear[i] = -2*self.sqrt_slack*negative[3+i]
                for j in range(4):
                    coeff[i][j] += 2*(self.feature_weights[j]*self.feature_origin[j]
                                      +(negative[3+i]-mean_negative)
                                      *self.weighted_derivative[j]/self.sqrt_slack)
                coeff[i][3] -= 2*(-self.feature_weights[3]).sqrt()*negative[i]
        rows = [[sum(c*b for c, b in zip(row, remainder))+lin*offset
                 for remainder, offset in zip(self.remainders, self.width_offsets)]
                for row, lin in zip(coeff, linear)]
        values = [dyadic(sum(rows[i][k] for i, k in enumerate(ids)))
                  for ids in self.grid_points]
        grid = np.concatenate((self.base_grid, np.asarray(values, np.int64)[:, None, :]), axis=1)
        curvatures = [sum(abs(c)*omega for c, omega in zip(row, self.omega_sq))
                      for row in coeff]
        curvature = max(v.upper() for v in curvatures)
        score_bound = sum(arb(2)/3*abs(lin)+arb(2)/9*curv
                          for lin, curv in zip(linear, curvatures))
        return grid, curvature, score_bound

    def grid_trapezoid(self, coeff, grid):
        if 4*int(np.max(np.abs(coeff)))*int(np.max(np.abs(grid))) >= 2**62:
            raise ValueError("Fixed-point product overflow")
        total = 0
        for start in range(0, len(coeff), 48):
            block = coeff[start:start+48]
            upper = np.zeros((len(block), len(grid)), dtype=np.int64)
            for column in range(4):
                low, high = block[:, column, 0, None], block[:, column, 1, None]
                left, right = grid[None, :, column, 0], grid[None, :, column, 1]
                upper += np.maximum(np.maximum(low*left, low*right),
                                    np.maximum(high*left, high*right))
            total += sum(int(v) * (1 if i in (0, len(coeff)-1) else 2)
                         for i, v in enumerate(upper.max(axis=1), start))
        return arb(total)*self.panel_width/(2*SCALE*SCALE)

    def radial_upper(self, norm_price, raw_price, modal, balance, positive,
                     negative=None, field=(arb(0), arb(0))):
        terminal = negative is not None
        grid, curvature, score_bound = self.score_grid(positive, negative)
        tilt_scale = self.alpha if terminal else arb(1)
        coeff = []
        triangle_error = arb(0)
        for i, (dn, tilt, wd, ff, gg) in enumerate(self.endpoint_densities):
            var = norm_price*wd + raw_price*tilt
            linear = [2*(b*dn + p*ff + q*gg) for b, p, q in zip(balance, modal, field)]
            cscore = tilt_scale*tilt
            coeff.append([dyadic(x) for x in (var, *linear, cscore)])
            factor = 1 if i in (0, len(self.endpoint_densities)-1) else 2
            triangle_error += factor*(2*max(arb(0), -var.lower())+curvature*cscore.upper())
        core = self.grid_trapezoid(np.asarray(coeff, np.int64), grid)
        core += triangle_error*self.panel_width/(6*self.grid_order**2)
        ordinary_error, tilt_error, row_error, modal_error, field_error = self.trap_error
        balance_norm, modal_norm, field_norm = [sum(abs(x) for x in v) for v in (balance, modal, field)]
        core += (arb(2)/3*(abs(norm_price)*row_error+abs(raw_price)*tilt_error)
                 +2*self.radius*(balance_norm*ordinary_error+modal_norm*modal_error
                                 +field_norm*field_error)
                 +tilt_scale*score_bound*tilt_error)
        tail = (self.tail_tilt*(arb(2)/3*max(arb(0), raw_price.upper())+tilt_scale*score_bound)
                +2*self.radius*(balance_norm*self.tail_dn+modal_norm*self.tail_modal
                                +field_norm*self.tail_field))
        return (core+tail).upper()

    def verify(self, spec):
        scope = scope_of(spec, self.amplitude_max)
        if spec["state_sha256"] != self.state_sha256:
            raise ValueError("Unexpected Stage 74 state")
        if (len(spec["supports"]) != 12 or any(len(pair) != 2 for pair in spec["supports"])
                or any(len(row) != 7 for pair in spec["supports"] for row in pair)
                or len(spec["terminal"]) != 7 or len(spec["negative"]) != 6):
            raise ValueError("Incomplete feature support receipt")

        near, far, first, last, raw_lo, raw_hi = map(exact, scope)
        first *= arb.pi()
        last *= arb.pi()
        middle = (first+last)/2
        center = tuple((near+far)/2*x for x in (middle.cos(), middle.sin()))
        vertices = [(amplitude*angle.cos(), amplitude*angle.sin())
                    for amplitude in (near, far) for angle in (first, last)]
        vertices.append(tuple(far*x/((last-first)/2).cos() for x in (middle.cos(), middle.sin())))

        def prices(row, terminal=False):
            eta, lo, hi, *linear = map(exact, row)
            if not (eta >= 0 and lo >= 0 and hi >= 0):
                raise ValueError("Negative norm or raw price")
            modal, balance = linear[:2], linear[2:]
            quadratic = eta*self.norm_cap-lo*raw_lo+hi*raw_hi
            if terminal:
                quadratic += self.growth-self.delta*self.g_norm_sq
            quadratic = quadratic.upper()

            def constant(vertex):
                if quadratic >= 0:
                    norm = sum(x*x for x in vertex)
                else:
                    norm = sum(x*(2*y-x) for x, y in zip(center, vertex))
                return (quadratic*norm-2*sum(x*y for x, y in zip(modal, vertex))).upper()
            return eta, lo-hi, modal, balance, constant

        lower, upper = [], []
        for i, pair in enumerate(spec["supports"]):
            basis = [arb(0)]*12
            ends = []
            for sign, row in zip((-1, 1), pair, strict=True):
                eta, raw, modal, balance, constant = prices(row)
                key = (i, sign, *map(Fraction, row))
                basis[i] = arb(sign)
                if key not in self.support_cache:
                    self.support_cache[key] = self.radial_upper(-eta, raw, modal, balance, basis)
                ends.append(self.support_cache[key]+max(map(constant, vertices)))
            lo, hi = (-ends[0]).lower(), ends[1].upper()
            if not hi >= lo:
                raise ValueError("Empty feature enclosure")
            lower.append(lo)
            upper.append(hi)

        negative = list(map(exact, spec["negative"]))
        positive = [lo+hi for lo, hi in zip(lower, upper)]
        eta, raw, modal, balance, constant = prices(spec["terminal"], terminal=True)
        bound = max((constant(v)+self.radial_upper(
            -eta-self.delta, raw+self.alpha*self.raw_cost, modal, balance,
            positive, negative, tuple(self.delta*x for x in v)
        )).upper() for v in vertices)
        bound += self.alpha*(sum(x*x for x in negative) - sum(lo*hi for lo, hi in zip(lower, upper)))
        return scope, bound


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--receipt", type=Path, default=RECEIPT)
    parser.add_argument("--grid-order", type=int, default=120)
    parser.add_argument("--panels", type=int, default=600)
    parser.add_argument("--coarse-controls", action="store_true",
                        help="report the three original failing cells without certifying a cover")
    args = parser.parse_args()
    if args.grid_order < 1 or args.panels < 1:
        parser.error("Choose positive grid and panel counts")
    ctx.prec = 128
    oracle = Oracle(args.grid_order, args.panels)
    tape = read_receipts(args.receipt)
    records = tape["coarse_controls"] if args.coarse_controls else tape["cover"]
    if not records:
        raise ValueError("Empty price receipt")
    scopes, bounds = [], []
    for spec in records:
        scope, bound = oracle.verify(spec)
        if not args.coarse_controls and not bound < 0:
            raise ValueError(f"Unverified Stage 74 cell {scope}: {bound}")
        scopes.append(scope)
        bounds.append(bound.upper())
        print("Stage 74 cell", *map(str, scope), "upper on X/d", bound.upper(), flush=True)
    print("Largest upper on X/d", max(bounds), "at", scopes[bounds.index(max(bounds))], flush=True)
    if not args.coarse_controls:
        missing = uncovered_cells(scopes, oracle.amplitude_max)
        print("Verified cells", len(scopes), "open arrangement cells", len(missing), flush=True)
        if missing:
            raise ValueError("The verified receipts leave an open Stage 74 region")


if __name__ == "__main__":
    main()
