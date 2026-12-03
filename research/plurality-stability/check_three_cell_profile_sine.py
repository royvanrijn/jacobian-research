"""Replay a finite priced sine cover inside the direct three-cell comparison."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import prod
from pathlib import Path
from unittest.mock import patch
import json
import lzma

from flint import arb, arb_mat, arb_poly, ctx

import check_three_cell_ellipsoidal_additive_phase as phase

RATE = Fraction(77, 100)
RECEIPT = Path(__file__).with_name("three_cell_profile_sine_verification_77.json.xz")
SUPPORT = Path(__file__).with_name("three_cell_profile_sine_support_77.json.xz")
STATE_KEYS = ("amplitude_bound", "squared_ratio_upper", "mu_raw_profile_upper",
              "mu_mean_upper")
SHIFTED = phase.proof.exact.shifted

def exact(value):
    if isinstance(value,arb):
        return value
    v=Fraction.from_float(value) if isinstance(value,float) else Fraction(str(value))
    return arb(v.numerator)/v.denominator

def a_row(endpoints):
    lo,hi=(arb(u)*arb(2)**v for u,v in endpoints)
    return lo.union(hi)

def direction_prices(two):
    return [*two,-sum(two)]

class SupportOracle:
    """Directed radial integration of a priced pointwise triangle maximum."""

    def __init__(self, record, rate, count, triangle_grid):
        if type(count) is not int or count < 1 or type(triangle_grid) is not int or triangle_grid < 1:
            raise ValueError("The support grid must have positive integer dimensions")
        decay = 1 - rate**2
        y = arb_poly([0, 1])
        bank = record["bank"]
        row = arb_poly(list(map(a_row, bank["row"])))
        trial = arb_poly(list(map(a_row, bank["coefficients"])))
        norm = a_row(bank["norm"])
        center = a_row(bank["center"])
        self.rad = arb(8)
        self.grid = triangle_grid
        self.count = count
        # The modal density is the sum of the two centered trial terms.
        factors = (
            ((4 / arb.pi().sqrt()) * y**2, arb(1)),
            ((arb(1) / 2) * y**2 * row, arb(1)),
            ((2 / norm.sqrt()) * y * trial, arb(1)),
            ((-2 * center / norm.sqrt()) * y, decay),
            (2 * y, decay),
        )
        values = []
        step = self.rad / count
        for i in range(count + 1):
            t = i * step
            weights = [poly(t) * (-alpha * t * t).exp() for poly, alpha in factors]
            values.extend([weights[0], weights[1], weights[2] + weights[3], weights[4]])
        self.samples = arb_mat(count + 1, 4, values)
        self.errors = []
        for poly, alpha in factors:
            derivative = poly.derivative()
            second = derivative.derivative() - 4 * alpha * y * derivative
            second += (4 * alpha**2 * y * y - 2 * alpha) * poly
            error = arb(0)
            for i in range(count):
                x = (i * step).union((i + 1) * step).nonnegative_part()
                error += abs(second(x) * (-alpha * x * x).exp()).upper()
            self.errors.append((error * step**3 / 8).upper())

        cutoff = arb(10)
        outer_weight = arb(11) / 25
        outer_mass = (outer_weight * (-decay * cutoff**2).exp() / decay).upper()
        self.weight_tail = outer_mass
        for k, coefficient in enumerate(row.coeffs(), start=0):
            order = arb(k + 3) / 2
            mass = (self.rad**2).gamma_upper(order) - (cutoff**2).gamma_upper(order)
            self.weight_tail += (coefficient / 4 * mass).upper()
        interior_mass = sum(coefficient / 4 * (arb(k + 3) / 2).gamma()
                            for k, coefficient in enumerate(row.coeffs()))
        self.weight_mass = (interior_mass + outer_mass).upper()
        self.first_tail = (2 / arb.pi().sqrt() * (self.rad**2).gamma_upper(arb(3) / 2)).upper()
        self.ordinary_tail = ((-decay * self.rad**2).exp() / decay).upper()

        self.parameters = []
        for i in range(triangle_grid + 1):
            for j in range(triangle_grid + 1 - i):
                p = [arb(v) / triangle_grid for v in (i, j, triangle_grid - i - j)]
                z = [v - arb(1) / 3 for v in p]
                self.parameters.append((z, sum(v * v for v in z),
                                        [(arb.pi() * v).sin() for v in p]))

    def integral(self, u, prices, q):
        lam,*other=prices
        if not lam>=0:
            raise ValueError("The residual price must be nonnegative")
        mean_factor=arb(5)/4+q
        ell=arb(11)/4+q
        xi=direction_prices(other[:2])
        eta=direction_prices(other[2:4])
        mu=direction_prices(other[4:6])
        sqrt=lambda x: sum(v*v for v in x).sqrt()
        dot=lambda a,b: sum(x*y for x,y in zip(a,b,strict=True))
        d=(arb(2)/3).sqrt()
        const=mean_factor*sum(v*v for v in mu)-sum(v*v for v in u)
        col=[[],[],[],[]]
        for z,r,sines in self.parameters:
            col[0].append(2*dot(u,sines)+ell*r-2*mean_factor*dot(mu,z))
            col[1].append(-lam*r)
            col[2].append(-dot(eta,z))
            col[3].append(-dot(xi,z))
        table=self.samples*arb_mat(4,len(self.parameters),sum(col,[]))
        last=max(table[0,j].upper() for j in range(table.ncols()))
        sample_sum=last/2
        for i in range(1,self.count):
            sample_sum+=max(table[i,j].upper() for j in range(table.ncols()))
        sample_sum+=max(table[self.count,j].upper() for j in range(table.ncols()))/2
        integral=sample_sum*self.rad/self.count
        target_magnitude=max(abs(v).upper() for v in col[0])
        residual_magnitude=lam*d*d
        eta_magnitude=sqrt(eta)*d
        xi_magnitude=sqrt(xi)*d
        quadrature=(self.errors[0]*target_magnitude+self.errors[1]*residual_magnitude
                    +(self.errors[2]+self.errors[3])*eta_magnitude+self.errors[4]*xi_magnitude)
        shape_error=(2*arb.pi()**2*max(u)+2*lam*self.weight_mass)/(3*self.grid**2)
        target_tail=2*sum(u)+ell*d*d+2*mean_factor*sqrt(mu)*d
        tail=target_tail*self.first_tail+xi_magnitude*self.ordinary_tail+eta_magnitude*self.weight_tail.sqrt()
        return (const+integral+quadrature+shape_error+tail).upper(),[quadrature,shape_error,tail]

def angular_upper(eta, left, right):
    s6=arb(6).sqrt()
    s2=arb(2).sqrt()
    b=(2*eta[0]-eta[1]-eta[2])/s6
    d=(eta[1]-eta[2])/s2
    fl=b*left.cos()+d*left.sin()
    fr=b*right.cos()+d*right.sin()
    if b>=0 and d<=0:
        return fl.upper()
    if b<=0 and d>=0:
        return fr.upper()
    if b<=0 and d<=0:
        return max(fl.upper(),fr.upper())
    if b>=0 and d>=0:
        if -b*left.sin()+d*left.cos()<=0:
            return fl.upper()
        if -b*right.sin()+d*right.cos()>=0:
            return fr.upper()
    return (b*b+d*d).sqrt().upper()

def check_box(oracle,record,box,prices,q):
    u=[(exact(lo)+exact(hi))/2 for lo,hi in box[:3]]
    e=sum(((exact(hi)-exact(lo))/2)**2 for lo,hi in box[:3])
    a_lo,a_hi=map(exact,box[3])
    lo,hi=map(exact,box[4])
    lam=prices[0]
    h2=exact(record["squared_ratio_upper"])
    score,errors=oracle.integral(u,prices,q)
    eta=direction_prices(prices[3:5])
    slope=angular_upper(eta,lo,hi)
    return (score+e+max((lam*(1+h2)*a*a+a*slope).upper() for a in [a_lo,a_hi])).upper(),errors


def decode_box(box):
    return [tuple(map(Fraction, bounds)) for bounds in box]


def check_cover_partition(priced, analytic):
    boxes = [decode_box(box) for box, _ in priced]
    boxes += [decode_box(box) for box in analytic]
    if not all(len(box) == 5 and all(0 <= lo < hi <= 1 for lo, hi in box)
               for box in boxes):
        raise ValueError("Invalid support box endpoint")
    if any(all(max(a, c) < min(b, d) for (a, b), (c, d) in zip(x, y, strict=True))
           for x, y in combinations(boxes, 2)):
        raise ValueError("Support boxes overlap in their interiors")
    if sum(prod(hi - lo for lo, hi in box) for box in boxes) != 1:
        raise ValueError("Support boxes leave a gap")


def small_raw_branch(stage, q, low_raw, low_amplitude, rate):
    row = list(map(a_row, stage["bank"]["row"]))
    if not all(coefficient > 0 for coefficient in row):
        raise ValueError("The interior row must have positive coefficients")
    h2 = exact(stage["squared_ratio_upper"])
    ratio = 8 / (arb.pi().sqrt() * row[0])
    tail_ratio = (2 * 10 / arb.pi().sqrt()) * (-100 * rate**2).exp() / (arb(11) / 25)
    if not tail_ratio <= ratio:
        raise ValueError("The interior density ratio does not cover the flat tail")
    if not ratio * (1 + h2) * exact(low_amplitude)**2 <= exact(low_raw):
        raise ValueError("The small-amplitude raw moment exceeds the low-raw branch")
    low_stage = stage | {"mu_raw_profile_upper": phase.base.central.upper_float(exact(low_raw))}
    if not phase.parabolic_gain(low_stage) >= q:
        raise ValueError("The low-raw branch does not give the requested sine gain")


def check_analytic_box(encoded, stage, q, low_raw):
    checked = decode_box(encoded)
    lower_sine = [lo for lo, _ in checked[:3]]
    upper_sine = [hi for _, hi in checked[:3]]
    raw = min(exact(stage["mu_raw_profile_upper"]).upper(),
              exact(Fraction(2, 3) - sum(lower_sine) / 4).upper(),
              exact(Fraction(2, 3) - max(lower_sine) / 2).upper())
    upper_objective = exact(sum(value**2 for value in upper_sine)) + (arb(11) / 4 + q) * raw
    if not (raw < exact(low_raw) or upper_objective < arb(9) / 4):
        raise ValueError("The analytic support box has no verified exclusion")


def replay_support(stage, record):
    if stage != record["stage"]:
        raise ValueError("The support receipt does not match the live modal ellipsoid")
    price_denominator = 1 << 27
    gain = Fraction(record["gain"])
    low_raw = Fraction(record["low_raw"])
    low_amplitude = Fraction(record["low_a"])
    upper_amplitude = Fraction(stage["amplitude_bound"])
    if not (gain > 0 and 0 < low_raw < Fraction(2, 3)
            and 0 < low_amplitude < upper_amplitude):
        raise ValueError("Invalid support parameters")
    precision = ctx.prec
    try:
        ctx.prec = 128
        q = exact(gain)
        rate = exact(RATE)
        priced = record["cover"]["passed"]
        analytic = record["cover"]["rejected"]
        check_cover_partition(priced, analytic)
        small_raw_branch(stage, q, low_raw, low_amplitude, rate)
        for box in analytic:
            check_analytic_box(box, stage, q, low_raw)
        oracle = SupportOracle(stage, rate, record["panels"], record["grid"])
        worst = arb(0)
        for encoded, integer_prices in priced:
            if len(integer_prices) != 7 or not all(type(v) is int for v in integer_prices):
                raise ValueError("The support prices must be exact dyadic coordinates")
            box = decode_box(encoded)
            box[3] = tuple(low_amplitude + endpoint * (upper_amplitude - low_amplitude)
                           for endpoint in box[3])
            box[4] = tuple(exact(endpoint) * arb.pi() / 3 for endpoint in box[4])
            prices = [arb(value) / price_denominator for value in integer_prices]
            bound, _ = check_box(oracle, stage, box, prices, q)
            if not bound < arb(9) / 4:
                raise ValueError("A priced leaf does not verify the sine gain")
            worst = max(worst, bound.upper())
        result = [float(worst), len(priced), len(analytic)]
        if result != record["result"]:
            raise ValueError("The directed support replay differs from the retained receipt")
    finally:
        ctx.prec = precision
    return gain


def endpoints(value):
    out = []
    for bound in (value.lower(), value.upper()):
        mantissa, exponent = bound.man_exp()
        out.append([int(mantissa), int(exponent)])
    return out


def clipping_replay(records):
    """Apply only the supplied dyadic clipping prices after a directed check."""
    stages = iter(records)

    def verify(data, direction, bins, slope, incumbent):
        if (entries := next(stages, None)) is None:
            raise ValueError("The modal clipping tape ended early")
        for target, prices in entries:
            target = Fraction(target)
            if target not in SHIFTED.AMPLITUDE_TARGETS or not target < incumbent:
                raise ValueError("Invalid clipping target")
            if len(prices) != 3 or not all(type(v) is int for v in prices):
                raise ValueError("Clipping prices must be exact dyadic coordinates")
            if not SHIFTED.clip_lower_bound(data, direction, bins, target, prices) > slope**2:
                raise ValueError("Unverified directed clipping price")
            incumbent = target
        return incumbent

    def exhausted():
        if next(stages, None) is not None:
            raise ValueError("The clipping tape contains unused records")

    return verify, exhausted


def replay_comparison(comparison, support_records, clipping_cap):
    correlation = tuple(map(Fraction, comparison["rho"]))
    if correlation != (RATE, RATE):
        raise ValueError("This proof verifies the exact correlation 77/100")
    supports = {record["stage_index"]: record for record in support_records}
    if not supports or len(supports) != len(support_records):
        raise ValueError("Missing or repeated support activation stage")
    captured = {}
    consumed = set()
    retained_gain = Fraction(0)
    index = -1

    class TrialBank(phase.proof.TiltMeanBank):
        def prepare(self, row, roots, coefficients, tt, uu, ww, image, norm,
                    delta, excess, residual, tail):
            super().prepare(row, roots, coefficients, tt, uu, ww, image, norm,
                            delta, excess, residual, tail)
            center = sum(a * b for a, b in zip(coefficients, uu, strict=True)) / ww
            captured["bank"] = dict(row=list(map(endpoints, row)),
                                    coefficients=list(map(endpoints, coefficients)),
                                    center=endpoints(center), norm=endpoints(norm),
                                    delta=endpoints(delta), excess=endpoints(excess),
                                    residual=endpoints(residual), tail=endpoints(tail))

    def checked_extraction(stage):
        nonlocal index, retained_gain
        index += 1
        if index in supports:
            current = {key: stage[key] for key in STATE_KEYS}
            current["bank"] = captured["bank"]
            gain = replay_support(current, supports[index])
            if not gain > retained_gain:
                raise ValueError("A support activation must strengthen the retained coefficient")
            retained_gain = gain
            consumed.add(index)
        if retained_gain == 0:
            return phase.extracted(stage)
        # Each later stage is still a necessary condition on the same
        # hypothetical adverse profile. Reuse its proved combined first gain,
        # and recompute the separate negative reserve with the new caps.
        claim = (str(Fraction.from_float(stage["mu_raw_profile_upper"])),
                 str(Fraction.from_float(stage["mu_mean_upper"])), str(retained_gain))
        mixed = phase.proof.mixed
        with patch.object(mixed, "CLAIMS", mixed.CLAIMS + (claim,)):
            return phase.extracted(stage)

    with (patch.dict(phase.repricing.__globals__, extracted=checked_extraction,
                     TiltMeanBank=TrialBank),
          patch.object(SHIFTED, "clipping_cap", clipping_cap)):
        result = phase.certify_slab(*correlation, comparison["stages"],
                                    comparison["ellipsoid_fields"],
                                    use_tilt_means=comparison["joint_tilted_means"])
    if result != comparison or consumed != set(supports):
        raise ValueError("The full modal replay differs from its fixed receipt")
    return dict(rho=comparison["rho"], norm=comparison["total_upper"],
                stages=len(comparison["stages"]), sine_stages=sorted(consumed))


def read_receipt(path):
    return json.loads(lzma.decompress(path.read_bytes()))


def pins():
    own = Path(__file__)
    return phase.pins() | {own.name: sha256(own.read_bytes()).hexdigest()}


def verify(receipt_path, support_path):
    record = read_receipt(receipt_path)
    if record["source_sha256"] != pins():
        raise ValueError("The source checksums do not match the fixed proof")
    if record["support_sha256"] != sha256(support_path.read_bytes()).hexdigest():
        raise ValueError("The priced support receipt checksum does not match")
    support = read_receipt(support_path)
    if Fraction(support["rate"]) != RATE:
        raise ValueError("The support receipt has incorrect correlation scope")
    clipping, exhausted = clipping_replay(record["clipping"])
    result = replay_comparison(record["comparison"], support["checks"], clipping)
    exhausted()
    return result


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--receipt", type=Path, default=RECEIPT)
    parser.add_argument("--support", type=Path, default=SUPPORT)
    paths = parser.parse_args()
    print(json.dumps(verify(paths.receipt, paths.support), indent=2))


if __name__ == "__main__":
    main()
