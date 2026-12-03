#!/usr/bin/env python3
"""Replay the conditional signed spectral sine support at stage nine of 157/200."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from hashlib import sha256
import json
import lzma
from pathlib import Path

from flint import arb, arb_mat, arb_poly, ctx

import check_three_cell_profile_sine as proof
from check_three_cell_ellipsoidal_phase_tilts import nonnegative_upper, square_enclosure
from check_three_cell_full_tilted_residual_metric import EXAMPLE, verify_low_amplitude
from check_three_cell_restricted_profile_rho75 import centered_gram
import prove_coupled_sine_floor as floor
from three_cell_sine_full_resolvent import full_resolvent


RECEIPT = Path(__file__).with_name("three_cell_signed_spectral_sine_support_verification.json.xz")
RATE = Fraction(157, 200)
GAIN = Fraction(47, 20)
CUT = Fraction(199, 1000)
RESERVE = Fraction(1, 100_000)
FULL_PRICE = Fraction(79, 25)
FIELD_DENOMINATOR = 1 << 28
INVERSE_DENOMINATOR = 1 << 46
PRICE_DENOMINATOR = 1 << 27


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def pins():
    import check_three_cell_ellipsoidal_phase_tilts as phase
    import check_three_cell_full_tilted_residual_metric as low
    import check_three_cell_profile_sine_mean_cap as mean
    import check_three_cell_restricted_profile_rho75 as restricted
    import three_cell_sine_full_resolvent as resolvent
    sources = (Path(__file__), EXAMPLE, *(Path(module.__file__) for module in
               (proof, phase, low, mean, restricted, floor, resolvent)))
    return {path.name: digest(path) for path in sources}


def dot(left, right):
    return sum(a*b for a, b in zip(left, right, strict=True))


def squared_norm(vector):
    return sum(square_enclosure(value) for value in vector)


def field_gram(stage):
    bank, spectrum = stage["bank"], stage["spectrum"]
    weights = list(map(proof.a_row, spectrum["mode_weights"]))
    if not all(weight > 0 for weight in weights):
        raise ValueError("Nonpositive finite kernel weight")
    tt = list(map(proof.a_row, spectrum["tt"]))
    uu = list(map(proof.a_row, spectrum["uu"]))
    ww = proof.a_row(spectrum["ww"])
    norm = proof.a_row(bank["norm"])
    if not (ww > 0 and norm > 0):
        raise ValueError("Nonpositive balance or modal normalization")
    beta = arb_mat(len(weights), 1, list(map(proof.a_row, spectrum["image"])))/norm.sqrt()
    gram = centered_gram(weights, tt, uu, ww) - beta*beta.transpose()
    threshold = (2-proof.a_row(spectrum["tail"]).upper()-proof.exact(RESERVE)).lower()
    system = -gram
    for i in range(len(weights)):
        system[i, i] += threshold
    return weights, beta, gram, threshold, system


def verified_field(stage, witness):
    weights, beta, gram, threshold, system = field_gram(stage)
    size = len(weights)
    coefficients = witness["coefficients"]
    if not 0 < len(coefficients) <= size or any(
        len(row) != 2 or not all(type(value) is int for value in row) for row in coefficients
    ):
        raise ValueError("Invalid signed field coefficients")
    signed = [[u, v, -u-v] for u, v in coefficients] + [[0, 0, 0]]*(size-len(coefficients))
    queries = arb_mat(size, 4, [
        value
        for i, row in enumerate(signed)
        for value in [*(arb(x)/FIELD_DENOMINATOR for x in row), beta[i, 0]]
    ])
    scale = witness["positive_scale"]
    if len(scale) != size or any(type(value) is not int or value <= 0 for value in scale):
        raise ValueError("Invalid positive diagonal scaling")
    delta = arb(3)/4
    if not threshold > delta:
        raise ValueError("The adverse threshold is too small")
    for i in range(size):
        row_sum = sum(abs(gram[i, j]).upper()*scale[j] for j in range(size))
        if not row_sum <= (threshold-delta)*scale[i]:
            raise ValueError(f"The directed spectral gap failed in row {i}")
    proposed = witness["inverse_numerators"]
    if len(proposed) != 4*size or not all(type(value) is int for value in proposed):
        raise ValueError("Invalid fixed inverse witness")
    solution = arb_mat(size, 4, [arb(value)/INVERSE_DENOMINATOR for value in proposed])
    right_side = gram*queries
    applied = system*solution
    error = right_side-applied
    residual_norm = [
        sum(square_enclosure(abs(error[i, j]).upper()) for i in range(size)).sqrt().upper()
        for j in range(4)
    ]
    tested = (queries.transpose()*right_side+right_side.transpose()*solution
              +solution.transpose()*right_side-solution.transpose()*applied)/threshold

    def metric_entry(i, j):
        radius = (residual_norm[i]*residual_norm[j]/(threshold*delta)).upper()
        entry = tested[i, j]+(-radius).union(radius)
        if not entry.is_finite():
            raise ValueError("Nonfinite compressed inverse entry")
        return entry

    variance = nonnegative_upper(sum(metric_entry(i, i) for i in range(3)))
    growth = nonnegative_upper((beta.transpose()*beta)[0, 0]-threshold+metric_entry(3, 3))
    modal = beta.transpose()*queries
    center = [modal[0, i]+metric_entry(i, 3) for i in range(3)]
    polynomials = [
        [weights[j].sqrt()*queries[j, i] for j in range(len(coefficients))]
        for i in range(3)
    ]
    return center, (variance*growth).sqrt().upper(), polynomials


class SignedFieldOracle(proof.SupportOracle):
    def __init__(self, stage, rate, panels, grid, field):
        super().__init__(stage, rate, panels, grid)
        self.field_center, self.field_radius, coefficients = field
        y = arb_poly([0, 1])
        polynomials = [2*y*arb_poly(row) for row in coefficients]
        step = self.rad/panels
        samples = []
        for i in range(panels+1):
            t = i*step
            samples.extend(self.samples[i, j] for j in range(4))
            samples.extend(poly(t)*(-t*t).exp() for poly in polynomials)
        self.samples = arb_mat(panels+1, 7, samples)
        self.field_error = arb(0)
        for poly in polynomials:
            derivative = poly.derivative()
            second = derivative.derivative()-4*y*derivative+(4*y*y-2)*poly
            for i in range(panels):
                panel = (i*step).union((i+1)*step).nonnegative_part()
                self.field_error += abs(second(panel)*(-panel*panel).exp()).upper()
        self.field_error = (self.field_error*step**3/8).upper()
        self.field_tail = sum(
            abs(value)*(self.rad**2).gamma_upper(arb(j+2)/2)
            for row in coefficients for j, value in enumerate(row)
        ).upper()

    def integral(self, center, prices, q):
        residual_price = prices[0]
        balance = proof.direction_prices(prices[1:3])
        modal = proof.direction_prices(prices[3:5])
        mean = proof.direction_prices(prices[5:7])
        field_price, raw_price = prices[7:9]
        sine = [2*u-price for u, price in zip(center, prices[9:12], strict=True)]
        mean_factor = arb(5)/4+q
        raw_factor = arb(11)/4+q-raw_price
        if not (residual_price >= 0 and field_price >= 0 and raw_price >= 0 and raw_factor >= 0):
            raise ValueError("Invalid nonnegative residual, field or raw price")
        radius = (arb(2)/3).sqrt()
        constant = mean_factor*squared_norm(mean)-squared_norm(center)
        columns = [[] for _ in range(7)]
        for z, size, sines in self.parameters:
            columns[0].append(dot(sine, sines)+raw_factor*size-2*mean_factor*dot(mean, z))
            columns[1].append(-residual_price*size)
            columns[2].append(-dot(modal, z))
            columns[3].append(-dot(balance, z))
            for i in range(3):
                columns[4+i].append(-field_price*z[i])

        table = self.samples*arb_mat(7, len(self.parameters), sum(columns, []))
        values = [max(table[i, j].upper() for j in range(table.ncols()))
                  for i in range(table.nrows())]
        integral = (sum(values[1:-1])+(values[0]+values[-1])/2)*self.rad/self.count
        modal_norm = squared_norm(modal).sqrt()*radius
        balance_norm = squared_norm(balance).sqrt()*radius
        quadrature = (self.errors[0]*max(abs(value).upper() for value in columns[0])
                      +self.errors[1]*residual_price*radius*radius
                      +(self.errors[2]+self.errors[3])*modal_norm
                      +self.errors[4]*balance_norm+field_price*radius*self.field_error)
        sine_curvature = max(arb(0), *(value.upper() for value in sine))
        interpolation = (arb.pi()**2*sine_curvature+2*residual_price*self.weight_mass)/(3*self.grid**2)
        tail_first = (sum(abs(value).upper() for value in sine)+raw_factor*radius*radius
                      +2*mean_factor*squared_norm(mean).sqrt()*radius)
        tail = (tail_first*self.first_tail+balance_norm*self.ordinary_tail
                +modal_norm*self.weight_tail.sqrt()+field_price*radius*self.field_tail)
        value = constant+integral+quadrature+interpolation+tail
        if not value.is_finite():
            raise ValueError("Nonfinite priced integral")
        return value.upper()


def box_upper(oracle, stage, box, prices):
    center = [(proof.exact(lo)+proof.exact(hi))/2 for lo, hi in box[:3]]
    sine_remainder = sum(square_enclosure(proof.exact((hi-lo)/2)) for lo, hi in box[:3])
    sine_charge = sum(
        max((price*proof.exact(lo)).upper(), (price*proof.exact(hi)).upper())
        for price, (lo, hi) in zip(prices[9:12], box[:3], strict=True)
    )
    raw_charge = prices[8]*proof.exact(stage["mu_raw_profile_upper"])
    modal = proof.direction_prices(prices[3:5])
    modal = [value+prices[7]*field for value, field in zip(modal, oracle.field_center, strict=True)]
    left, right = [proof.exact(v)*arb.pi()/3 for v in box[4]]
    slope = proof.angular_upper(modal, left, right)+prices[7]*oracle.field_radius
    residual = proof.exact(stage["squared_ratio_upper"])
    amplitudes = [proof.exact(CUT+v*(Fraction(stage["amplitude_bound"])-CUT)) for v in box[3]]
    radial_charge = max((prices[0]*(1+residual)*a*a+a*slope).upper() for a in amplitudes)
    return (oracle.integral(center, prices, proof.exact(GAIN))+sine_remainder
            +sine_charge+raw_charge+radial_charge).upper()


def check_analytic(stage, leaves):
    if not 9*(arb(3).sqrt()/2-arb.pi()/6) > 3:
        raise ValueError("The sine tangent lacks the required curvature")
    for cell in leaves:
        box = proof.decode_box(cell)
        lo = [a for a, _ in box[:3]]
        hi = [b for _, b in box[:3]]
        raw = min(
            proof.exact(stage["mu_raw_profile_upper"]).upper(),
            proof.exact(Fraction(2, 3)-sum(lo)/4).upper(),
            proof.exact(Fraction(2, 3)-max(lo)/2).upper(),
            ((3*arb(3).sqrt()/2-proof.exact(sum(lo)))/3).upper(),
        )
        if not (raw < 0 or proof.exact(sum(value*value for value in hi))
                +(arb(11)/4+proof.exact(GAIN))*raw < arb(9)/4):
            raise ValueError("Unverified analytic box")


def check_chunk(job):
    stage, witness, leaves, offset = job
    ctx.prec = 128
    field = verified_field(stage, witness)
    oracles = {}
    worst = arb(0)
    for i, (encoded, multipliers) in enumerate(leaves, start=offset):
        if len(multipliers) != 12 or not all(type(value) is int for value in multipliers):
            raise ValueError(f"Invalid dyadic price in leaf {i}")
        prices = [arb(value)/PRICE_DENOMINATOR for value in multipliers]
        box = proof.decode_box(encoded)
        for panels, grid in ((460, 56), (900, 110), (1900, 165)):
            if (panels, grid) not in oracles:
                oracles[panels, grid] = SignedFieldOracle(
                    stage, proof.exact(RATE), panels, grid, field
                )
            value = box_upper(oracles[panels, grid], stage, box, prices)
            if value < arb(9)/4:
                break
        else:
            raise ValueError(f"Unverified priced leaf {i}: {value}")
        worst = max(worst, value)
    return proof.phase.base.central.upper_float(worst)


def verify_stage(stage, rate, stage_index, reserve, tape, workers):
    """Use this gain only with the exact live conditional bootstrap state."""
    if (
        rate != RATE or stage_index != 9 or reserve != RESERVE
        or tape["scope"] != [str(RATE), 9, str(RESERVE)]
        or stage != tape["stage"]
    ):
        raise ValueError("The signed support belongs to a different bootstrap stage")
    if not CUT < Fraction(stage["amplitude_bound"]):
        raise ValueError("Invalid low-amplitude branch")
    ctx.prec = 128
    floor.certify_pointwise()
    floor.certify_gains()
    ellipse = full_resolvent(proof.exact(RATE), stage, proof.exact(FULL_PRICE),
                             reserve=proof.exact(RESERVE))
    verify_low_amplitude(stage, proof.exact(CUT), GAIN, *ellipse[:3])
    cover = tape["cover"]
    priced, analytic = cover["passed"], cover["rejected"]
    if (len(priced), len(analytic)) != (2155, 20):
        raise ValueError("The cover has a different leaf inventory")
    proof.check_cover_partition(priced, analytic)
    check_analytic(stage, analytic)
    count = (len(priced)+workers-1)//workers
    jobs = [(stage, tape["witness"], priced[i:i+count], i) for i in range(0, len(priced), count)]
    if workers == 1:
        worst = max(map(check_chunk, jobs))
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            worst = max(pool.map(check_chunk, jobs))
    if not proof.exact(worst) < proof.exact("281/125"):
        raise ValueError(f"The comparison misses the retained margin: {worst}")
    return worst


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()
    if args.workers <= 0:
        raise ValueError("The replay needs at least one worker")
    tape = json.loads(lzma.decompress(RECEIPT.read_bytes()))
    if tape["pins"] != pins():
        raise ValueError("A source or reference-stage digest changed")
    stage = tape["stage"]
    example = json.loads(lzma.decompress(EXAMPLE.read_bytes()))
    example_rate = Fraction(example.pop("rho"))
    example_index = example.pop("stage_index")
    for key in ("bank", "spectrum"):
        if any(stage[key].get(name) != value for name, value in example.pop(key).items()):
            raise ValueError("The modal and spectral inputs differ from the reference state")
    if any(stage.get(name) != value for name, value in example.items()):
        raise ValueError("The conditional bounds differ from the reference state")
    upper = verify_stage(stage, example_rate, example_index, RESERVE, tape, args.workers)
    print(f"Conditional stage 9 at {RATE}: gain {GAIN}, support upper {upper:.12g}")
    print("Replayed all 2,155 priced leaves, 20 analytic leaves and the low-amplitude branch.")


if __name__ == "__main__":
    main()
