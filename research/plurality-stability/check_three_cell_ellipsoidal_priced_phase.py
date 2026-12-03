"""Directed phase bootstrap with priced odd and even tilted moments."""

from fractions import Fraction
from hashlib import sha256
from math import comb, factorial
from pathlib import Path
from unittest.mock import patch

from flint import arb, arb_mat
import numpy as np

import check_three_cell_ellipsoidal_coupled_phase as coupled
import check_three_cell_mixed_sine_moments as mixed
import check_three_cell_positive_slack_extraction as positive


base = coupled.base
exact = coupled.exact
parabolic = coupled.parabolic
ellipsoidal = parabolic.joint.ellipsoidal
TILTED_ORDERS = tuple(sorted({1, *base.TILTS, *coupled.phase.EVEN_ORDERS}))
ORIGINAL_BANK = parabolic.ReusedProbeBank
RECEIPT = Path(__file__).with_name("three_cell_ellipsoidal_priced_phase_verification.json.xz")


class TiltMeanBank(ORIGINAL_BANK):
    """Bound each tilted mean by the current residual ellipsoid."""

    def prepare(self, row, roots, coefficients, tt, uu, ww, image, norm,
                delta, excess, residual, tail):
        super().prepare(row, roots, coefficients, tt, uu, ww, image, norm,
                        delta, excess, residual, tail)
        degrees = TILTED_ORDERS[1:]
        n = len(roots)
        gram = base.restricted.centered_gram([root**2 for root in roots], tt, uu, ww)
        compressed = gram - image*image.transpose()/norm
        threshold = 2-tail-arb(1)/100000
        resolvent = -compressed
        for i in range(n):
            resolvent[i, i] += threshold
        scales = {j: base.normalization(j)*roots[j] for j in degrees}
        projected = arb_mat(n, len(degrees), [
            compressed[i, j]/scales[j] for i in range(n) for j in degrees
        ])
        trial = np.linalg.solve(ellipsoidal.as_numpy(resolvent), ellipsoidal.as_numpy(projected))
        den = ellipsoidal.PRICE_DEN
        inverse = arb_mat(n, len(degrees), [
            arb(round(den*float(x)))/den for x in trial.flat
        ])
        product = resolvent*inverse
        error = projected-product
        self.tilted_mean_coefficients = {}
        for column, degree in enumerate(degrees):
            alpha = image[degree, 0]/(norm.sqrt()*scales[degree])
            norm_g = ellipsoidal.nonnegative_upper(compressed[degree, degree]/scales[degree]**2)
            correction = sum(
                2*projected[i, column]*inverse[i, column]
                -inverse[i, column]*product[i, column]
                +ellipsoidal.square_enclosure(error[i, column])/delta for i in range(n)
            )
            dual = ellipsoidal.nonnegative_upper((norm_g+correction)/threshold)
            self.tilted_mean_coefficients[degree] = (
                abs(alpha)+residual*norm_g.sqrt()/delta
                +(dual*(excess+residual**2/delta)).sqrt()
            ).upper()


def first_gain(stage):
    raw = arb(stage["mu_raw_profile_upper"]).upper()
    mean = arb(stage["mu_mean_upper"]).upper()
    combined = coupled.coupled_first_gain(stage)
    tables = (*coupled.modal.moments.CLAIMS, *coupled.EXTRA, *coupled.REFINED, *mixed.CLAIMS)
    for raw_cap, mean_cap, gain in tables:
        if raw <= base.enclose(Fraction(raw_cap)) and mean <= base.enclose(Fraction(mean_cap)):
            combined = max(combined, base.enclose(Fraction(gain)).lower())
    radius = (arb(2)/3).sqrt()
    q = coupled.qshape(raw, coupled.QUARTIC)
    if mean <= radius/2:
        q = max(q, (arb(4)/3-2*radius*mean+2*mean**2-3*raw).lower())
    s = (1-q/2).upper()
    negative = max(arb(0), (2*((arb.pi()/2*s.sqrt()).sin()**2/s-1)).lower())
    theta = base.enclose(positive.FRACTION)
    extracted = (theta*combined+(1-theta)*negative).lower()
    return max(exact.first_gain_bound(stage), extracted)


def certify_slab(left, right, declared_stages=None, declared_fields=None, *,
                 use_tilt_means=True):
    base.ctx.prec = base.cc10.PRECISION
    minorants = coupled.bounds()
    state = {}

    def build_bank(*args):
        bank = (TiltMeanBank if use_tilt_means else ORIGINAL_BANK)(*args)
        state["bank"] = bank
        return bank

    def begin_stage(stage, bounds):
        state["amplitude"] = base.enclose(Fraction(stage["amplitude_bound"]))
        stage["mu_raw_profile_upper"] = min(stage["mu_raw_profile_upper"],
                                            base.central.upper_float(bounds[1]))

    def quartic(degree, raw):
        q = coupled.qshape(raw, coupled.QUARTIC)
        if use_tilt_means:
            coefficient = state["bank"].tilted_mean_coefficients[degree]
            mean = (state["amplitude"]*coefficient).upper()
            simplex_radius = (arb(2)/3).sqrt()
            if mean <= simplex_radius/2:
                joint = (arb(4)/3-2*simplex_radius*mean+2*mean**2-3*raw.upper()).lower()
                q = max(q, joint)
        return q

    def odd(degree, raw):
        return coupled.gain(degree, quartic(degree, raw), minorants)

    def even(bounds, raw_first, rho):
        raw = {j: value.upper() for j, value in bounds.items()}
        raw[1] = arb(raw_first).upper()
        gains = {}
        for degree in coupled.phase.EVEN_ORDERS:
            normalization = base.normalization(degree)
            interpolation = (
                base.normalization(degree-1)*base.normalization(degree+1)
            ).sqrt()/normalization
            upper = min(raw[degree], (interpolation*(raw[degree-1]*raw[degree+1]).sqrt()).upper())
            s = (1-quartic(degree, upper)/2).upper()
            if not 0 < s <= 1:
                raise ValueError("The even phase test requires a unit-interval argument")
            frequency = (
                rho**(degree-1)*normalization**2*comb(degree, (degree-2)//2)
                /(2*arb.pi()*factorial(degree))
            )
            gains[degree] = 4*frequency*(arb.pi()*s.sqrt()).sin()**2/s
        return gains

    certify = base.rescale(exact.CERTIFY, "<priced odd and even phase comparison>", {
        '        bounds,prices=stage["priced_bounds"]': (
            '        bounds,prices=stage["priced_bounds"]\n'
            '        begin_stage(stage,bounds)'
        ),
        'quartic_ratio(bounds[order])*enclose(ODD_FACTORS[order])': 'odd(order,bounds[order])',
    })
    certify.__globals__.update(begin_stage=begin_stage, odd=odd, even_gains_bound=even)
    with (
        patch.object(exact, "CERTIFY", certify),
        patch.object(parabolic, "ReusedProbeBank", build_bank),
        patch.object(coupled.modal, "first_gain", first_gain),
        patch.object(base, "TILTS", TILTED_ORDERS),
        patch.dict(ellipsoidal.flat_triangle.__globals__, {"TILTS": TILTED_ORDERS}),
    ):
        result = coupled.modal.certify_slab(left, right, declared_stages, declared_fields)
    result["joint_tilted_means"] = use_tilt_means
    return result


def pins():
    paths = (Path(__file__), Path(mixed.__file__), mixed.RECEIPT,
             Path(positive.__file__), positive.RECEIPT)
    return coupled.pins() | {path.name: sha256(path.read_bytes()).hexdigest() for path in paths}


def replay_one(record):
    left, right = map(Fraction, record["rho"])
    check = certify_slab(left, right, record["stages"], record["ellipsoid_fields"],
                         use_tilt_means=record["joint_tilted_means"])
    if check != record:
        raise ValueError("The priced tilted comparison differs from the retained receipt")
    return check


verify = base.rescale(base.verify, "<priced tilted comparison verify>", {})
verify.__globals__.update(pins=pins, replay_one=replay_one)
main = base.rescale(base.main, "<priced tilted comparison command>", {})
main.__globals__.update(RECEIPT=RECEIPT, certify_slab=certify_slab, verify=verify, pins=pins)


if __name__ == "__main__":
    main()
