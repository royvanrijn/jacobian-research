#!/usr/bin/env python3
"""Replay the coupled modal coefficient bound in (AM5)–(AM7)."""

from fractions import Fraction
import json
import lzma

from flint import arb, arb_mat

import check_three_cell_adverse_modal_slice as base


def signed_schur(matrix, mode, variance, loss, charge):
    """Keep the free modal coefficient as the last variable."""
    n = matrix.nrows()
    arrow = arb_mat(n + 1, n + 1)
    for i in range(n):
        for j in range(n):
            arrow[i, j] = matrix[i, j]
        cross = -(1 - loss) * mode[i] / variance
        arrow[i, n] = arrow[n, i] = cross
    arrow[n, n] = (1 - loss) / variance + charge
    return base.cr.compare.ldlt_margin(arrow)


def radial_charge(gram, trial):
    image = gram * trial
    length_sq = (trial.transpose() * image)[0, 0]
    if not length_sq > 0:
        raise ValueError("Degenerate modal direction")
    rayleigh = (image.transpose() * image)[0, 0] / length_sq
    residual_sq = (image.transpose() * gram * image)[0, 0] / length_sq - rayleigh**2
    cross = max(arb(0), residual_sq.upper())
    charge = (rayleigh - arb(123)/100 + cross/(arb(3)/100)).upper()
    if not charge < arb(22)/15:
        raise ValueError(f"Inconclusive radial modal charge: {charge}")
    return rayleigh, cross, charge


def centered_label_cap(coefficients):
    """Largest diagonal coefficient after compressing to sum-zero labels."""
    mean = sum(coefficients)/3
    return (mean + (sum((x-mean)**2 for x in coefficients)/6).sqrt()).upper()


SIGNED_CHARGES = (arb(15)/16, arb(11)/16, arb(11)/16)
TOTAL_CHARGE = Fraction(7, 3)


# Reuse the frozen reference enclosure and within-cell estimates. Keep
# the modal coordinate and compress the three resulting label bounds.
signed = base.cr.base.rescale(base.signed_cap, "<signed modal extension>", {
    "pivot=cr.compare.ldlt_margin(Z)": "pivot=signed_schur(Z,m0,d1,delta,SIGNED_CHARGES[label])",
})
signed.__globals__.update(signed_schur=signed_schur, SIGNED_CHARGES=SIGNED_CHARGES)

evaluate = base.cr.base.rescale(base.evaluate, "<adverse cell modal extension>", {
    "    norm=arb(signed[\"augmented_norm\"]).upper()\n"
    "    c_head=(arb(1)/10+norm+norm**2/(arb(3)/100)).upper()": (
        "    k_label=centered_label_cap([arb(x).upper() for x in signed['per_label']])\n"
        "    if not k_label+arb(123)/100-cr.enclose(MU) < -arb(3)/20:\n"
        "        raise ValueError('Insufficient curvature after the joint radial cross charge')\n"
        "    rayleigh,cross,radial=radial_charge(gram,trial)\n"
        "    c_head=cr.enclose(TOTAL_CHARGE)\n"
        "    if not centered_label_cap(SIGNED_CHARGES)+radial < c_head:\n"
        "        raise ValueError('Inconclusive joint modal charge')"
    ),
    "EPSILON=Fraction(1,10)": "EPSILON=Fraction(3,20)",
    "signed={k:v for k,v in signed.items() if k!=\"perron\"},": (
        "signed={k:v for k,v in signed.items() if k!=\"perron\"},\n"
        "        rayleigh=str(rayleigh),radial_cross_sq=str(cross),radial_charge=str(radial),"
    ),
})
evaluate.__globals__.update(
    signed_cap=signed,
    radial_charge=radial_charge,
    centered_label_cap=centered_label_cap,
    SIGNED_CHARGES=SIGNED_CHARGES,
    TOTAL_CHARGE=TOTAL_CHARGE,
    MODAL_RADIUS=Fraction(1, 100),
)


def main():
    with lzma.open(base.RECEIPT, "rt", encoding="utf-8") as handle:
        retained = json.load(handle)
    if retained["source_sha256"] != base.pins():
        raise ValueError("Pinned reference inputs changed")
    witness = retained["witness"]
    result = evaluate(witness)
    price_sq = sum((arb(x)/base.DENOMINATOR)**2 for x in witness["reference"]["pi"])
    radius = arb(24)/1000
    charge = base.cr.enclose(TOTAL_CHARGE)
    shifted_upper = arb(result["tangent"]["upper"]) + charge*radius**2 - price_sq/(4*charge)
    if not shifted_upper < -arb(1)/2000:
        raise ValueError(f"Inconclusive shifted modal ball: {shifted_upper}")
    if not price_sq.sqrt()/(2*charge) + arb(1)/100 < radius:
        raise ValueError("The original-center ball is outside the shifted ball")
    slope = (arb(8)/3) * (arb(781)/1000)**3
    if not shifted_upper + slope/10000 < -arb(1)/3000:
        raise ValueError("The adjacent rate error exceeds the conditional margin")
    d = 1 - base.cr.enclose(base.RATE)**2
    uniform_upper = shifted_upper*d/(1+d) + slope/10000
    if not uniform_upper < -arb(1)/100000:
        raise ValueError("Inconclusive adjacent rate comparison without the adverse condition")
    center_radius = arb(7)/250
    center_upper = (
        arb(result["tangent"]["upper"]) + charge*center_radius**2 - price_sq/(4*charge)
    ) * d/(1+d)
    if not center_upper < -arb(1)/100000:
        raise ValueError("Inconclusive larger center-rate ball")
    result["band_arc_excess_upper"] = str(uniform_upper.upper())
    result["larger_center_arc_excess_upper"] = str(center_upper.upper())
    result["shifted_ball_radius"] = "24/1000"
    result["shifted_ball_upper"] = str(shifted_upper.upper())
    print({k:v for k,v in result.items() if k not in {"witness","source_sha256"}})


if __name__ == "__main__":
    main()
