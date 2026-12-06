"""Directed constants for quadratic winner width transport into TA15."""
import json
from fractions import Fraction as Q

from flint import arb, ctx

from check_three_cell_asymmetric_995_tail import interval as A
from check_three_cell_independent_tail_995 import RIGHT, TAIL
from check_three_cell_signed_two_mode_no_go_995 import INPUT


def main():
    ctx.prec = 130
    fixture = json.loads(INPUT.read_text())
    widths = list(map(Q, fixture["single_label_mass"]))[:TAIL]
    survival = list(map(Q, fixture["survival"]))
    assert survival[TAIL] == Q(3,4)
    assert min(x for x in widths if x > 0) > Q(".00028")
    amplitude = Q(".00022")
    assert min((1-x)/2 for x in widths) > Q(3,2)*amplitude

    pi = arb.pi()
    u = A(RIGHT)
    core = -A(survival[TAIL]).log()
    weighted_radius = (pi/2).sqrt()*core.sqrt().erf()-A(survival[TAIL])*(2*core).sqrt()
    coefficient = 8*pi*u*weighted_radius/(2*pi*(1-u*u)).sqrt()
    assert coefficient < A(Q("12.283"))

    mismatch = A(Q(3,2)*amplitude)
    debit = coefficient*mismatch**2
    margin = A(Q("1.4e-6"))-debit
    assert debit < A(Q("1.337574e-6"))
    assert margin > A(Q("6.2e-8"))
    print("WT2 radial transfer coefficient",coefficient.upper(),
          "debit",debit.upper(),"joined deficit",margin.lower())


if __name__=="__main__":
    main()
