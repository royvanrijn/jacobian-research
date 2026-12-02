#!/usr/bin/env python3
"""Verify terminal-fifteen fixed-ray separation of ordinary Gaussian references."""

from fractions import Fraction as Q

from verify_multivariate_terminal_nine_high_curvature import anchor_value
from verify_multivariate_terminal_seven_private_rows import verify_annulus
from verify_multivariate_terminal_six_joint_ray_bands import radial_replay
from verify_multivariate_terminal_six_private_angles import require
from verify_multivariate_terminal_thirteen_high_curvature import coefficient_box


ORDERS = (14, 15)
RAY_DENOMINATOR = 1000000
# Increasing gaps, decreasing gaps, shared loss, ray numerators, radial cells.
CASES = (
    ((), (), Q(8),
     (974977, 907141, 785284, 638144, 448838, 263395, 28511, -184017, -389547, -582558, -742300, -869886, -955200), 168),
    ((1,), (), Q('11/2'),
     (975010, 907141, 785559, 638144, 449499, 263395, 31620, -180959, -387091, -582558, -741208, -869886, -955768), 174),
    ((1, 1, 1, 1), (), Q(0),
     (975729, 907141, 789392, 640990, 454783, 266680, 35765, -174837, -383401, -577974, -737918, -867391, -954054), 142),
    ((1, 1), (1, 1), Q(0),
     (976373, 907141, 794277, 643828, 465303, 266680, 47159, -168710, -374767, -568753, -730174, -858486, -948718), 60),
    ((1, 1, 1), (1,), Q(0),
     (976277, 907141, 793196, 643828, 463336, 266680, 46123, -171774, -376002, -568753, -731286, -861058, -949325), 84),
    ((3,), (), Q('5/8'),
     (975076, 905451, 785284, 640990, 448838, 266680, 30584, -174837, -388319, -584843, -742300, -871125, -959102), 182),
    ((1, 1, 1), (), Q('9/8'),
     (975010, 905451, 785284, 638144, 448838, 263395, 30584, -177899, -387091, -584843, -742300, -871125, -958555), 186),
    ((1, 2), (), Q('7/8'),
     (975043, 905451, 785284, 640990, 448838, 266680, 30584, -174837, -387091, -584843, -742300, -871125, -959102), 186),
    ((1, 1), (), Q('13/4'),
     (975043, 905451, 785833, 640990, 449499, 263395, 31620, -177899, -387091, -582558, -741208, -871125, -956894), 176),
    ((2,), (), Q('23/8'),
     (974945, 905451, 785008, 640990, 448838, 263395, 30584, -177899, -387091, -582558, -741208, -869886, -958005), 190),
    ((1,), (1,), Q('23/8'),
     (975076, 907141, 787479, 638144, 454124, 263395, 34729, -180959, -383401, -577974, -736818, -866135, -952893), 164),
    ((1, 1), (1,), Q('3/8'),
     (975010, 905451, 787753, 638144, 454783, 263395, 36801, -177899, -382169, -577974, -735715, -867391, -952893), 172),
    ((2,), (1,), Q(0),
     (974977, 903746, 787479, 640990, 454783, 263395, 37837, -177899, -380937, -577974, -735715, -867391, -952893), 176),
)


def verify_case(increasing, decreasing, strength, numerators, expected_cells):
    cosines = tuple(Q(value, RAY_DENOMINATOR) for value in numerators)
    knots = (Q(1), *cosines, Q(-1))
    require(len(cosines) == ORDERS[-1] - 2, "ray count")
    require(all(left > right for left, right in zip(knots, knots[1:])), "strict ray order")
    radial_cells = anchor_checks = 0
    for order in ORDERS:
        box = coefficient_box(order, increasing, decreasing, strength)
        verify_annulus(box, order)
        for boundary, cosine in enumerate(knots):
            root_count = (boundary + (order % 2)) // 2
            require((-1)**root_count * anchor_value(order, cosine) > 0,
                    ("binomial anchor", order, boundary, cosine))
            anchor_checks += 1
        for cosine in cosines:
            cells = radial_replay(order, box, (cosine, cosine))
            require(cells is not None,
                    ("unresolved ray", increasing, decreasing, strength, order, cosine))
            radial_cells += cells
    require(radial_cells == expected_cells,
            ("radial cell count", increasing, decreasing, radial_cells))
    return radial_cells, anchor_checks


def main():
    radial_cells = anchor_checks = 0
    for case in CASES:
        cells, signs = verify_case(*case)
        radial_cells += cells
        anchor_checks += signs
    print(f"Verified {len(CASES)} cases, {radial_cells} radial cells, "
          f"and {anchor_checks} anchor signs.")


if __name__ == "__main__":
    main()
