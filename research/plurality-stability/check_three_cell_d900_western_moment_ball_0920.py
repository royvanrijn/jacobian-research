'''Verify five common D900 moment ellipsoids on [.892,.920].'''
import argparse
import json
import lzma
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

from flint import ctx

from check_three_cell_d900_adaptive_pilot_price_0920 import radial_completion
from check_three_cell_d900_joint_moment_0920 import affine, directions
from check_three_cell_radial_angular_price_band import SCALE
from check_three_cell_radial_angular_price_secants import certify_price
from check_three_cell_scaled_hermite_chord import verify_no_left_uniform_margin

LEFT, RIGHT = Q(".892"), Q(".920")
TAIL, CHORD = Q(".000001"), Q(".001568")
RESOLUTION = (252, 480, 198, 186, 18)
PACKETS = ("neighbourhood", "follow-0", "follow-1", "follow-2", "orbits-up")
DATA = Path(__file__).with_name("three_cell_d900_western_moment_ball_0920.json.xz")
NEIGHBOURHOOD = (
    (".135", ".145"), (".075", ".091"), ("-.050", "-.032"), ("-.040", "-.020"),
)


def dot(left, right):
    return sum(a * b for a, b in zip(left, right, strict=True))


def ellipsoid(data, price, theta):
    a, b = theta[0]
    _, d = theta[1]
    determinant = a * d - b * b
    assert a > 0 and determinant > 0
    inverse = ((d / determinant, -b / determinant), (-b / determinant, a / determinant))

    centered_eta = [
        tuple(Q(3 * el - sum(row), 3 * SCALE) for el in row)
        for row in price["eta"]
    ]
    centre = tuple(
        tuple(-dot(row, pair) / 2 for pair in zip(*centered_eta, strict=True))
        for row in inverse
    )
    constant = sum(
        theta[j][k] * dot(centre[j], centre[k])
        for j in range(2) for k in range(2)
    )
    radius_energy = constant - Q(data["intercept"]) - TAIL - CHORD
    assert radius_energy > 0
    offset = centre[0][0] - Q(".0259")
    assert offset > 0 and inverse[0][0] * radius_energy < offset**2
    return centre, radius_energy


def head(point):
    x, y, u, v = map(Q, point)
    return (x, y - x, -y), (u, v - u, -v)


def verify(entry):
    packet, data = entry
    price, theta, schedule, edges, comp, _ = radial_completion(data, penalty=3)
    assert tuple(data["resolution"]) == RESOLUTION
    _, bound = certify_price(
        (RIGHT, RIGHT, edges, 0, price, schedule, Q(1), True, True,
         (Q(1), directions()), RESOLUTION),
        radial_residual=comp,
    )
    assert bound < Q(data["intercept"])
    centre, radius_energy = ellipsoid(data, price, theta)
    if packet == "neighbourhood":
        assert theta == ((3, 0), (0, 3))
        assert radius_energy / 3 == Q(52521361512411499769, 12369505812480000000000)
        vertices = (head(point) for point in product(*NEIGHBOURHOOD))
        reserve = -(Q(data["intercept"]) + affine(vertices, price, theta))
        assert reserve - TAIL > Q(".00959")
        print("Original neighbourhood right reserve", reserve, flush=True)
    else:
        assert theta == ((Q(".896"), Q("-.343")), (Q("-.343"), Q("2.854")))
    return packet, theta, centre, radius_energy


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    ctx.prec = 100
    debit = verify_no_left_uniform_margin(LEFT, RIGHT, CHORD)
    print("Uniform left tangent debit", debit.str(14), flush=True)
    with lzma.open(DATA, "rt") as source:
        entries = json.load(source)["ellipsoids"]
    assert tuple(name for name, _ in entries) == PACKETS
    with ProcessPoolExecutor(max_workers=args.jobs) as executor:
        for packet, theta, centre, radius_energy in executor.map(verify, entries):
            print(packet, "theta", theta, "centre", centre,
                  "radius energy", radius_energy, "approx.", float(radius_energy), flush=True)


if __name__ == "__main__":
    main()
