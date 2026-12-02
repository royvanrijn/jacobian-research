"""Replay the higher-order CC10 cover of the adjoining positive interval."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import platform
import sys

import flint
from flint import arb, ctx
import numpy as np

import check_three_cell_shifted_reference_central_shift as shifted


proof = shifted.proof
Q = Fraction
INITIAL_GAIN = Q(12, 25)
NORM_CAP = Q(1999, 1000)
GAIN_DENOMINATOR = 10_000
MAX_STAGES = 60
PRECISION = 110
ROW_ORDER = 96
RADIAL_PANELS = 512
RADIAL_LIMIT = 12


@dataclass(frozen=True)
class Band:
    start: Q
    stop: Q
    width: Q
    mode_order: int
    directions: int
    amplitude_bins: int
    mean_subdivisions: int
    clip_panels: int
    raw_panels: int


BANDS = (
    Band(Q(69, 100), Q(3451, 5000), Q(1, 80000), 224, 64, 128, 8, 3600, 8192),
    Band(Q(3451, 5000), Q(6911, 10000), Q(1, 50000), 256, 64, 128, 8, 3600, 8192),
    Band(Q(6911, 10000), Q(173, 250), Q(1, 50000), 256, 96, 192, 16, 4800, 10240),
    Band(Q(173, 250), Q(1731, 2500), Q(1, 25000), 256, 96, 192, 16, 4800, 10240),
)


def initialize(band):
    shifted.initialize(band.directions, band.amplitude_bins, band.mean_subdivisions, "adaptive")
    assert ctx.prec == PRECISION
    proof.shifted.quad = proof.spent.HermiteQuadrature(
        RADIAL_PANELS, RADIAL_LIMIT, 2 * band.mode_order
    )
    proof.shifted.angular = proof.spent.sharp_moments(band.mode_order)


def certify_slab(job):
    left, right, band = job
    rho = proof.enclose(left).union(proof.enclose(right))
    kappa = rho**2 / (1 - rho**2)
    assert arb(1) / 2 < kappa < 1

    gain = INITIAL_GAIN
    stages = []
    for _ in range(MAX_STAGES):
        stage = proof.shifted.checker(
            rho, gain, proof.shifted.quad, proof.shifted.angular,
            ROW_ORDER, band.clip_panels, band.raw_panels, proof.enclose(NORM_CAP),
        )
        assert stage is not None, (left, right, gain)
        if stage["status"] == "negative":
            upper = stage["total_upper"]
            assert arb(upper) < proof.enclose(NORM_CAP)
            return dict(rho=[str(left), str(right)], stages=stages,
                        coefficient=str(gain), total_upper=upper)

        assert stage["status"] == "improved"
        lower = stage["gain_lower"]
        updated = Q(int((GAIN_DENOMINATOR * lower).floor().unique_fmpz()), GAIN_DENOMINATOR)
        assert updated > gain and proof.enclose(updated) < lower, (left, right, gain, lower)
        stages.append(dict(gain=str(gain), updated=str(updated), gain_lower=str(lower)))
        gain = updated

    raise AssertionError((left, right, "stage limit", gain))


def certify_band(band, workers):
    count = (band.stop - band.start) / band.width
    assert count.denominator == 1 and count > 0
    jobs = [
        (band.start + i * band.width, band.start + (i + 1) * band.width, band)
        for i in range(count.numerator)
    ]
    if workers == 1:
        initialize(band)
        slabs = list(map(certify_slab, jobs))
    else:
        with ProcessPoolExecutor(max_workers=workers, initializer=initialize, initargs=(band,)) as pool:
            slabs = list(pool.map(certify_slab, jobs))
    assert len(slabs) == count.numerator
    assert slabs[0]["rho"][0] == str(band.start) and slabs[-1]["rho"][1] == str(band.stop)
    assert all(a["rho"][1] == b["rho"][0] for a, b in zip(slabs, slabs[1:]))
    settings = {key: str(value) if isinstance(value, Q) else value for key, value in asdict(band).items()}
    return dict(settings=settings, slabs=slabs, total_upper=max(s["total_upper"] for s in slabs))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    assert args.workers > 0
    assert all(a.stop == b.start for a, b in zip(BANDS, BANDS[1:]))
    bands = []
    for band in BANDS:
        bands.append(certify_band(band, args.workers))
        print(f"Certified through {band.stop}", file=sys.stderr, flush=True)

    source = Path(__file__)
    source_hashes = shifted.source_hashes()
    source_hashes[source.name] = sha256(source.read_bytes()).hexdigest()
    print(json.dumps(dict(
        status="pass",
        rho_bounds=[str(BANDS[0].start), str(BANDS[-1].stop)],
        bands=bands,
        accepted_slabs=sum(len(band["slabs"]) for band in bands),
        total_upper=max(band["total_upper"] for band in bands),
        initial_coefficient=str(INITIAL_GAIN),
        norm_cap=str(NORM_CAP),
        preliminary_radial_reserve="1/100000",
        gain_denominator=GAIN_DENOMINATOR,
        max_stages=MAX_STAGES,
        row_order=ROW_ORDER,
        panels=RADIAL_PANELS,
        radial_limit=RADIAL_LIMIT,
        clip_limit=4,
        raw_limit=12,
        precision_bits=PRECISION,
        shift_search="adaptive",
        source_sha256=source_hashes,
        environment=dict(python=platform.python_version(), flint=flint.__version__, numpy=np.__version__),
    ), indent=2))


if __name__ == "__main__":
    main()
