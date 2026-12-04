from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from hashlib import sha256
import json
import lzma
from pathlib import Path
from unittest.mock import patch

from flint import arb, ctx

import check_three_cell_early_hybrid_786 as early
from check_three_cell_full_tilted_residual_metric import verify_low_amplitude
from three_cell_sine_full_resolvent import full_resolvent

RATE = Q(393, 500)
RESERVE = Q(1, 4000)
SPECS = {
    31: (Q(13, 5), Q(51, 250), 236, 19, 54),
    41: (Q(14, 5), Q(47, 250), 460, 23, 102),
}
CALIBRATIONS = {
    31: {
        (Q(1833, 1000), Q(2, 5), Q(4, 5)),
        (Q(183231, 100000), Q(23, 50), Q(17, 20)),
    },
    41: {(Q(200871, 100000), Q(57, 100), Q(17, 20))},
}
RECEIPT = Path(__file__).with_name("three_cell_later_hybrid_786_verification.json.xz")

proof = early.proof
signed = early.signed
exact = proof.exact
rescale = proof.phase.base.rescale

priced_chunk = rescale(early.priced_chunk, "<later .786 inherited priced supports>", {
    "stage,boxes=job": "stage,boxes,cut,gain,meshes=job",
    "    cut=Q(201,1000)\n": "",
    "for panels,grid in ((540,64),(760,95),(1500,190)):": "for panels,grid in meshes:",
    "ex(GAIN)": "ex(gain)",
})

blend_bound = rescale(early.blend_bound, "<later fixed .786 signed angular blend>", {
    "def blend_bound(stage, box, num, panels, grid, shared, blend):":
        "def blend_bound(stage, box, num, panels, grid, shared, blend, cut):",
    "    cut=Q(201,1000)\n": "",
})


def proof_pins():
    sources = (Path(__file__), early.RECEIPT)
    return early.proof_pins() | {
        path.name: sha256(path.read_bytes()).hexdigest() for path in sources
    }


def blended_chunk(job):
    stage, rows, index = job
    ctx.prec = 128
    gain, cut, *_ = SPECS[index]
    metrics = {}
    worst = arb(-100)
    with patch.object(signed, "RESERVE", RESERVE):
        for leaf_id, box, dyadic, blend, params in rows:
            if len(dyadic) != 11 or any(type(value) is not int for value in dyadic):
                raise ValueError(f"Invalid price in blended cell {leaf_id}")
            t = Q(blend)
            f1, floor, delta = calibration = tuple(map(Q, params))
            if t < 0 or calibration not in CALIBRATIONS[index]:
                raise ValueError("Invalid signed angular blend or calibration")
            kwargs = {"GAIN": gain, "F1": f1, "FLOOR": floor, "DELTA": delta}
            if calibration not in metrics:
                with patch.multiple(early, **kwargs):
                    metrics[calibration] = early.prerequisites(stage)
            with patch.dict(blend_bound.__globals__, kwargs):
                for panels, grid in ((380, 54), (760, 95), (1200, 154)):
                    cap = blend_bound(stage, box, dyadic, panels, grid,
                                      metrics[calibration], t, cut)
                    if cap < 0:
                        worst = max(worst, cap.upper())
                        break
                else:
                    raise ValueError(f"Unverified signed angular cell {leaf_id}")
    return proof.endpoints(worst)


def inherited_prices(job):
    return priced_chunk(job)


def partition(rows, workers):
    size = (len(rows) + workers - 1) // workers
    return [rows[k:k+size] for k in range(0, len(rows), size)]


def replay(tape, index, pool, workers):
    gain, cut, num_price, num_analytic, num_blends = SPECS[index]
    declared = (tape["rho"], tape["reserve"], tape["stage_index"], tape["gain"], tape["low_a"])
    if declared != (str(RATE), str(RESERVE), index, str(gain), str(cut)):
        raise ValueError("The fixed late support scope changed")
    state = tape["stage"]
    if tape["full_metric_low"] != {"price": "3", "reserve": str(RESERVE),
                                   "panels": 1400, "bins": 128}:
        raise ValueError("Changed full-residual low branch")
    priced, analytic = tape["cover"]["passed"], tape["cover"]["rejected"]
    blend = tape["blend_cover"]
    if (len(priced), len(analytic), len(blend)) != (num_price, num_analytic, num_blends):
        raise ValueError("Invalid rational cover size")
    proof.check_cover_partition(priced+[[box,d] for _,box,d,_,_ in blend], analytic)

    g = full_resolvent(exact(RATE), state, arb(3), reserve=exact(RESERVE), panels=1400)
    raw = verify_low_amplitude(state, exact(cut), gain, *g[:3], bins=128)
    caps = {31: Q(114583, 1000000), 41: Q(88821, 1000000)}
    if not raw < exact(caps[index]):
        raise ValueError("The fixed low branch missed its raw bound")
    with patch.multiple(signed, GAIN=gain, CUT=cut):
        signed.check_analytic(state, analytic)

    meshes = ((500, 63), (760, 95), (1500, 190))
    ordinary_jobs = [(state, rows, cut, gain, meshes) for rows in partition(priced, workers)]
    blend_jobs = [(state, rows, index) for rows in partition(blend, workers)]
    upper = max(map(proof.a_row, pool.map(inherited_prices, ordinary_jobs)))
    negative = max(map(proof.a_row, pool.map(blended_chunk, blend_jobs)))
    if not (upper < arb(9)/4 and negative < 0):
        raise ValueError("The exact full high-amplitude support did not pass")
    print("Fixed .786 stage", index, "gain", gain, "raw low branch", raw.upper(),
          "priced upper", upper.upper(), "signed angular upper", negative.upper(), flush=True)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--receipt", type=Path, default=RECEIPT)
    parser.add_argument("--workers", type=int, default=3)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("Choose at least one support worker")
    tape = json.loads(lzma.decompress(args.receipt.read_bytes()))
    if (tape["source_sha256"] != proof_pins()
            or tape["scope"] != [str(RATE), str(RESERVE), [31, 41]]
            or [r["stage_index"] for r in tape["records"]] != [31, 41]):
        raise ValueError("Changed source pins or late support scope")
    ctx.prec = 128
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for record in tape["records"]:
            replay(record, record["stage_index"], pool, args.workers)


if __name__ == "__main__":
    main()
