"""Directed weighted moment refinement for the conditional central bootstrap."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import inspect
import json
import linecache
import sys
from pathlib import Path

from flint import arb, arb_poly

import check_three_cell_conditional_central_shift_bootstrap as proof
import check_three_cell_sharp_undamped_extension as base
import check_three_cell_sharp_variance_bootstrap_anchor as anchor

Q = proof.Q
central = proof.central
enclose = proof.enclose
RESOLVENT_LEVELS = tuple(map(Q, ("9/8", "5/4", "3/2", "2", "3")))
DENSE_SHIFTS = tuple(Q(i, 40) for i in range(1, 41)) + tuple(map(Q, ("6/5", "3/2", "2", "3")))
SHIFT_EXPANSIONS = 3
SHIFT_BISECTIONS = 9


class WeightedMoments:
    """Upper bounds for the projected and orthogonal tilted moments."""

    def __init__(self, d, tilt, row_zero):
        self.numerator = 4*d*tilt
        self.maximum = (self.numerator/row_zero).upper()
        self.levels = [(self.maximum*enclose(scale)).upper() for scale in RESOLVENT_LEVELS]
        self.integrals = [arb(0) for _ in self.levels]
        self.panels = []
        self.tables = []

    def weight_upper(self, denominator):
        return min(self.maximum, (self.numerator/denominator).upper())

    def record(self, denominator, raw):
        weight = self.weight_upper(denominator)
        for index, level in enumerate(self.levels):
            self.integrals[index] += raw/(level-weight)
        return weight

    def raw_coefficient(self, slope, tail):
        bounds = []
        for level, integral in zip(self.levels, self.integrals):
            resolvent = ((1 + integral + tail/(level-self.maximum))/level).upper()
            assert resolvent > 0
            bounds.append((level*(1+slope**2) - 1/resolvent).upper())
        return min(bounds)

    def finish_clipped(self, tail):
        for level in self.levels:
            panels = []
            for saturated, raw, weight in self.panels:
                weighted_raw = (level/(level-weight)*raw).upper()
                assert weighted_raw > 0
                panels.append(((saturated/weighted_raw).upper(), saturated, weighted_raw))
            panels.sort(key=lambda entries: entries[0])
            prefix = [arb(0)]
            suffix = [arb(0)]
            for _, saturated, _ in panels:
                prefix.append(prefix[-1] + saturated)
            for _, _, weighted_raw in reversed(panels):
                suffix.append(suffix[-1] + weighted_raw)
            keys = [key for key, _, _ in panels]
            self.tables.append((level, (keys, prefix, list(reversed(suffix)), tail)))

    def projected_upper(self, amplitude, available):
        slack = amplitude**2*available
        return min((level*slack + central.clip_moment_bound(amplitude, table)).upper()
                   for level, table in self.tables)


def shifted_clip(amplitude, direction, tables, use_shift, search):
    one, two = central.clip_values(amplitude, direction, tables)
    result = (one + two**2).lower()
    if not use_shift:
        return result

    def witness(eta):
        shift = enclose(eta)
        scale = 1 + shift
        cost, aligned = central.clip_values(scale*amplitude, direction, tables)
        lower = (scale**2*cost - shift**2).lower()
        # The derivative proxy chooses rational witnesses. The proof uses
        # only the directed lower bound at each selected witness.
        return lower, (scale*aligned - shift).mid()

    if search == "dense":
        return max(result, *(witness(eta)[0] for eta in DENSE_SHIFTS))

    left, right = Q(0), Q(1)
    for _ in range(SHIFT_EXPANSIONS):
        lower, derivative = witness(right)
        result = max(result, lower)
        if derivative <= 0:
            break
        left, right = right, 2*right
    for _ in range(SHIFT_BISECTIONS):
        eta = (left + right)/2
        lower, derivative = witness(eta)
        result = max(result, lower)
        if derivative > 0:
            left = eta
        else:
            right = eta
    return result



def incumbent_stage_builder():
    gain_source = inspect.getsource(proof.central_gain)
    signature = "subdivisions, cap, quartic_contrast):"
    skip = "    if not subdivisions:"
    assert gain_source.count(signature) == 1 and gain_source.count(skip) == 1
    gain_source = gain_source.replace(signature, "subdivisions, cap, quartic_contrast, incumbent):")
    gain_source = gain_source.replace(skip, "    if not subdivisions or fallback >= incumbent:")
    env = dict(vars(proof))
    exec(compile(gain_source, "<weighted-conditional-incumbent>", "exec"), env)

    builder_source = inspect.getsource(proof.make_local_stage)
    call_end = "{quartic_contrast!r})"
    assert builder_source.count(call_end) == 1
    builder_source = builder_source.replace(call_end, "{quartic_contrast!r},result)")
    exec(compile(builder_source, "<weighted-conditional-builder>", "exec"), env)
    return env["make_local_stage"]


def initialize(directions, amplitude_bins, subdivisions, search):
    original_local = central.local_stage
    original_builder = proof.make_local_stage
    source = inspect.getsource(original_local)
    old_clip_start = source.index("    shifts=[")
    old_clip_end = source.index("\n        left,right=Q(0),Q(2,5)", old_clip_start)
    source = (source[:old_clip_start]
              + "    for direction in boxes(angle_bins):\n"
              + "        def clip(amplitude):\n"
              + f"            return shifted_clip(amplitude,direction,signed,use_shift,{search!r})\n"
              + source[old_clip_end:])
    changes = {
        "    center=sum(": (
            "    q_polynomial=arb_poly(row)\n"
            "    trial_polynomial=arb_poly(coefficients)\n"
            "    weighted=WeightedMoments(d,tilt,row[0])\n"
            "    center=sum("
        ),
        "        raw+=raw_panel": "        raw+=raw_panel\n        weight=weighted.record(q,raw_panel)",
        "            panels.append((key,sat,upper))": (
            "            panels.append((key,sat,upper))\n"
            "            weighted.panels.append((sat,upper,weight))"
        ),
        "    h=slope.upper()": "    weighted.finish_clipped(clip_tail)\n    h=slope.upper()",
        """    if not M<B/(1+h*h):
        return None
    raw_coefficient=(M.sqrt()+h*(B-M).sqrt())**2""": (
            "    if M<B/(1+h*h):\n"
            "        raw_coefficient=(M.sqrt()+h*(B-M).sqrt())**2\n"
            "    else:\n"
            "        raw_coefficient=B*(1+h*h)\n"
            "    raw_coefficient=min(raw_coefficient,weighted.raw_coefficient(h,32*tilt*d*d/norm*tail))"
        ),
        "            mu_bound=min(": (
            "            upper_raw=min(upper_raw,weighted.projected_upper(A,available))\n"
            "            mu_bound=min("
        ),
    }
    for before, after in changes.items():
        assert source.count(before) == 1
        source = source.replace(before, after)
    source = source.replace("poly(row,x)", "q_polynomial(x)")
    source = source.replace("poly(coefficients,x)", "trial_polynomial(x)")

    # The conditional checker reads the stage source to install its gain.
    name = "<weighted-conditional-local-stage>"
    linecache.cache[name] = (len(source), None, source.splitlines(keepends=True), name)
    additions = dict(arb_poly=arb_poly, WeightedMoments=WeightedMoments, shifted_clip=shifted_clip)
    env = dict(vars(central), **additions)
    exec(compile(source, name, "exec"), env)
    assert all(not hasattr(central, key) for key in additions)
    compiled_builder = incumbent_stage_builder()
    central.local_stage = env["local_stage"]
    proof.make_local_stage = compiled_builder
    try:
        # Keep the new helpers visible to the second compilation in the
        # conditional checker, then restore the imported module namespace.
        for key, value in additions.items():
            setattr(central, key, value)
        proof.initialize(directions, amplitude_bins, subdivisions, Q(1, 2), True)
    finally:
        central.local_stage = original_local
        proof.make_local_stage = original_builder
        for key in additions:
            delattr(central, key)


def source_hashes():
    sources = (
        Path(__file__),
        Path(proof.__file__),
        Path(central.__file__),
        Path(proof.shifted.__file__),
        Path(proof.spent.__file__),
        Path(base.__file__),
        Path(anchor.__file__),
        base.folder / "sharper_hermite_radial_quadrature.py",
        base.folder / "check_three_cell_global_scalar_through_half.py",
        base.folder / "check_three_cell_sharp_positive_arc_envelope.py",
    )
    return {path.name: sha256(path.read_bytes()).hexdigest() for path in sources}


def cover(interval, clip_panels, raw_panels, depth=0):
    accepted, obstruction = proof.attempt(interval, clip_panels, raw_panels)
    if accepted is not None:
        return [accepted]
    left, right = interval
    assert depth < 6, (str(left), str(right), obstruction)
    midpoint = (left+right)/2
    return (cover((left, midpoint), clip_panels, raw_panels, depth+1)
            + cover((midpoint, right), clip_panels, raw_panels, depth+1))


def cover_job(job):
    return cover(*job)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--start", type=Q, required=True)
    parser.add_argument("--stop", type=Q, required=True)
    parser.add_argument("--width", type=Q, default=Q(1, 32000))
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--directions", type=int, default=64)
    parser.add_argument("--amplitude-bins", type=int, default=128)
    parser.add_argument("--mean-subdivisions", type=int, default=16)
    parser.add_argument("--clip-panels", type=int, default=3600)
    parser.add_argument("--raw-panels", type=int, default=8192)
    parser.add_argument("--shift-search", choices=("adaptive", "dense"), default="adaptive")
    parser.add_argument("--progress", action="store_true", help="report completed seed slabs to stderr")
    parser.add_argument("--point", action="store_true", help="diagnose just one correlation")
    args = parser.parse_args()
    assert min(args.workers, args.directions, args.amplitude_bins, args.mean_subdivisions) > 0
    assert args.clip_panels >= 1200 and args.raw_panels >= 3
    init = (args.directions, args.amplitude_bins, args.mean_subdivisions, args.shift_search)
    if args.point:
        assert args.start == args.stop
        initialize(*init)
        accepted, obstruction = proof.attempt((args.start, args.stop), args.clip_panels, args.raw_panels)
        print(json.dumps(dict(accepted=accepted, obstruction=obstruction), indent=2))
        return

    slab_count = (args.stop-args.start)/args.width
    assert slab_count.denominator == 1 and slab_count > 0
    jobs = [
        ((args.start+i*args.width, args.start+(i+1)*args.width), args.clip_panels, args.raw_panels)
        for i in range(slab_count.numerator)
    ]
    def collect(results):
        accepted = []
        for index, leaves in enumerate(results, start=1):
            accepted.extend(leaves)
            if args.progress:
                print(f"{index}/{len(jobs)} through {leaves[-1]['rho'][1]} ({len(accepted)} slabs)",
                      file=sys.stderr, flush=True)
        return accepted

    if args.workers == 1:
        initialize(*init)
        accepted = collect(map(cover_job, jobs))
    else:
        with ProcessPoolExecutor(max_workers=args.workers, initializer=initialize, initargs=init) as pool:
            accepted = collect(pool.map(cover_job, jobs))

    assert accepted[0]["rho"][0] == str(args.start) and accepted[-1]["rho"][1] == str(args.stop)
    assert all(a["rho"][1] == b["rho"][0] for a, b in zip(accepted, accepted[1:]))
    shift_config = (dict(method="dense", candidates=list(map(str, DENSE_SHIFTS)))
                    if args.shift_search == "dense" else
                    dict(method="adaptive", expansions=SHIFT_EXPANSIONS, bisections=SHIFT_BISECTIONS))
    print(json.dumps(dict(
        status="pass",
        rho_bounds=[str(args.start), str(args.stop)],
        seed_width=str(args.width),
        slabs=accepted,
        total_upper=max(leaf["total_upper"] for leaf in accepted),
        directions=args.directions,
        clip_panels=args.clip_panels,
        clip_limit=4,
        amplitude_bins=args.amplitude_bins,
        raw_panels=args.raw_panels,
        raw_limit=12,
        mean_subdivisions=args.mean_subdivisions,
        taylor_cap=str(Q(1, 2)),
        quartic_contrast=True,
        signed_shifts=shift_config,
        resolvent_levels=list(map(str, RESOLVENT_LEVELS)),
        mode_order=192,
        row_order=96,
        panels=512,
        precision_bits=110,
        initial_coefficient="12/25",
        cap="1999/1000",
        preliminary_radial_reserve="1/100000",
        source_sha256=source_hashes(),
    ), indent=2))


if __name__ == "__main__":
    main()
