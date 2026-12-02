"""Directed central bootstrap retaining the normalized tilted mean."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import inspect
import json
from pathlib import Path

from flint import arb, ctx

import check_three_cell_central_shift_bootstrap as central

shifted = central.shifted
spent = central.spent
Q = central.Q
enclose = central.enclose


def quadratic_min(left, right, square, linear, constant):
    """Directed minimum of a quadratic on a nonnegative interval."""
    square, linear, constant = square.lower(), linear.lower(), constant.lower()
    result = min(((square*x + linear)*x + constant).lower() for x in (left, right))
    if square > 0:
        vertex = -linear / (2*square)
        if not (vertex < left or vertex > right):
            result = min(result, (constant - linear**2/(4*square)).lower())
    return result


def contrast_min(left, right, base, curvature, square, optimum, low_y, high_y):
    """Minimize base + curvature*x^2 + square*dist(optimum*x,[low_y,high_y])^2."""
    u_lower, u_upper = optimum.lower(), optimum.upper()
    if u_upper == 0:
        return quadratic_min(left, right, curvature, arb(0), base + square*low_y**2)

    cut_left = (low_y/u_upper).lower()
    result = None
    if left <= cut_left:
        result = quadratic_min(left, min(right, cut_left), curvature + square*u_upper**2,
                               -2*square*u_upper*low_y, base + square*low_y**2)
    cut_right = (high_y/u_lower).upper() if u_lower > 0 else right
    inner_left, inner_right = max(left, cut_left), min(right, cut_right)
    if inner_left <= inner_right:
        inner = quadratic_min(inner_left, inner_right, curvature, arb(0), base)
        result = inner if result is None else min(result, inner)
    if u_lower > 0 and cut_right <= right:
        outer = quadratic_min(max(left, cut_right), right, curvature + square*u_lower**2,
                              -2*square*u_lower*high_y, base + square*high_y**2)
        result = outer if result is None else min(result, outer)
    assert result is not None
    return result


def central_gain(raw, mean, e0, radius, chi, subdivisions, cap, quartic_contrast):
    """Lower bound the combined quartic and positive Taylor gains."""
    c = enclose(cap)
    old_weight = arb(21) * arb.pi()**3 / 1024
    weight = arb(31) * arb.pi()**3 / 1000 if cap == Q(1,2) else old_weight
    first = (arb(4)/3 - 2*radius*mean + 2*mean**2 - 3*raw).lower()
    second = (arb(2)/3 - raw + 2*e0).lower()
    old = (max(first, second) + old_weight * e0/(1 - 2*e0)).lower()
    g = (4*e0).lower()
    if g == 0:
        return old, old
    h = 1 - g
    mass = c*g + h/2
    base = g/2
    marked = c*g/(2*mass)
    fallback = max(old, (max(first, second) + weight*marked).lower())
    if not subdivisions:
        return fallback, old

    # Marks may be independently thinned to the certified probability g.
    # After completing the square the normalized marked term is
    # base + (marked-base)*x^2 + square*(y-optimum*x)^2.
    square = 4*g*mass
    optimum = 4*(g*h).sqrt()*(arb(1)/4 + (c-arb(1)/2)*g)/square
    extra = (arb(9)/8*h).lower() if quartic_contrast else arb(0)
    bound = chi.sqrt().upper()
    zero, one = arb(0), arb(1)
    if not quartic_contrast:
        remainder = raw - mean**2
        if not remainder > 0:
            return fallback, old
        # Both gain terms are monotone towards their own minima outside
        # the range between the joint-moment switch and the marked optimum.
        switch = mean / remainder.sqrt()
        lo = min(bound, switch.lower(), optimum.lower())
        hi = min(bound, max(switch.upper(), optimum.upper()))
    else:
        lo, hi = zero, bound

    def slab(left, right):
        upper_raw = raw
        if left > 0:
            upper_raw = min(raw, (mean**2 * (1 + 1/left**2)).upper())
        upper_mean = min(mean, (right * (raw/(1 + right**2)).sqrt()).upper())
        q1 = (arb(4)/3 - 2*radius*upper_mean + 2*upper_mean**2 - 3*upper_raw).lower()
        q2 = (arb(2)/3 - upper_raw + 2*e0).lower()
        constant = weight*base
        curvature = weight*(marked-base)
        square_weight = weight*square
        if not extra > 0:
            return contrast_min(zero, one, max(q1, q2) + constant, curvature,
                                square_weight, optimum, left, right)
        if q1 <= q2:
            return contrast_min(zero, one, q2 + constant, curvature + extra,
                                square_weight, optimum, left, right)
        switch_x = ((q1-q2)/extra).sqrt()
        first = contrast_min(zero, min(one, switch_x.upper()), q1 + constant, curvature,
                             square_weight, optimum, left, right)
        if switch_x > one:
            return first
        second = contrast_min(min(one, switch_x.lower()), one, q2 + constant, curvature + extra,
                              square_weight, optimum, left, right)
        return min(first, second)

    if lo == hi:
        return max(fallback, slab(lo, hi)), old
    edges = [lo] + [(lo + (hi-lo)*i/subdivisions).lower() for i in range(1, subdivisions)] + [hi]
    return max(fallback, min(slab(left, right) for left, right in zip(edges, edges[1:]))), old


def make_local_stage(amplitude_bins, subdivisions, cap, quartic_contrast):
    # Reuse the pinned slab and profile code verbatim. Replace only the
    # gain, enrich its diagnostics, and expose the existing bin count.
    source = inspect.getsource(central.local_stage)
    changes = {
        "    raw_profile=arb(0)": "    baseline=arb(2)\n    raw_profile=arb(0)",
        "for j in range(1,33)": f"for j in range(1,{amplitude_bins + 1})",
        "upper=right*j/32": f"upper=right*j/{amplitude_bins}",
        """            quartic=max((arb(4)/3-2*simplex*mu_bound+2*mu_bound**2-3*upper_raw).lower(),
                        (arb(2)/3-upper_raw+2*e0).lower())
            union=e0/(1-2*e0)
            result=min(result,(quartic+(arb(21)*arb.pi()**3/1024)*union).lower())""":
        f"""            gain,legacy=central_gain(upper_raw,mu_bound,e0,simplex,chi,{subdivisions},Q({cap.numerator},{cap.denominator}),{quartic_contrast!r})
            baseline=min(baseline,legacy)
            result=min(result,gain)""",
        'return dict(status="improved",gain_lower=result,': (
            'return dict(status="improved",gain_lower=result,baseline_gain_lower=str(baseline),'
        ),
    }
    for before, after in changes.items():
        assert source.count(before) == 1
        source = source.replace(before, after)
    env = dict(vars(central), central_gain=central_gain)
    exec(compile(source, "<conditional-central-local-stage>", "exec"), env)
    return env["local_stage"]


def initialize(directions=16, amplitude_bins=32, subdivisions=8, cap=Q(1,2), quartic_contrast=True):
    ctx.prec = 110
    stage = make_local_stage(amplitude_bins, subdivisions, cap, quartic_contrast)
    prefix = inspect.getsource(spent.gain_bound).split("    radius=(arb(2)/3).sqrt()")
    assert len(prefix) == 2
    code = prefix[0] + ("    return local_stage(rho,d,kappa,beta,tilt,row,modes,ww,uu,tt,image,norm,roots,"
                        f"residual,delta,excess,slope,vec,clip_panels,raw_panels,{directions},True)\n")
    env = dict(vars(spent), local_stage=stage)
    exec(compile(code, "<conditional-central-gain-bound>", "exec"), env)
    shifted.checker = env["gain_bound"]
    shifted.quad = spent.HermiteQuadrature(512, 12, 384)
    shifted.angular = spent.sharp_moments(192)


def attempt(interval, clip_panels, raw_panels):
    left, right = interval
    rho = enclose(left).union(enclose(right))
    kap = rho*rho / (1 - rho*rho)
    assert kap > arb(1)/2 and kap < 1
    gain = Q(12, 25)
    stages = []
    for _ in range(24):
        stage = shifted.checker(rho, gain, shifted.quad, shifted.angular, 96,
                                clip_panels, raw_panels, arb(1999)/1000)
        if stage is None:
            break
        if stage["status"] == "negative":
            return dict(rho=[str(left), str(right)], stages=stages, coefficient=str(gain),
                        total_upper=stage["total_upper"]), None
        lower = stage.pop("gain_lower")
        updated = Q(int(float((1000*lower).floor().lower())), 1000)
        stages.append(dict(gain=str(gain), updated=str(updated), gain_lower=str(lower), **stage))
        if updated <= gain:
            break
        assert enclose(updated) < lower
        gain = updated
    return None, stages


def cover(interval, clip_panels, raw_panels, depth=0):
    accepted, obstruction = attempt(interval, clip_panels, raw_panels)
    if accepted is not None:
        return [accepted]
    left, right = interval
    assert depth < 6, (str(left), str(right), obstruction)
    mid = (left + right) / 2
    return (cover((left, mid), clip_panels, raw_panels, depth+1)
            + cover((mid, right), clip_panels, raw_panels, depth+1))


def cover_job(job):
    return cover(*job)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--start", type=Q, required=True)
    parser.add_argument("--stop", type=Q, required=True)
    parser.add_argument("--width", type=Q, default=Q(1,16000))
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--directions", type=int, default=16)
    parser.add_argument("--clip-panels", type=int, default=1200)
    parser.add_argument("--raw-panels", type=int, default=4096)
    parser.add_argument("--amplitude-bins", type=int, default=32)
    parser.add_argument("--mean-subdivisions", type=int, default=8)
    parser.add_argument("--taylor-cap", type=Q, choices=(Q(1,4), Q(1,2)), default=Q(1,2))
    parser.add_argument("--quartic-contrast", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--point", action="store_true", help="diagnose just one correlation")
    args = parser.parse_args()
    assert args.directions > 0 and args.amplitude_bins > 0 and args.mean_subdivisions >= 0
    assert args.clip_panels >= 1200 and args.raw_panels >= 3 and args.workers > 0
    init = (args.directions, args.amplitude_bins, args.mean_subdivisions, args.taylor_cap, args.quartic_contrast)
    if args.point:
        assert args.start == args.stop
        initialize(*init)
        accepted, obstruction = attempt((args.start, args.stop), args.clip_panels, args.raw_panels)
        print(json.dumps(dict(accepted=accepted, obstruction=obstruction), indent=2))
        return
    slabs = (args.stop-args.start)/args.width
    assert slabs.denominator == 1 and slabs > 0
    jobs = [((args.start+i*args.width, args.start+(i+1)*args.width),
             args.clip_panels, args.raw_panels) for i in range(slabs.numerator)]
    if args.workers == 1:
        initialize(*init)
        accepted = [leaf for job in jobs for leaf in cover_job(job)]
    else:
        with ProcessPoolExecutor(max_workers=args.workers, initializer=initialize, initargs=init) as pool:
            accepted = [leaf for leaves in pool.map(cover_job, jobs) for leaf in leaves]
    import check_three_cell_sharp_undamped_extension as base
    import check_three_cell_sharp_variance_bootstrap_anchor as anchor
    sources = [Path(__file__), Path(central.__file__), Path(shifted.__file__), Path(spent.__file__),
               Path(base.__file__), Path(anchor.__file__), base.folder/"sharper_hermite_radial_quadrature.py",
               base.folder/"check_three_cell_global_scalar_through_half.py",
               base.folder/"check_three_cell_sharp_positive_arc_envelope.py"]
    print(json.dumps(dict(status="pass", rho_bounds=[str(args.start), str(args.stop)],
                          seed_width=str(args.width), slabs=accepted,
                          total_upper=max(x["total_upper"] for x in accepted),
                          directions=args.directions, clip_panels=args.clip_panels, clip_limit=4,
                          amplitude_bins=args.amplitude_bins, raw_panels=args.raw_panels, raw_limit=12,
                          mean_subdivisions=args.mean_subdivisions, taylor_cap=str(args.taylor_cap),
                          quartic_contrast=args.quartic_contrast, mode_order=192, row_order=96, panels=512,
                          precision_bits=110, initial_coefficient="12/25", cap="1999/1000",
                          preliminary_radial_reserve="1/100000",
                          source_sha256={path.name: sha256(path.read_bytes()).hexdigest() for path in sources}), indent=2))


if __name__ == "__main__":
    main()
