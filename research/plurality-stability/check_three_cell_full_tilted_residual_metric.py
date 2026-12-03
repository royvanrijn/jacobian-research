"""Check the full residual ellipse on a supplied, fixed bootstrap state."""

from fractions import Fraction
import json
import lzma
from pathlib import Path

from flint import arb, ctx

from check_three_cell_profile_sine import a_row, exact
from check_three_cell_profile_sine_mean_cap import supports
import prove_coupled_sine_floor as floor
from three_cell_sine_full_resolvent import full_resolvent


EXAMPLE = Path(__file__).with_name("three_cell_full_tilted_residual_metric_example.json.xz")


def verify_low_amplitude(stage, amplitude, gain, modulus, center, variance, *, bins=32):
    """Use one ellipse for all raw bins and all three mean coordinates."""
    if not (modulus > 0 and variance > 0 and amplitude > 0 and bins > 0):
        raise ValueError("Invalid full ellipse or amplitude cutoff")
    available = (modulus*amplitude**2).upper()
    raw_cap = min(available, arb(stage["mu_raw_profile_upper"]).upper())
    mean_cap = min(arb(stage["mu_mean_upper"]).upper(),
                   (a_row(stage["bank"]["mean_coefficient"])*amplitude).upper())
    center_cap = (abs(center).upper()*amplitude).upper()
    for j in range(bins):
        low, high = (raw_cap*j/bins).lower(), (raw_cap*(j+1)/bins).upper()
        variance_cap = ((available-low).nonnegative_part()*variance.upper()).upper()
        mean = min(mean_cap, (center_cap+variance_cap.sqrt()).upper())
        if not supports(high, mean, gain):
            raise ValueError(f"Unverified full-ellipse raw bin {j}/{bins}")
    return raw_cap


def main():
    ctx.prec = 128
    stage = json.loads(lzma.decompress(EXAMPLE.read_bytes()))
    if (stage["rho"], stage["stage_index"]) != ("157/200", 9):
        raise ValueError("The fixed example uses a different stage")
    floor.certify_pointwise()
    floor.certify_gains()
    ellipse = full_resolvent(exact(stage["rho"]), stage, exact("79/25"),
                             reserve=exact("1/100000"))
    modulus, center, variance, margin = ellipse
    if not (modulus < exact("1739/500")
            and exact("623/5000") < center < exact("127/1000")
            and variance < exact("57/250") and margin > exact("249/250")):
        raise ValueError("The full-metric enclosure no longer meets the fixed bounds")
    print("Raw modulus upper", modulus.upper())
    print("Signed mean coefficient", center.lower(), center.upper())
    print("Mean radius-squared modulus upper", variance.upper())
    print("Directed spectral margin lower", margin.lower())
    for amplitude, gain in (("41/200", "23/10"), ("199/1000", "12/5")):
        cap = verify_low_amplitude(stage, exact(amplitude), Fraction(gain),
                                   modulus, center, variance)
        print(f"Gain {gain} through amplitude {amplitude}; raw cap {cap}")
    print("Fixed-state example only. Higher amplitudes and the full stage sequence are separate.")


if __name__ == "__main__":
    main()
