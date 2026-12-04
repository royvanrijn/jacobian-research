"""Check the centered norm obstruction for the specified stage-125 row trial."""

from fractions import Fraction as Q
import json
import lzma
from pathlib import Path

from flint import arb, ctx

import check_three_cell_flat_row_spectral as flat
import check_three_cell_signed_spectral_sine_support as signed
from check_three_cell_restricted_profile_rho75 import finite_enclosure

RATE = Q(393, 500)
RESERVE = Q(1, 4000)
RAW = Q(28449, 10000)
MEAN = Q(30879, 10000)
RECEIPT = Path(__file__).with_name("three_cell_stage125_split_diagnostic.json.xz")


def amplitude_transport(old, new):
    """Bound the old modal amplitude by a multiple of the new one."""
    exact = signed.proof.exact
    a_row = signed.proof.a_row
    old_poly, new_poly = [
        [a_row(c)/a_row(state["bank"]["norm"]).sqrt()
         for c in state["bank"]["coefficients"]]
        for state in (old, new)
    ]
    spectrum = new["spectrum"]
    moments = list(map(a_row, spectrum["tt"]))
    means = list(map(a_row, spectrum["uu"]))
    balance = a_row(spectrum["ww"])
    n = max(len(old_poly), len(new_poly))
    if not (balance > 0 and len(moments) >= 2*n-1 and len(means) >= n):
        raise ValueError("Incomplete new-row Gram data")

    def inner(x, y):
        return sum(a*b*(moments[i+j]-means[i]*means[j]/balance)
                   for i, a in enumerate(x) for j, b in enumerate(y))

    kappa = inner(old_poly, new_poly)
    residual = (inner(old_poly, old_poly)-signed.square_enclosure(kappa)).upper()
    h2 = exact(new["squared_ratio_upper"])
    if not (h2 >= 0 and residual >= 0 and kappa.is_finite()):
        raise ValueError("Invalid modal coordinate transport")
    return (abs(kappa)+(h2*residual).sqrt()).upper()


def main():
    ctx.prec = 128
    tape = json.loads(lzma.decompress(RECEIPT.read_bytes()))
    stage = tape["stage"]
    if (tape["rho"], tape["reserve"], stage["index"]) != (str(RATE), str(RESERVE), 125):
        raise ValueError("Changed diagnostic scope")

    exact = signed.proof.exact
    enclosure = signed.square_enclosure
    rho = exact(RATE)
    modes = list(map(signed.proof.a_row, stage["spectrum"]["mode_weights"]))
    row = list(map(signed.proof.a_row, stage["bank"]["row"]))
    angular = flat.base.cc10.proof.spent.sharp_moments(len(modes))
    *_, baseline, _ = flat.flat_parts(rho, RATE, RATE, angular, len(modes), Q(0), Q(0))
    scale = flat.base.normalization(1)
    lam = rho/(2*arb.pi())
    # Remove the inherited common first coefficient and try two separate ones.
    old = (modes[1]-baseline[1])*enclosure(scale)/lam
    row[0] += 2*lam*(exact(RAW)-old)/scale
    modes[1] += lam*(exact(MEAN)-old)/enclosure(scale)
    rule = flat.FlatRowQuadrature(2048, 10, 2*len(modes))
    tt, uu, ww = rule.radial_moments(arb(1), enclosure(rho), arb(1), row)
    gram = flat.base.restricted.centered_gram(modes, tt, uu, ww)
    rayleigh, *_ = finite_enclosure(gram)
    if not rayleigh > exact(Q(4197, 2000)) > exact(2-RESERVE):
        raise ValueError("The fixed trial no longer demonstrates the norm obstruction")
    print("Directed centered trial lower bound", rayleigh.lower(), flush=True)

    earlier_path = RECEIPT.with_name("three_cell_stage112_shaped_terminal_verification.json.xz")
    earlier = json.loads(lzma.decompress(earlier_path.read_bytes()))
    if earlier["scope"] != ["393/500", "1/4000", 112, "21/500"]:
        raise ValueError("Changed scope of the earlier terminal branch")
    factor = amplitude_transport(earlier["stage"], stage)
    if not factor*exact(Q(419, 10000)) < exact(Q(21, 500)):
        raise ValueError("Earlier amplitude exclusion does not carry to stage 125")
    print("Directed small-amplitude cutoff at stage 125",
          (exact(Q(21,500))/factor).lower(), flush=True)


if __name__ == "__main__":
    main()
