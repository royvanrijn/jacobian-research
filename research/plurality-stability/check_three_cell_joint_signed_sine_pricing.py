"""Replay two shared-metric signed sine pilots at the fixed 98/125 stage."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
import json
import lzma
from pathlib import Path
from unittest.mock import patch

from flint import arb, arb_mat, ctx

import check_three_cell_finite_repaired_78 as high

signed = high.signed
proof = high.proof
RATE = Q(98, 125)
GAIN = Q(59, 20)
CUT = Q(173, 1000)
PRICE = Q(393, 100)
STAGE = 51
RESERVE = Q(1, 100_000)
RECEIPT = Path(__file__).with_name("three_cell_joint_signed_sine_pricing_verification.json.xz")


def finite_gram(stage, m):
    weights,beta,G,tau,S=signed.field_gram(stage)
    n=len(weights)
    if n<m:
        raise ValueError("The live Gram does not include this feature dictionary")
    vectors=arb_mat(n,m+1,[arb(int(i==j)) if j<m else beta[i,0]
                           for i in range(n) for j in range(m+1)])
    return weights,beta,G,tau,S,vectors


def verified_metric(stage, witness, m):
    weights,beta,G,tau,S,vectors=finite_gram(stage, m)
    n=len(weights)
    delta=arb(3)/4
    if not tau>delta:
        raise ValueError("The adverse threshold is too small")
    scale=witness["positive_scale"]
    if len(scale)!=n or any(type(x) is not int or x<=0 for x in scale):
        raise ValueError("Invalid scale proposal")
    for i in range(n):
        actual=sum(abs(G[i,j]).upper()*scale[j] for j in range(n))
        if not actual <= (tau-delta)*scale[i]:
            raise ValueError(f"The directed spectral gap failed in row {i}")
    numerator=witness["inverse_numerators"]
    if len(numerator)!=n*(m+1) or any(type(v) is not int for v in numerator):
        raise ValueError("Invalid inverse proposal")
    trial=arb_mat(n,m+1,[arb(v)/signed.INVERSE_DENOMINATOR for v in numerator])
    right=G*vectors
    applied=S*trial
    residual=right-applied
    norm=[sum(signed.square_enclosure(abs(residual[i,j]).upper()) for i in range(n)).sqrt().upper()
          for j in range(m+1)]
    center=(vectors.transpose()*right+right.transpose()*trial
            +trial.transpose()*right-trial.transpose()*applied)/tau
    C=[]
    for i in range(m+1):
        row=[]
        for j in range(m+1):
            radius=(norm[i]*norm[j]/(tau*delta)).upper()
            entry=center[i,j]+(-radius).union(radius)
            if not entry.is_finite():
                raise ValueError("Nonfinite dictionary metric entry")
            row.append(entry)
        C.append(row)
    growth=signed.nonnegative_upper((beta.transpose()*beta)[0,0]-tau+C[m][m])
    normal=[beta[i,0]+C[i][m] for i in range(m)]
    return C,growth,normal,weights[:m]


def make_field(metric,alpha):
    C,growth,normal,weights=metric
    m=len(weights)
    if (len(alpha)!=m or any(len(row)!=2 or any(type(x) is not int for x in row) for row in alpha)):
        raise ValueError("Invalid signed dictionary field coefficients")
    coefficients=[[arb(v)/signed.FIELD_DENOMINATOR for v in (a,b,-a-b)] for a,b in alpha]
    center=[sum(normal[i]*coefficients[i][label] for i in range(m)) for label in range(3)]
    variance=signed.nonnegative_upper(sum(C[i][j]*sum(coefficients[i][k]*coefficients[j][k]
                          for k in range(3)) for i in range(m) for j in range(m)))
    radius=(variance*growth).sqrt().upper()
    density=[[w.sqrt()*coefficients[j][i] for j,w in enumerate(weights)] for i in range(3)]
    return center,radius,density



def proof_pins():
    path = Path(__file__)
    return high.proof_pins() | {path.name: sha256(path.read_bytes()).hexdigest()}


def check_pilot(stage, pilot):
    basis = pilot["basis"]
    rows = pilot["leaves"]
    if basis not in (5, 12) or len(rows) != 12:
        raise ValueError("Unexpected feature basis or pilot scope")
    rate = proof.exact(RATE)
    metric = verified_metric(stage, pilot["witness"], basis)
    limit = proof.exact(Q(pilot["strict_upper"]))
    largest = arb(0)
    for encoded, dyadic, alpha in rows:
        cell = proof.decode_box(encoded)
        if len(cell) != 5 or any(not 0 <= lo < hi <= 1 for lo, hi in cell):
            raise ValueError("Invalid normalized outer box")
        if (len(dyadic) != 12 or dyadic[7] != 1 << 27
                or any(type(a) is not int for a in dyadic)):
            raise ValueError("Invalid signed prices or nonunit field multiplier")
        field = make_field(metric, alpha)
        prices = [arb(v) / (1 << 27) for v in dyadic]
        oracle = signed.SignedFieldOracle(stage, rate, 380, 54, field)
        with patch.multiple(signed, GAIN=GAIN, CUT=CUT):
            cap = signed.box_upper(oracle, stage, cell, prices)
        if not cap < min(limit, arb(9) / 4):
            raise ValueError("The fixed signed price failed on an outer box")
        largest = max(largest, cap)
    return largest


def verify(tape):
    expected = [str(RATE), STAGE, str(RESERVE), str(GAIN), str(CUT), str(PRICE)]
    if tape["scope"] != expected or tape["source_sha256"] != proof_pins():
        raise ValueError("Changed scope or proof dependencies")
    stage = tape["stage"]
    if not 0 < CUT < Q(stage["amplitude_bound"]):
        raise ValueError("Invalid low-amplitude cutoff")
    if signed.RESERVE != RESERVE:
        raise ValueError("The live Gram uses a different relative reserve")
    if [p["basis"] for p in tape["pilots"]] != [5, 12]:
        raise ValueError("Both fixed pilots are required")
    high.mean_cap.floor.certify_pointwise()
    high.mean_cap.floor.certify_gains()
    high.singleton.resolvent.low_branch(
        stage, proof.exact(PRICE), proof.exact(RATE), CUT, GAIN)
    return [check_pilot(stage, p) for p in tape["pilots"]]


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--receipt", type=Path, default=RECEIPT)
    args = parser.parse_args()
    ctx.prec = 128
    tape = json.loads(lzma.decompress(args.receipt.read_bytes()))
    result = verify(tape)
    for basis, value in zip([5, 12], result, strict=True):
        print(f"Basis {basis}, 12 signed boxes, directed upper {value}", flush=True)


if __name__ == "__main__":
    main()
