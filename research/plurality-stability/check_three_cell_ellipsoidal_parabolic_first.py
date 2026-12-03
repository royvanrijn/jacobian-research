"""Directed residual ellipsoid with a piecewise exact first-coefficient gain."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from unittest.mock import patch

from flint import arb

import check_three_cell_ellipsoidal_joint_first as joint


base=joint.base
combined=joint.combined
RECEIPT=Path(__file__).with_name("three_cell_ellipsoidal_parabolic_first_verification.json.xz")
SPLITS=(245,250,255,260,265,270,275,280,285,290)
SMALL_RAW_GAIN=combined.combined_first_gain


class ReusedProbeBank(joint.JointFirstProbeBank):
    """Reuse the previous directed probe bank when selecting refreshed targets."""
    previous_caps=None

    def prepare(self,*args):
        stage=self.stage
        prior_merits=[]
        if stage%3==0 and self.fresh_bank is not None:
            self.stage=stage+1
            super().prepare(*args)
            self.stage=stage
            prior_merits=self.last[self.count:]
            self.previous_caps=[self.cap(i,16,Fraction(29,100)) for i in range(16)]
        super().prepare(*args)
        self.last+=prior_merits
        self.previous_caps=None

    def propose_fresh(self,roots,coefficients,uu,ww,image,norm,threshold,row,center,caps):
        if self.previous_caps is not None:
            caps=[min(a,b) for a,b in zip(caps,self.previous_caps,strict=True)]
        return super().propose_fresh(roots,coefficients,uu,ww,image,norm,threshold,row,center,caps)


def high_raw_gain(x):
    return (arb(9)/4-8*(arb(2)/3-x)**2-arb(11)/4*x)/x


def parabolic_first_gain(stage):
    best=SMALL_RAW_GAIN(stage)
    raw=min(arb(2)/3,arb(stage["mu_raw_profile_upper"]).upper())
    for k in SPLITS:
        split=base.enclose(Fraction(k,1000))
        if not split < raw:
            continue
        hi=min(high_raw_gain(split).lower(),high_raw_gain(raw).lower())
        restricted=stage | {"mu_raw_profile_upper":base.central.upper_float(split)}
        lo=SMALL_RAW_GAIN(restricted)
        best=max(best,min(lo,hi))
    return best


def certify_slab(left,right,declared_stages=None,declared_fields=None):
    with patch.object(joint,"JointFirstProbeBank",ReusedProbeBank), \
         patch.object(combined,"combined_first_gain",parabolic_first_gain):
        return joint.certify_slab(left,right,declared_stages,declared_fields)


def pins():
    path=Path(__file__)
    return joint.pins() | {path.name:sha256(path.read_bytes()).hexdigest()}


def replay_one(record):
    left,right=map(Fraction,record["rho"])
    check=certify_slab(left,right,record["stages"],record["ellipsoid_fields"])
    if check!=record:
        raise ValueError("The parabolic first-coefficient replay differs from the retained receipt")
    return check


verify=base.rescale(base.verify,"<ellipsoidal parabolic first verify>",{})
verify.__globals__.update(pins=pins,replay_one=replay_one)
main=base.rescale(base.main,"<ellipsoidal parabolic first command>",{})
main.__globals__.update(RECEIPT=RECEIPT,certify_slab=certify_slab,verify=verify,pins=pins)


if __name__=="__main__":
    main()
