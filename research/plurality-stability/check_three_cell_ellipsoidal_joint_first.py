"""Directed phase bootstrap with the first tilted mean in the same ellipsoid."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from unittest.mock import patch

from flint import arb,arb_mat
import numpy as np

import check_three_cell_ellipsoidal_combined_first as combined


ellipsoidal=combined.ellipsoidal
base=ellipsoidal.base
exact=ellipsoidal.exact
RECEIPT=Path(__file__).with_name("three_cell_ellipsoidal_joint_first_verification.json.xz")


class JointFirstProbeBank(ellipsoidal.ProbeBank):
    def prepare(self,row,roots,coefficients,tt,uu,ww,image,norm,delta,excess,residual,tail):
        super().prepare(row,roots,coefficients,tt,uu,ww,image,norm,delta,excess,residual,tail)
        n=len(roots)
        gram=base.restricted.centered_gram([root*root for root in roots],tt,uu,ww)
        compressed=gram-image*image.transpose()/norm
        threshold=2-tail-arb(1)/100000
        resolvent=-compressed
        for i in range(n):
            resolvent[i,i]+=threshold
        scale=base.normalization(1)*roots[1]
        alpha=image[1,0]/(norm.sqrt()*scale)
        query=arb_mat(n,1,[compressed[i,1]/scale for i in range(n)])
        proposal=np.linalg.solve(ellipsoidal.as_numpy(resolvent),ellipsoidal.as_numpy(query))
        denominator=ellipsoidal.PRICE_DEN
        inverse=arb_mat(n,1,[arb(round(denominator*float(x)))/denominator for x in proposal.flat])
        evaluated=resolvent*inverse
        error=query-evaluated
        inner=ellipsoidal.ellipse.inner
        correction=2*inner(query,inverse)-inner(inverse,evaluated)+inner(error,error)/delta
        norm_g=ellipsoidal.nonnegative_upper(compressed[1,1]/scale**2)
        dual=ellipsoidal.nonnegative_upper((norm_g+correction)/threshold)
        self.first_mean_coefficient=(abs(alpha)+residual*norm_g.sqrt()/delta
                           +(dual*(excess+residual**2/delta)).sqrt()).upper()


def certify_slab(left,right,declared_stages=None,declared_fields=None):
    state={}
    def new_bank(lo,hi,fields):
        state["bank"]=JointFirstProbeBank(lo,hi,fields)
        return state["bank"]

    def current_first_gain(stage):
        amplitude=base.enclose(Fraction(stage["amplitude_bound"]))
        mean=base.central.upper_float(amplitude*state["bank"].first_mean_coefficient)
        patched=stage | {"mu_mean_upper":min(mean,stage["mu_mean_upper"])}
        return combined.combined_first_gain(patched)

    with patch.object(ellipsoidal,"ProbeBank",new_bank), \
         patch.dict(exact.CERTIFY.__globals__,{"first_gain_bound":current_first_gain}):
        return ellipsoidal.certify_slab(left,right,declared_stages,declared_fields)


def pins():
    path=Path(__file__)
    return combined.pins() | {path.name:sha256(path.read_bytes()).hexdigest()}


def replay_one(record):
    left,right=map(Fraction,record["rho"])
    check=certify_slab(left,right,record["stages"],record["ellipsoid_fields"])
    if check!=record:
        raise ValueError("The joint first-coefficient replay differs from the retained receipt")
    return check


verify=base.rescale(base.verify,"<ellipsoidal joint first verify>",{})
verify.__globals__.update(pins=pins,replay_one=replay_one)
main=base.rescale(base.main,"<ellipsoidal joint first command>",{})
main.__globals__.update(RECEIPT=RECEIPT,certify_slab=certify_slab,verify=verify,pins=pins)


if __name__=="__main__":
    main()
