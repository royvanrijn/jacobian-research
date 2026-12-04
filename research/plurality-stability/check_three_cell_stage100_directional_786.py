"""Directed high-amplitude use of the shared tilted ellipse at stage 100."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import lzma
from fractions import Fraction as Q
import json
from pathlib import Path
from unittest.mock import patch

from flint import arb,ctx
import check_three_cell_stage88_directional_786 as base

RECEIPT=Path(__file__).with_name("three_cell_stage100_directional_786_verification.json.xz")
RATE,RESERVE=Q(393,500),Q(1,4000)
GAIN,CUT=Q(17,5),Q(13,200)
F1=Q(270941,100000)
DELTAS={Q(223,250),Q(1783,2000)}
proof=base.proof
signed=base.signed
ex=proof.exact
settings={"GAIN":GAIN,"CUT":CUT,"F1":F1}

oracle=proof.phase.base.rescale(signed.SignedFieldOracle.integral,"<full ellipse shape oracle>",{
    "def integral(self, center, prices, q):":
        "def integral(self, center, prices, q, scale, cap, mean_price, ellipse_price):",
    "mean_factor = arb(5)/4+q":"mean_factor = arb(5)/4+q+mean_price",
    "raw_factor = arb(11)/4+q-raw_price":"raw_factor = arb(11)/4+q-raw_price-ellipse_price",
    "+raw_factor*size-2*mean_factor*dot(mean, z))":
        "+raw_factor*size-2*mean_factor*dot(mean, z)-scale*negative_shape(size, cap))",
    "2*residual_price*self.weight_mass)/(3*self.grid**2)":
        "2*residual_price*self.weight_mass+4*scale/3)/(3*self.grid**2)",
})
oracle.__globals__["negative_shape"]=base.negative_shape

bound=proof.phase.base.rescale(base.blend_bound,"<full ellipse signed high envelope>",{
    "shared, blend, floor, probe, modulus, amplitude_cut):":
        "shared, blend, floor, probe, modulus, amplitude_cut, ellipse, ellipse_center, variance):",
    "    delta=ex(DELTA)":
        """    if not (ellipse>=0 and variance>0):
        raise ValueError("Invalid tilted ellipse price")
    ellipse_price=ex(ellipse)
    mean_price=ellipse_price/variance
    b0=arb(5)/4+qeff
    if not b0+mean_price>0:
        raise ValueError("Invalid shifted mean coefficient")
    penalty=ellipse_price*modulus-b0*mean_price*signed.square_enclosure(ellipse_center)/(b0+mean_price)
    delta=ex(DELTA)""",
    "+(U-delta*V)/gamma).upper()":"+(U-delta*V)/gamma+penalty).upper()",
    "    eta=proof.direction_prices(mode)":
        """    eta=proof.direction_prices(mode)
    mean_dir=proof.direction_prices(mean)
    eta=[a+2*mean_price*ellipse_center*b for a,b in zip(eta,mean_dir,strict=True)]""",
    "bound=shape_integral(oracle,u,prices,qeff,scale,local_mean)":
        "bound=ellipse_integral(oracle,u,prices,qeff,scale,local_mean,mean_price,ellipse_price)",
})
bound.__globals__.update(settings)
bound.__globals__["ellipse_integral"]=oracle


def signed_chunk(job):
    state,rows,raw_metric=job
    ctx.prec=128
    modulus,center,variance=map(proof.a_row,raw_metric)
    maximum=arb(-100)
    metrics={}
    with patch.object(signed,"RESERVE",RESERVE):
        for tag,box,dyadic,blend,floor,coeff,amplitude,ellipse,encoded_delta in rows:
            delta=Q(encoded_delta)
            if (len(dyadic)!=11 or any(type(m) is not int for m in dyadic)
                    or coeff is None or not amplitude or type(amplitude) is not bool
                    or delta not in DELTAS or not Q(107,100)<=Q(floor)<=2):
                raise ValueError(f"Invalid exact stage-100 price in box {tag}")
            kwargs=settings|{"DELTA":delta}
            with patch.multiple(base,**kwargs),patch.dict(bound.__globals__,kwargs):
                if delta not in metrics:
                    metrics[delta]=base.prerequisites(state)
                for panels,n in ((380,54),(760,95),(1500,190)):
                    cap=bound(state,box,dyadic,panels,n,metrics[delta],Q(blend),Q(floor),
                              coeff,modulus.upper(),True,Q(ellipse),center,variance)
                    if cap<0:
                        maximum=max(maximum,cap.upper())
                        break
                else:
                    raise ValueError(f"Unverified high ellipse cell {tag}: {box}")
    return proof.endpoints(maximum)


def priced_chunk(job):
    stage47=base.stage47
    with patch.multiple(stage47, GAIN=GAIN, CUT=CUT):
        return stage47.priced_chunk(job)


def proof_pins():
    path=Path(__file__)
    return base.proof_pins() | {path.name:sha256(path.read_bytes()).hexdigest()}


def replay(tape,pool,workers):
    scope=(tape["rho"],tape["reserve"],tape["stage_index"],tape["gain"],tape["low_a"])
    if scope!=("393/500","1/4000",100,"17/5","13/200"):
        raise ValueError("Changed exact stage-100 scope")
    if tape["full_metric_low"]!={"price":"3","reserve":"1/4000","panels":1400,"bins":128}:
        raise ValueError("Changed low branch")
    state=tape["stage"]
    priced,analytic,blended=tape["cover"]["passed"],tape["cover"]["rejected"],tape["blend_cover"]
    if (len(priced),len(analytic),len(blended),sum(Q(row[-2])>0 for row in blended))!=(87,0,207,14):
        raise ValueError("Changed stage-100 cover counts")
    proof.check_cover_partition([[row[0], row[1]] for row in priced]+
                                [[row[1], row[2]] for row in blended],analytic)
    g=base.full_resolvent(ex(RATE),state,arb(3),reserve=ex(RESERVE),panels=1400)
    raw=base.verify_low_amplitude(state,ex(CUT),GAIN,*g[:3],bins=128)
    if not raw<ex(Q(7118,1000000)):
        raise ValueError("Changed low raw moment bound")
    pjobs=[(state,tape["witness"],part) for part in base.stage47.later.partition(priced,workers)]
    bjobs=[(state,part,list(map(proof.endpoints,g[:3])))
           for part in base.stage47.later.partition(blended,workers)]
    upper=max(map(proof.a_row,pool.map(priced_chunk,pjobs)))
    negative=max(map(proof.a_row,pool.map(signed_chunk,bjobs)))
    if not (upper<arb(9)/4 and negative<0):
        raise ValueError("Incomplete directed high-amplitude support")
    print("Fixed .786 stage 100 gain 17/5, low raw",raw.upper(),"inherited",upper.upper(),
          "blended",negative.upper(),"87 priced, 207 directional, 14 nonzero ellipse prices",flush=True)


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--receipt",type=Path,default=RECEIPT)
    parser.add_argument("--workers",type=int,default=3)
    args=parser.parse_args()
    if args.workers<1:
        parser.error("Choose at least one support worker")
    tape=json.loads(lzma.decompress(args.receipt.read_bytes()))
    if tape["source_sha256"]!=proof_pins():
        raise ValueError("Changed stage-100 proof sources")
    ctx.prec=128
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        replay(tape["record"],pool,args.workers)


if __name__=="__main__":
    main()
