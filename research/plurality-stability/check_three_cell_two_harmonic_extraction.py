"""Joint angular-parameter and mass-shape proof for two harmonics."""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from fractions import Fraction as Q
import inspect
import json
from math import comb, factorial
from pathlib import Path

from flint import arb,arb_poly,ctx
import check_three_cell_positive_slack_extraction as base
from check_three_cell_cubic_tilt_comparison import rescale_source

ALPHA=Q(4,5)
ETA=Q(9,100)
COEFFICIENTS=tuple(map(Q,(".815","1.385","1.975","3.055","4.985","8.415","14.565","25.645","45.815","82.795","150.995","277.4","512")))
SIZE=13
EXACT=base.exact
exact=EXACT
Fraction=Q
SHAPE=inspect.getsource(base.certify)
begin=SHAPE.index("    if degree==1:")
end=SHAPE.index("    m2=",begin)
SHAPE=SHAPE[:begin]+"""    left,right=degree
    damping=(-EXACT(right)).exp()
    weights=[damping*EXACT(left**(j-1)/factorial(j)) for j in range(1,SIZE+1)]
    terms = [(k,sum(weights[j-1]*power_fourier(j,k) for j in range(k,SIZE+1))
              -EXACT(ALPHA if k==1 else ALPHA*ETA if k==2 else 0))
             for k in range(1,SIZE+1)]
    powers = [sum(weights[j-1]*comb(j,k) for j in range(max(k,1),SIZE+1))
              for k in range(SIZE+1)]
    powers[0]+=EXACT(ALPHA*ETA)
    powers[1]-=EXACT(ALPHA)
    powers[2]-=EXACT(2*ALPHA*ETA)
    powers[0]-=sum(weights[j-1]*power_fourier(j,0) for j in range(1,SIZE+1))
    poly=arb_poly(powers)
"""+SHAPE[end:]


def power_fourier(j,k):
    total=sum(Q(2)**(1-n)*comb(j,n)*comb(n,(n-k)//2) for n in range(k,j+1,2))
    return EXACT(total/2 if k==0 else total)


exec(compile(SHAPE,"<joint positive-angular parameter>", "exec"),globals())


def check_cell(interval):
    ctx.prec=96
    l,r=interval
    lo=EXACT(l)
    bound=(-EXACT(r)).exp()*sum(EXACT(c)*lo**j/factorial(j+1)
                                   for j,c in enumerate(COEFFICIENTS))
    if bound > EXACT(ALPHA):
        return "scalar",str(l),str(r)
    shape=certify(interval)
    return "joint",str(l),str(r),shape[1:]


basis_certify=rescale_source(base.certify,"<shaped PT5 positive polynomial>",{
    "    if degree==1:\n        return degree,None,0\n":"",
    "for k in range(1,degree+1)]":"for k in range(1,max(2,degree)+1)]",
    "-(coeff if k==1 else 0)))":"-(coeff if k==1 else ETA*coeff if k==2 else 0)))",
    "powers=[exact(comb(degree,j)) for j in range(degree+1)]":
        "powers=[exact(comb(degree,j)) for j in range(max(2,degree)+1)]",
    "powers[1]-=exact(coeff)":"powers[1]-=exact(coeff)\n        powers[2]-=exact(2*ETA*coeff)",
    "powers[0]-=exact(sum(":"powers[0]+=exact(ETA*coeff)\n        powers[0]-=exact(sum(",
})
basis_certify.__globals__.update(ETA=ETA,COEFFICIENTS=COEFFICIENTS)


def recheck_basis():
    return [basis_certify(j) for j in range(1,SIZE+1)]


def proof_pins():
    sources=(Path(__file__),Path(base.__file__),Path(rescale_source.__code__.co_filename))
    return {path.name:sha256(path.read_bytes()).hexdigest() for path in sources}


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=2)
    parser.add_argument("--write-receipt",action="store_true")
    args=parser.parse_args()
    if args.workers<1:
        parser.error("Choose at least one proof worker")
    intervals=[(Q(j,100),Q(j+1,100)) for j in range(1100)]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        future=pool.submit(recheck_basis)
        all_rows=list(pool.map(check_cell,intervals))
        basis=future.result()
    if not 11*Q(59,78)>(1+4*ETA)*ALPHA:
        raise ValueError("The fixed positive tail comparison failed")
    out=dict(alpha=str(ALPHA),eta=str(ETA),basis=basis,rows=all_rows,
             coefficients=list(map(str,COEFFICIENTS)),source_sha256=proof_pins())
    receipt=Path(__file__).with_name("three_cell_two_harmonic_extraction_verification.json")
    encoded=json.dumps(out,separators=(",",":"))+chr(10)
    if args.write_receipt:
        receipt.write_text(encoded)
    elif receipt.read_text()!=encoded:
        raise ValueError("The fixed angular parameter replay changed")
    print("Joint directed shaped extraction",ALPHA,ETA,
          "directed shape intervals",sum(row[0]=="joint" for row in all_rows),flush=True)


if __name__=="__main__":
    main()
