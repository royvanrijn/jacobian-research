"""Directed angular extraction with a joint first and second tilt budget."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import factorial
from pathlib import Path

from flint import ctx
import check_three_cell_two_harmonic_extraction as two
import check_three_cell_positive_slack_extraction as old
import check_three_cell_additive_positive_extraction as positive

BETA=Q(11,40)
ALPHA=Q(4,5)
CHI=Q(9,125)
exact=two.EXACT
RECEIPT=Path(__file__).with_name('three_cell_joint_shaped_additive_extraction_verification.json')

patches={
    "    terms = [": "    ap=BETA*right\n    terms = [",
    "ALPHA if k==1 else ALPHA*ETA if k==2 else 0":
        "ALPHA+4*ap/5 if k==1 else ALPHA*ETA+ap/2 if k==2 else 0",
    "powers[0]+=EXACT(ALPHA*ETA)": "powers[0]+=EXACT(ALPHA*ETA+ap/2)",
    "powers[1]-=EXACT(ALPHA)": "powers[1]-=EXACT(ALPHA+4*ap/5)",
    "powers[2]-=EXACT(2*ALPHA*ETA)": "powers[2]-=EXACT(2*ALPHA*ETA+ap)",
}
shape_namespace=dict(two.certify.__globals__)|{"BETA":BETA}
source=two.SHAPE
for old_text,new_text in patches.items():
    if source.count(old_text)!=1:
        raise ValueError(f"Unmatched angular source marker {old_text}")
    source=source.replace(old_text,new_text)
exec(compile(source,str(Path(__file__)),"exec"),shape_namespace)
shape=shape_namespace["certify"]

def check_range(ab):
    ctx.prec=96
    tests=[]
    work=[ab]
    while work:
        a,b=work.pop()
        aa=exact(a)
        dd=(-exact(b)).exp()
        # T<=2H1, while H2 of SPT1 is the second cosine (2*c*c-1).
        generic=dd*sum(exact(c)*aa**j/factorial(j+1)
                       for j,c in enumerate(old.COEFFICIENTS))
        combo=dd*sum(exact(c)*aa**j/factorial(j+1)
                     for j,c in enumerate(two.COEFFICIENTS))
        if generic>exact(ALPHA+4*CHI+2*BETA*b):
            tests.append((str(a),str(b),"unshaped"))
        elif combo>exact(ALPHA+Q(25,8)*BETA*b):
            # PT10 gives H(c*c)<=6/5 H1 and PT6 gives
            # H(c*c)>=-2H1. Therefore H1+.09H(cos 2 theta)>=.64H1.
            tests.append((str(a),str(b),"shaped"))
        else:
            try:
                result=shape((a,b))
            except ValueError:
                if b-a<=Q(1,100000):
                    raise
                m=(a+b)/2
                work.extend(((m,b),(a,m)))
            else:
                tests.append((str(a),str(b),result[1:]))
    return tests

def pins():
    paths=(Path(__file__),Path(two.__file__),two.Path(two.__file__).with_name(
        "three_cell_two_harmonic_extraction_verification.json"),Path(old.__file__),old.RECEIPT,
        Path(positive.__file__),positive.RECEIPT)
    return {path.name:sha256(path.read_bytes()).hexdigest() for path in paths}

if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("--workers",type=int,default=1)
    p.add_argument("--write-receipt",action="store_true")
    args=p.parse_args()
    if args.workers<1:
        raise ValueError('Choose at least one proof worker')
    l,r=0,1100
    tasks=[(Q(j,100),Q(j+1,100)) for j in range(l,r)]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        out=[]
        for j,ans in enumerate(pool.map(check_range,tasks),l):
            out.extend(ans)
    assert Q(59,78)>2*BETA and 11*(Q(59,78)-2*BETA)>ALPHA+4*CHI
    panels=[(Q(row[0]),Q(row[1])) for row in out]
    if (panels[0][0]!=0 or panels[-1][1]!=11 or
            not all(a<b for a,b in panels) or
            not all(b==c for (_,b),(c,_) in zip(panels,panels[1:]))):
        raise ValueError("The exact angular-parameter cover has a gap")
    tape=dict(alpha=str(ALPHA),chi=str(CHI),beta=str(BETA),cover=out,source_sha256=pins())
    encoded=json.dumps(tape,separators=(",",":"))+chr(10)
    if args.write_receipt:
        RECEIPT.write_text(encoded)
    elif RECEIPT.read_text()!=encoded:
        raise ValueError("The directed shaped and additive replay changed")
    print("Joint shaped and additive extraction",ALPHA,CHI,BETA,
          len(out),"directed angular intervals",flush=True)
