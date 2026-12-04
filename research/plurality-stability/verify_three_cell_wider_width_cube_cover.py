from subprocess import run
from concurrent.futures import ThreadPoolExecutor
from sys import executable
from pathlib import Path
import argparse
import json
import os
from flint import arb, fmpq as Q

epsilon=Q(1,2500)
q0=Q(9,10**6)
assert 3*arb(2).sqrt()+740*q0*arb(3).sqrt()<Q(43,10)
assert Q(89,100)/(4*q0)>3+6*Q(91,100)*q0*q0+Q(43,10)**2/(Q(49,25)*epsilon)+740**2*q0*q0/2

p=argparse.ArgumentParser()
p.add_argument("--receipt", type=Path, help="write a new verification receipt at this path")
opts=p.parse_args()
here=Path(__file__).resolve().parent
def slab(a, b, order):
    lo=f"0.{a:04d}"
    hi=f"0.{b:04d}"
    settings={"low":lo,"high":hi,"width":"47/200","panels":str(order),"pieces":"8","tail":"44"}
    args=[str(here/"check_three_cell_wider_width_cube.py")]
    for name,value in settings.items():
        args.extend(("--"+name,value))
    out=run([executable,"-Bu",*args],capture_output=True,encoding="utf-8",
            env={**os.environ,"OPENBLAS_NUM_THREADS":"1"})
    if out.returncode:
        raise RuntimeError(f"{lo}–{hi}\n{out.stdout}\n{out.stderr}")
    endpoints=[line.split("directed endpoint upper bound ",1)[1]
               for line in out.stdout.splitlines()
               if line.startswith("directed endpoint upper bound")]
    assert len(endpoints)==2
    assert all(arb(x)<Q(2499,2500) for x in endpoints)
    return {"inputs":settings,"operator_bound_enclosures":endpoints}

jobs=[(a,a+2,1900) for a in range(8985,9011,2)]
jobs.append((9011,9013,2100))
jobs.extend((a,a+1,2290) for a in range(9013,9028))
assert all(x[1]==y[0] for x,y in zip(jobs,jobs[1:]))
rows=[]
with ThreadPoolExecutor(max_workers=2) as pool:
    for row in pool.map(lambda x:slab(*x),jobs):
        print(row,flush=True)
        rows.append(row)
doc={"scope":{"floor":"47/200","lo":rows[0]["inputs"]["low"],"hi":rows[-1]["inputs"]["high"],
              "central_disk_factor":"0.000009"},
     "rows":rows}
if opts.receipt is not None:
    opts.receipt.write_text(json.dumps(doc, indent=2)+"\n")
