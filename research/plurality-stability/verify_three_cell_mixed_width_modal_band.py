"""Replay a complete adaptive directed band cover for mixed width palettes."""
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
import argparse
from pathlib import Path
from subprocess import run
from sys import executable
import json
import os

here=Path(__file__).resolve().parent
axis=here/"check_three_cell_mixed_width_modal_axis.py"
rank=here/"check_three_cell_mixed_width_modal_rank.py"
parser=argparse.ArgumentParser()
parser.add_argument("--receipt",type=Path)
opts=parser.parse_args()
assert 1-Fraction(837,1000)-Fraction(43,100)*Fraction(28,75)==Fraction(37,15000)

def assess(a,b):
    low,high=f"0.{a:04d}",f"0.{b:04d}"
    arguments=["--low",low,"--high",high]
    env={**os.environ,"OPENBLAS_NUM_THREADS":"1"}
    compact=run([executable,"-Bu",str(rank),*arguments],capture_output=True,encoding="utf-8",env=env)
    assert compact.returncode==0,(low,high,compact.stdout,compact.stderr)
    modal=run([executable,"-Bu",str(axis),*arguments],capture_output=True,encoding="utf-8",env=env,check=True)
    ans={"low":low,"high":high,"operator":compact.stdout.strip().splitlines()[-1],
         "modal":modal.stdout.strip().splitlines()[-1]}
    print(ans,flush=True)
    return [ans]

tasks=[(a,min(a+4,9028)) for a in range(8985,9028,4)]
with ThreadPoolExecutor(max_workers=2) as pool:
    rows=[row for slot in pool.map(lambda x:assess(*x),tasks) for row in slot]
assert all(a["high"]==b["low"] for a,b in zip(rows,rows[1:]))
assert rows[0]["low"]=="0.8985" and rows[-1]["high"]=="0.9028"
if opts.receipt is not None:
    opts.receipt.write_text(json.dumps({"operator_complement":"837/1000","rank_coefficient":"43/100",
                                       "modal_fraction":"28/75","rows":rows},indent=2)+"\n")
print("Complete cover",len(rows),flush=True)
