"""Pick lines across coefficient heights regardless of conic multiplicity."""
from pathlib import Path
import sys
base=Path(sys.argv[1])
nodes=[tuple(map(int,l.split())) for l in (base/'nodes').read_text().splitlines()]
used={tuple(map(int,l.split()[:3])) for l in (base/'scores').read_text().splitlines()}
seen=[0]*5
for row in sys.stdin:
    s,_,a,b,c=map(int,row.split())
    if (a,b,c) in used: continue
    h=max(abs(a),abs(b),abs(c))
    i=(h>50)+(h>100)+(h>200)+(h>300)
    if seen[i]>=80: continue
    if any(a*x+b*y+c*z==0 for x,y,z in nodes): continue
    seen[i]+=1
    print(a,b,c,s)
