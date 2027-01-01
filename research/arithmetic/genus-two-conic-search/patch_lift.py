"""Generate a local version of the upstream conic lifter with node constraints."""
from pathlib import Path
src=Path('models/lift_conics.py').read_text()
def replace(a,b):
    global src
    assert src.count(a)==1
    src=src.replace(a,b)
replace('    rows = independent_rows(J, p)', '''    # A conic through a node can make the original system deficient.
    # Restrict to lifts through those nodes. A missed lift can only
    # reduce the pool. Check all returned identities over Q as before.
    extra = []
    for z in nodes:
        vals=[z[0]**i*z[1]**j*z[2]**k for i,j,k in MON2]
        if sum(a*b for a,b in zip(vals,qmod)) % p == 0:
            J.append([vals[i] for i in free_q]+[0]*22)
            extra.append((vals[i0],[vals[i] for i in free_q]))
    rows = independent_rows(J, p)''')
replace('        R = Phi(X)','        R = Phi(X) + [v+sum(x*y for x,y in zip(row,X)) for v,row in extra]')
replace('    S = readsextic(pos[0]);','    global nodes\n    nodes = [list(map(int,l.split())) for l in open(pos[3])]\n    S = readsextic(pos[0]);')
Path('lift.py').write_text(src)
