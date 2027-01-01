from pathlib import Path
import hashlib
rows=Path('models/lat/sel_E.txt').read_text().splitlines()
assert len(rows)==5240
selected=sorted(range(257,len(rows)+1),key=lambda n:hashlib.sha256(rows[n-1].split()[1].encode()).digest())[:768]
for n in selected:
    a=rows[n-1].split()
    print(n,a[3],a[4])
