"""Semistable rational two-torsion, using the same pinned inputs as verify.py."""
import argparse
import csv
import hashlib
import io
import json
import re
import subprocess
from concurrent.futures import ThreadPoolExecutor
from itertools import product
from pathlib import Path

from verify import HERE, label, prime_powers, records, require


# GP receives only the coefficients. Return each rational point of order two,
# recording whether it is formal at two and at which bad primes it is singular.
GP = r"""
check(a)={
  my(E=ellinit(a),F=ellglobalred(E)[4],r=ellrank(E),T=elltors(E));
  my(X=nfroots(,elldivpol(E,2)),L=List(),x,y,p,sing);
  for(j=1,#X,
    x=X[j]; y=-(a[1]*x+a[3])/2; sing=List();
    if(!ellisoncurve(E,[x,y]) || ellmul(E,[x,y],2)!=[0],error("invalid point"));
    for(i=1,matsize(F)[1],
      p=F[i,1]; if(valuation(x,p)<0,next);
      if(valuation(3*x^2+2*a[2]*x+a[4]-a[1]*y,p)>0,listput(sing,p)));
    listput(L,[valuation(x,2)<0,Vec(sing)]));
  print([factorback(F),T[1],sum(i=1,#T[2],T[2][i]%2==0),r[1],r[2],r[3],Vec(L)])
};
"""


def descent(block):
    script = GP + "".join(f"check({x['ainvs']});\n" for x in block)
    r = subprocess.run(["gp", "-fq", "-s", "128M"], text=True, input=script,
                       capture_output=True, check=True)
    require(not r.stderr, r.stderr[:800])
    data = [json.loads(line) for line in r.stdout.splitlines()]
    require(len(data) == len(block), "descent count")
    return data


def product4(A, B):
    a, b, c, d = A
    e, f, g, h = B
    return tuple(x % 4 for x in (a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h))


def four_torsion():
    # A geometric lift fixed by w_d has alpha^2 = -d, where d = 1 mod 4.
    matrices = list(product(range(4), repeat=4))
    alpha = [A for A in matrices if product4(A, A) == (3, 0, 0, 3)]
    both = 0
    for A in alpha:
        for B in matrices:
            a, b, c, d = B
            det = (a*d - b*c) % 4
            if det % 2 and product4(A, B) == tuple(-x % 4 for x in product4(B, A)):
                both += 1
                require(det == 3, (A, B))
    require(both > 0, "empty four-torsion test")
    print("Matrices squaring to -I", len(alpha), "invertible anticommuting pairs", both)


def test(rows, jobs):
    count = 0
    blocks = [rows[i:i+200] for i in range(0, len(rows), 200)]
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        for block, data in zip(blocks, pool.map(descent, blocks)):
            for x, (N, order, t, lo, hi, z, points) in zip(block, data):
                primes = [p for p, power in prime_powers(N) if power == 1]
                n = len(primes)
                require(N == x["conductor"] and order == x["torsion"], label(x))
                require(t in (1, 2) and len(points) == 2**t - 1, label(x))
                require(lo <= x["rank"] <= hi, label(x))
                u, m = hi + z, x["degree"]
                v = (m & -m).bit_length() - 1
                require(u <= n-1 and v >= max(n-2, u), (label(x), n, u, v))
                x.update(t=t, u=u, n=n, v=v)
                if u == n-1:
                    for formal, singular in points:
                        # E side unramified at 2 iff formal. An odd p is
                        # allowed on the E side iff the point is singular.
                        count += 1
                        for p in primes:
                            if p != 2 and (p in singular) == bool(formal):
                                require(p % 4 == 1, (label(x), p, points))
    print("Curves", len(rows), "extremal point tests", count)


def selected(x):
    return x["u"] == x["n"]-1 and x["u"] > x["rank"]


def witnesses(rows):
    out = io.StringIO()
    fields = ["lmfdb_label", "conductor", "ainvs", "torsion", "rank", "degree", "t", "u", "n", "v"]
    writer = csv.DictWriter(out, fields, lineterminator="\n")
    writer.writeheader()
    for x in sorted(filter(selected, rows), key=lambda x: (x["conductor"], label(x))):
        writer.writerow(x)
    return out.getvalue()


def table(rows):
    lines = []
    for odd, sign in product((1, 0), (False, True)):
        part = [x for x in rows if x["conductor"] % 2 == odd and (x["rank"] > 0) == sign]
        extreme = [x for x in part if selected(x)]
        x = min(extreme, key=lambda x: (x["conductor"], label(x)))
        link = re.sub(r"^(\d+)\.([a-z]+)(\d+)$", r"\\curve{\1}{\2}{\3}", label(x))
        fields = ["Odd" if odd else "Even", r"\(>0\)" if sign else "0",
                  len(part), sum(y["u"] > y["rank"] for y in part), len(extreme),
                  sum(y["v"] == max(y["n"]-2, y["u"]) for y in part),
                  link, x["u"], x["v"]]
        lines.append(" & ".join(map(str, fields)) + r" \\")
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ecdata", type=Path, help="replay all squarefree curves with rational two-torsion")
    parser.add_argument("--jobs", type=int, default=2)
    args = parser.parse_args()
    four_torsion()
    if args.ecdata:
        args.ecdata.mkdir(exist_ok=True, parents=True)
        rows = [x for x in records(args.ecdata) if x["torsion"] % 2 == 0
                and all(e == 1 for p, e in prime_powers(x["conductor"]))]
        require(len(rows) == 29338, "squarefree population")
    else:
        with (HERE / "squarefree.csv").open() as f:
            rows = [{k: (v if k == "lmfdb_label" else json.loads(v)) for k, v in x.items()
                     if k not in ("t", "u", "n", "v")} for x in csv.DictReader(f)]
        require(len(set(map(label, rows))) == len(rows) == 484, "witness sample")
        require(all(all(e == 1 for p, e in prime_powers(x["conductor"])) for x in rows), "conductors")
    test(rows, args.jobs)
    csv_text = witnesses(rows)
    require(csv_text == (HERE / "squarefree.csv").read_text(), "witness mismatch")
    print("Extremal witnesses SHA256", hashlib.sha256(csv_text.encode()).hexdigest())
    if args.ecdata:
        print("Equalities u = v(m)", sum(x["u"] == x["v"] for x in rows))
        tex = table(rows)
        print(tex, end="")
        require(tex == (HERE / "squarefree.tex").read_text(), "table mismatch")


if __name__ == "__main__":
    main()
