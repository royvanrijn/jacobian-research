"""Exact witnesses for all nine rows against 13,3461 and a triangle.

Run from the root with Python 3.12.3, PARI/GP 2.15.4 and g++ 13.3.0.
"""
import json
from itertools import product
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from check_rado_values import CHECK, COMMON, LOCAL_TESTS, gp

# Keys are weights (half the normalized valuations), entries q, B(13q), B(3461q).
ROWS = {
    (0, 0): (189653, 441, 2809),
    (0, 1): (41389, 361, 324),
    (0, 2): (72421, 441, 784),
    (1, 0): (75869, 4, 25),
    (1, 1): (630997, 3844, 7396),
    (1, 2): (10357, 100, 144),
    (2, 0): (158621, 144, 625),
    (2, 1): (455149, 16, 484),
    (2, 2): (1182677, 16, 400),
}
EXTRA = {(13, 3461): 9, (10357, 75869): 1764, (13, 96557): 0}


def check():
    if set(ROWS) != set(product(range(3), repeat=2)):
        raise ValueError("incomplete row requests")
    cases = EXTRA.copy()
    for weights, (q, b1, b2) in ROWS.items():
        for p, b, k in zip((13, 3461), (b1, b2), weights, strict=True):
            if q <= 3461 or b <= 0 or (b & -b) != 4**k or (p, q) in cases:
                raise ValueError((p, q, b, k))
            cases[p, q] = b
    if any(cases[pair] % 8 != 4 for pair in [(13, 10357), (13, 75869), (10357, 75869)]):
        raise ValueError("triangle")
    # Use the same signed symbol normalization as the small examples. Compare
    # every unit bit with cubic localization and three sums with direct GP paths.
    tests = [[p, q, b] for (p, q), b in cases.items()]
    commands = f"\ncases={tests};\n" + r"""
{
  for(i=1,#cases,
    my(p=cases[i][1],q=cases[i][2],b=cases[i][3]);
    require(isprime(p) && isprime(q) && p<q && p%3448==13 && q%3448==13,"vertices");
    require(localbit(vertex(q),singleton(vertex(p)),0)==b%2,"unit bit");
    if(p==13 && (q==3461 || q==10357 || q==96557),
       require(value([p,q])==b,"direct symbol sum")))
}
print(vector(432,i,my(r=i-1);mseval(M,pairedplus,if(r==431,[oo,0],if(r,[0,-1/r],[0,oo])))))
"""
    out = gp(COMMON + LOCAL_TESTS + CHECK + commands)
    marker, table = out.split("21 pairs and 2 four-prime products passed\n")
    values = json.loads(table)
    if not marker or len(values) != 432 or values[-1] != 2:
        raise ValueError("Manin paths")
    data = " ".join(map(str, values)) + "\n" + "".join(f"{p} {q}\n" for p, q in cases)
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / "rows"
        src = Path(__file__).with_name("rado_prime_rows.cpp")
        subprocess.run(["g++", "-std=c++17", "-Wall", "-O3", "-fopenmp", src, "-o", exe],
                       check=True)
        result = subprocess.run([exe], input=data, text=True, capture_output=True, check=True)
    actual = list(map(int, result.stdout.split()))
    if actual != list(cases.values()):
        raise ArithmeticError((actual, cases))
    print("21 exact bare pairs passed, all 9 rows and the valuation-two triangle")


if __name__ == "__main__":
    check()
