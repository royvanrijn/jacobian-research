"""Degree-sixteen contact patterns with a shared point in Erdős #939 (r = 5): exact exclusion.
Requires Singular.  Usage: python3 verify_erdos939_degree16.py [processes]   (about 15 minutes on 7 cores)

For each pattern the support points are infinity, 0, 1 and parameters p_i.  The ideal over Q is generated
by the x-coefficients of g_1 + c2 g_2 + c3 g_3 + c4 g_4, with g_j the product of the prescribed powers of
the linear factors, together with  t*c2*c3*c4*prod(differences of finite support points) - 1.
A unit ideal means: no four forms with this pattern, distinct support points and nonzero coefficients
satisfy a linear relation over any field of characteristic zero."""
import subprocess, sys
from itertools import combinations
from multiprocessing import Pool

# The seven degree-sixteen patterns of verify_erdos939_patterns.py that contain a point shared by two forms.
SHARED = [
    [(0, 5, 0, 6), (5, 0, 6, 0), (0, 6, 0, 0), (6, 0, 0, 0), (0, 0, 0, 5), (0, 0, 0, 5), (0, 0, 5, 0), (0, 0, 5, 0), (0, 5, 0, 0), (5, 0, 0, 0)],
    [(5, 0, 6, 0), (5, 6, 0, 0), (0, 0, 0, 6), (6, 0, 0, 0), (0, 0, 0, 5), (0, 0, 0, 5), (0, 0, 5, 0), (0, 0, 5, 0), (0, 5, 0, 0), (0, 5, 0, 0)],
    [(0, 5, 6, 0), (5, 6, 0, 0), (0, 0, 0, 6), (6, 0, 0, 0), (0, 0, 0, 5), (0, 0, 0, 5), (0, 0, 5, 0), (0, 0, 5, 0), (0, 5, 0, 0), (5, 0, 0, 0)],
    [(6, 6, 0, 0), (0, 0, 0, 6), (0, 0, 6, 0), (0, 0, 0, 5), (0, 0, 0, 5), (0, 0, 5, 0), (0, 0, 5, 0), (0, 5, 0, 0), (0, 5, 0, 0), (5, 0, 0, 0), (5, 0, 0, 0)],
    [(5, 6, 0, 0), (0, 0, 0, 6), (0, 0, 6, 0), (6, 0, 0, 0), (0, 0, 0, 5), (0, 0, 0, 5), (0, 0, 5, 0), (0, 0, 5, 0), (0, 5, 0, 0), (0, 5, 0, 0), (5, 0, 0, 0)],
    [(5, 5, 0, 0), (0, 0, 0, 6), (0, 0, 6, 0), (0, 6, 0, 0), (6, 0, 0, 0), (0, 0, 0, 5), (0, 0, 0, 5), (0, 0, 5, 0), (0, 0, 5, 0), (0, 5, 0, 0), (5, 0, 0, 0)],
    [(5, 6, 0, 0), (6, 5, 0, 0), (0, 0, 0, 6), (0, 0, 6, 0), (0, 0, 0, 5), (0, 0, 0, 5), (0, 0, 5, 0), (0, 0, 5, 0), (0, 5, 0, 0), (5, 0, 0, 0)],
]


def singular_code(pts):
    params = [f"p{i}" for i in range(len(pts) - 3)]
    fac = ["1", "x", "(x-1)"] + [f"(x-{p})" for p in params]
    diffs = [f"({a}-{b})" for a, b in combinations(["0", "1"] + params, 2)]
    variables = ",".join(params + ["c2", "c3", "c4", "t", "x"])
    terms = []
    for j in range(4):
        prod = "*".join(f"{f}^{r[j]}" for f, r in zip(fac, pts) if r[j])
        terms.append(("" if j == 0 else f"c{j + 1}*") + f"({prod})")
    return "\n".join([
        "option(redSB);", f"ring R=0,({variables}),dp;", "poly f=" + "+".join(terms) + ";",
        "ideal I=ideal(coeffs(f,x));", f"I=I,t*c2*c3*c4*{'*'.join(diffs)}-1;", "I=std(I);",
        'if(I[1]==1){print("UNIT");}else{print("NONUNIT");}', "quit;"]) + "\n"


def run(pts):
    assert all(sum(r[j] for r in pts) == 16 for j in range(4))
    assert all(m == 0 or m >= 5 for r in pts for m in r) and any(sum(m > 0 for m in r) == 2 for r in pts)
    proc = subprocess.run(["Singular", "-q"], input=singular_code(pts), capture_output=True, text=True, check=True)
    assert not proc.stderr.strip(), proc.stderr
    return proc.stdout.strip().splitlines()[-1]


if __name__ == "__main__":
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 7) as pool:
        results = pool.map(run, SHARED)
    assert results == ["UNIT"] * 7, results
    print("All seven degree-sixteen patterns with a shared point give the unit ideal over Q.")
