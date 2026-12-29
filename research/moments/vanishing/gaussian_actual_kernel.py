"""Actual Gaussian period relations over QQ. See GAUSSIAN_ACTUAL_KERNEL.md.

Operators are tuples in ascending derivative order with coefficients on
the left. Free left module elements are rows of operators. Field entries
use SymPy's QQ(t), including for polynomial operators. No jet heuristics.
"""
from itertools import combinations
from math import comb, factorial
import subprocess
from tempfile import TemporaryDirectory

import sympy as sp
from sympy.polys.matrices import DomainMatrix

import gaussian_source_hom_producer as source

T, Z = sp.symbols("t z")
Q = sp.QQ
F = Q.frac_field(T)
t, = F.gens
R = t.numer.ring
ONE = (F.one,)


def unit(i, n):
    return [F.one if j == i else F.zero for j in range(n)]


def combine(c, rows):
    return [sum((a*b for a, b in zip(c, col) if a and b), F.zero)
            for col in zip(*rows)]


def derivative(v, matrix):
    return [x.diff(t)+y for x, y in zip(v, combine(v, matrix))]


def trim(a):
    a = list(a)
    while a and not a[-1]:
        a.pop()
    return tuple(a)


def add(a, b):
    return trim((a[i] if i < len(a) else F.zero) + (b[i] if i < len(b) else F.zero)
                for i in range(max(len(a), len(b))))


def scale(c, a):
    return tuple(c*x for x in a) if c else ()


def left_d(a):
    return add((F.zero,)+a, tuple(c.diff(t) for c in a))


def product(a, b):
    result = ()
    for c in a:
        result = add(result, scale(c, b))
        b = left_d(b)
    return result


def remainder(a, b):
    while len(a) >= len(b):
        a = add(a, product((F.zero,)*(len(a)-len(b))+(-a[-1]/b[-1],), b))
    return a


def clear(a):
    q = R.one
    for v in a:
        q = q.lcm(v.denom)
    return F(q), scale(F(q), a)


def primitive(a):
    _, a = clear(a)
    g = R.zero
    for v in a:
        g = g.gcd(v.numer)
    reduced = scale(1/F(g), a)
    return scale(F(reduced[-1].denom.LC)/F(reduced[-1].numer.LC), reduced)


def krylov(v, matrix, delta=F.one):
    """First dependence of successive rows under delta*(d/dt + matrix)."""
    pivots, rows = {}, []
    while True:
        work = v[:]
        coeff = (F.zero,)*len(rows)+ONE
        for i, (row, op) in pivots.items():
            c = work[i]
            if c:
                work = [x-c*y for x, y in zip(work, row)]
                coeff = add(coeff, scale(-c, op))
        if not any(work):
            return rows, coeff
        i = next(i for i, a in enumerate(work) if a)
        c = 1/work[i]
        pivots[i] = ([x*c for x in work], scale(c, coeff))
        rows.append(v)
        v = [delta*x for x in derivative(v, matrix)]


def generic_connection(relations, n):
    """Left row reduction over QQ(t)<D>. Return connection, marks and basis lifts."""
    pivots = {}

    def reduce_row(row):
        while any(row):
            size, i = max((len(op), i) for i, op in enumerate(row))
            if i not in pivots or len(pivots[i][i]) > size:
                break
            power = size-len(pivots[i][i])
            multiplier = (F.zero,)*power+(-row[i][-1],)
            row = [add(x, product(multiplier, y)) for x, y in zip(row, pivots[i])]
        return row

    for row in relations:
        while any(row := reduce_row(row)):
            i = max(range(n), key=lambda j: (len(row[j]), j))
            old = pivots.get(i, [])
            pivots[i] = [scale(1/row[i][-1], op) for op in row]
            row = old
    if len(pivots) != n:
        raise ValueError("presentation does not have finite generic rank")
    basis = [(i, k) for i in range(n) for k in range(len(pivots[i][i])-1)]

    def normal(i, k):
        a = [()] * n
        a[i] = (F.zero,)*k+ONE
        out = [F.zero]*len(basis)
        while any(a := reduce_row(a)):
            size, j = max((len(op), j) for j, op in enumerate(a))
            out[basis.index((j, size-1))] = a[j][-1]
            a[j] = trim(a[j][:-1])
        return out

    return ([normal(i, k+1) for i, k in basis],
            [normal(i, 0) for i in range(n)], basis)


def cyclic(matrix, marks, basis):
    """Prefer a literal marker. Otherwise prescribe a basis of jets at a regular point."""
    r, n = len(matrix), len(marks)
    for i, v in enumerate(marks):
        rows, op = krylov(v, matrix)
        if len(rows) == r:
            return [ONE if i == j else () for j in range(n)], rows, op
    a = 0
    while any(x.denom.evaluate(0, a) == 0 for row in matrix for x in row):
        a += 1
    v, lift = [F.zero]*r, [()]*n
    for k in range(r):
        jet = v
        for _ in range(k):
            jet = derivative(jet, matrix)
        for j, (i, order) in enumerate(basis):
            value = F(jet[j].numer.evaluate(0, a))/F(jet[j].denom.evaluate(0, a))
            c = (int(j == k)-value)*(t-a)**k/factorial(k)
            v[j] += c
            lift[i] = add(lift[i], (F.zero,)*order+(c,))
    rows, op = krylov(v, matrix)
    assert len(rows) == r
    return lift, rows, op


def exterior(matrix, m):
    """Matrix of the induced system on m-row minors of a solution matrix."""
    indices = list(combinations(range(len(matrix)), m))
    positions = {a: i for i, a in enumerate(indices)}
    result = []
    for a in indices:
        row = [F.zero]*len(indices)
        for i, j in enumerate(a):
            others = a[:i]+a[i+1:]
            for k, c in enumerate(matrix[j]):
                if c and k not in others:
                    key = tuple(sorted(others+(k,)))
                    row[positions[key]] += (-1)**abs(key.index(k)-i)*c
        result.append(row)
    return result


def leading(x, p):
    """Valuation and initial coefficient at monic p, or at infinity (p=None)."""
    if p is None:
        return x.denom.degree()-x.numer.degree(), R.ground_new(x.numer.LC/x.denom.LC)
    a, b, order = x.numer, x.denom, 0
    while not a.rem(p):
        a, order = a.exquo(p), order+1
    while not b.rem(p):
        b, order = b.exquo(p), order-1
    return order, (a*b.gcdex(p)[0]).rem(p)


def local_roots(coeffs, p):
    """All roots in the residue field, represented by polynomial lifts of degree < deg p."""
    if p is None or p.degree() == 1:
        poly = sp.Poly.from_dict({(j,): c.get((0,), Q.zero) for j, c in coeffs.items()},
                                 Z, domain=Q)
        return [R.ground_new(Q.convert(x)) for x in poly.ground_roots()]
    field = Q.alg_field_from_poly(sp.Poly(p.as_expr(), T, domain=Q))
    poly = sp.Poly.from_dict({(j,): field(c.to_dense()) for j, c in coeffs.items()},
                             Z, domain=field)
    roots = []
    for factor, _ in poly.rep.factor_list()[1]:
        if factor.degree() == 1:
            a, b = factor.to_list()
            roots.append(R.from_list((-b/a).to_list()))
    return roots


def shift(op, delta, c):
    """Substitute delta*d/dt + c for the Euler derivation in op."""
    out = ()
    power = ONE
    for v in op:
        out = add(out, scale(v, power))
        power = add((F.zero,)+power, tuple(delta*x.diff(t)+c*x for x in power))
    return out


def traces(op, delta, p, start):
    """Possible sums of logarithmic residues over a closed point."""
    branches = [op]
    for k in range(start, 1):
        next_branches = []
        for a in branches:
            lc = {j: leading(x, p) for j, x in enumerate(a) if x}
            level = min(v+j*k for j, (v, _) in lc.items())
            coeffs = {j: c for j, (v, c) in lc.items() if v+j*k == level}
            for c in local_roots(coeffs, p):
                if k < 0:
                    power = t**(-k) if p is None else F(p)**k
                    next_branches.append(shift(a, delta, F(c)*power))
                elif p is None:
                    yield c.get((0,), Q.zero)
                else:
                    # Trace of multiplication by c in QQ[t]/p.
                    yield sum(((c*t.numer**i).rem(p).get((i,), Q.zero)
                               for i in range(p.degree())), Q.zero)
        branches = next_branches


def plucker_bound(matrix, m):
    """Degree bound for primitive maximal minors of a rank-m solution space."""
    b = exterior(matrix, m)
    entries = [x for row in b for x in row if x]
    places = {p.monic() for x in entries for p, _ in x.denom.factor_list()[1]}
    bound = Q.zero
    for p in [None]+sorted(places, key=str):
        delta = -t if p is None else F(p)/F(p.diff(0))
        start = min([0]+[leading(delta*x, p)[0] for x in entries])
        possible = []
        for i in range(len(b)):
            _, op = krylov(unit(i, len(b)), b, delta)
            possible.extend(traces(op, delta, p, start))
        if not possible:
            return -1
        bound -= min(possible)
    return int(sp.floor(Q.to_sympy(bound)))


def terms(op):
    """Polynomial Weyl terms (t-degree, derivative order, coefficient)."""
    for j, x in enumerate(op):
        if x.denom.degree() > 0:
            raise ValueError("polynomial operator required")
        for (i,), a in x.numer.items():
            yield i, j, a/x.denom.LC


def fall(k, j):
    return comb(k, j)*factorial(j) if k >= j else 0


def indicial(op):
    data = list(terms(primitive(op)))
    w = min(i-j for i, j, _ in data)
    b = sp.Poly(sum(Q.to_sympy(c)*sp.ff(Z, j) for i, j, c in data if i-j == w),
                Z, domain=Q)
    last = max((int(x) for x in b.ground_roots() if x.is_Integer and x >= 0),
               default=-1)
    return data, w, last


def series(op, initial):
    """Extend the determining Wick jet by the triangular coefficient recurrence."""
    data, w, last = indicial(op)
    values = initial(last+1)
    if len(values) != last+1 or not any(values):
        raise ValueError("cyclic period requires its nonzero determining jet")

    def get(n):
        while len(values) < n:
            k = len(values)
            diagonal, rest = Q.zero, Q.zero
            for i, j, c in data:
                l = k+w-i+j
                if l == k:
                    diagonal += c*fall(k, j)
                elif l >= j:
                    rest += c*fall(l, j)*values[l]
            values.append(-rest/diagonal)
        return values[:n]

    return get, values[:]


def minimize(matrix, rows, op, initial):
    """Minimal annihilator of the specified nonzero series. No factor oracle."""
    get, jet = series(op, initial)
    tests = []
    for m in range(1, len(rows)):
        bound = plucker_bound(matrix, m)
        if bound < 0:
            tests.append((m, bound, 0))
            continue
        _, flat = clear(tuple(x for row in rows[:m+1] for x in row))
        r = len(matrix)
        degrees = [max(x.numer.degree() for x in flat[j:j+r])
                   for j in range(0, len(flat), r)]
        degree = bound+sum(sorted(degrees)[1:])
        width = (degree+1)*(m+1)
        precision = width+4
        system = []
        while True:
            values = get(precision+m)
            for k in range(len(system), precision):
                system.append([values[k-i+j]*fall(k-i+j, j) if k >= i else Q.zero
                               for j in range(m+1) for i in range(degree+1)])
            null = DomainMatrix.from_list(system, Q).to_field().nullspace().to_list()
            if not null:
                tests.append((m, degree, precision))
                break
            v = null[0]
            candidate = trim(F(R.from_list(list(reversed(v[j:j+degree+1]))))
                             for j in range(0, width, degree+1))
            image = combine(candidate, rows[:len(candidate)])
            _, check = krylov(image, matrix)
            last = indicial(check)[2]
            if last < precision:
                tests.append((m, degree, precision))
                return primitive(candidate), jet, tests
            precision = max(2*precision, last+1)
    return primitive(op), jet, tests


def pole_order_bound(op, p, right_order):
    """Bound ord U for U*op of order <= right_order modulo p."""
    # U has constant (residue-field) coefficients to the left of D.
    data = [(j, *leading(x, p)) for j, x in enumerate(op) if x]
    s = max(j-v for j, v, _ in data)
    poly = sum(sp.ff(Z, v)*(c*p.diff(0)**v).rem(p).as_expr()
               for j, v, c in data if j-v == s)
    norm = sp.Poly(sp.resultant(p.as_expr(), poly, T), Z, domain=Q)
    roots = [int(x) for x in norm.ground_roots() if x.is_Integer and x >= 0]
    return max([-1, right_order-s]+roots)


def contract(op, images, lift):
    """Polynomial generators of all relations on images mod op, then substitute lift."""
    n = len(images)
    rows = [[op]+[()]*n]
    poles = {p.monic() for p, _ in op[-1].numer.factor_list()[1]}
    qs = []
    for i, a in enumerate(images):
        q, b = clear(a)
        poles.update(p.monic() for p, _ in q.numer.factor_list()[1])
        qs.append(q)
        rows.append([scale(-F.one, b)]+[(q,) if i == j else () for j in range(n)])
    relations = rows[:]
    for p in sorted(poles, key=str):
        limits = [leading(q, p)[0]-1 for q in qs]
        rhs = max([-1]+[k+len(row[0])-1 for k, row in zip(limits, rows[1:])
                        if k >= 0 and row[0]])
        limits.insert(0, pole_order_bound(op, p, rhs))
        # Kernel of (U_j) -> sum U_j row_j modulo p, over QQ.
        vectors, equations = [], {}
        for row, limit in zip(rows, limits):
            for _ in range(limit+1):
                for h in range(p.degree()):
                    v = [scale(t**h, x) for x in row]
                    for i, entry in enumerate(v):
                        for j, x in enumerate(entry):
                            for (a,), c in x.numer.rem(p).items():
                                equations.setdefault((i, j, a), {})[len(vectors)] = c/x.denom.LC
                    vectors.append(v)
                row = [left_d(x) for x in row]
        if not vectors:
            continue
        system = [[eq.get(i, Q.zero) for i in range(len(vectors))]
                  for eq in equations.values()]
        for coeffs in source.nullspace(system, len(vectors), Q):
            rel = [() for _ in range(n+1)]
            for c, v in zip(coeffs, vectors):
                if c:
                    rel = [add(x, scale(F(c)/F(p), y)) for x, y in zip(rel, v)]
            assert all(x.denom.degree() == 0 for a in rel for x in a)
            relations.append(rel)
    pulled = []
    for row in relations:
        v = [add(x, product(row[0], y)) for x, y in zip(row[1:], lift)]
        if any(v):
            pulled.append(v)
    return pulled


def solve(matrix, marks, basis, coefficients):
    """coefficients(i,n) gives the first n actual Taylor coefficients of mark i."""
    lift, rows, op = cyclic(matrix, marks, basis)
    inverse = DomainMatrix.from_list(rows, F).inv().to_list()
    images = [trim(combine(row, inverse)) for row in marks]

    def initial(n):
        values = [Q.zero]*n
        for i, a in enumerate(lift):
            if a:
                raw = coefficients(i, n+len(a)-1)
                for k, j, c in terms(a):
                    for l in range(k, n):
                        values[l] += c*fall(l-k+j, j)*raw[l-k+j]
        return values

    full = primitive(op)
    minimal, jet, tests = minimize(matrix, rows, full, initial)
    coords = [remainder(a, minimal) for a in images]
    torsion = contract(full, images, lift)
    kernel = torsion if minimal == full else contract(minimal, coords, lift)
    return dict(source_rank=len(rows), image_rank=len(minimal)-1, lift=lift,
                full=full, jet=jet, tests=tests, minimal=minimal, coordinates=coords,
                torsion=torsion, kernel=kernel)


def import_op(entries):
    a = ()
    for (i, j), c in entries:
        a = add(a, (F.zero,)*j+(F(Q.convert(sp.Rational(c)))*t**i,))
    return a


def gaussian(data):
    """Run on the sparse standard-Gaussian QQ input of gaussian_source_hom_producer."""
    field, n, phase = source.normalize(data)
    if field.K != Q:
        raise ValueError("only rational coefficients are supported")
    with TemporaryDirectory() as work:
        result = source.decide(data, work, timeout=0)
    s = result["exact_unlocalized_source"]
    marks = [tuple(a[0][0][:n]) for a in s["amplitude_basis"]]
    relations = [[import_op(a) for a in col] for col in zip(*s["relations"])]

    def coefficients(i, count):
        powers = {marks[i]: Q.one}
        values = []
        for j in range(count):
            values.append(sum((c*source.wick(e) for e, c in powers.items()), Q.zero)
                          / factorial(j))
            powers = source.commutative_product(powers, phase, field)
        return values

    b = [sum((field.parse(c) for _, c in terms), Q.zero)
         for terms in s["integration_b_coefficients"]]
    drop = [(tuple(e), field.parse(c)) for e, c in s["original_degree_lowering_remainder"]]
    return dict(marks=marks, b=b, drop=drop, **presented(relations, len(marks), coefficients))


def modulo_source(lifts, relations, n):
    """Return generators as classes in D^n/N. Compute left bases over polynomial D."""
    def encode(matrix):
        def polynomial(op):
            return "+".join(f"({c})*t^{i}*Dt^{j}" for i, j, c in terms(op)) or "0"
        return ",\n".join("["+",".join(map(polynomial, row))+"]" for row in matrix)

    script = f'''LIB "dmodapp.lib";
{source.EMITTER}
ring R=0,(t,Dt),dp;
def W=Weyl();setring W;
option(redSB);
module N={encode(relations)};
module M={encode(lifts)};
module B=std(N);
module A=B,reduce(M,B);
module C=std(A);
module K=reduce(C,B);
int i,j;
for(i=1;i<=ncols(K);i++){{
  for(j=1;j<={n};j++){{emitPolynomial(K[j,i],"x");}}
}}
print("REDUCTION_COMPLETE");quit;
'''
    run = subprocess.run(["Singular", "-q", "--random=1"], input=script, text=True,
                         capture_output=True, check=True)
    if "REDUCTION_COMPLETE" not in run.stdout or "?" in run.stdout or run.stderr:
        raise ValueError("polynomial reduction failed: "+run.stdout[-800:]+run.stderr)
    entries, ops = [], []
    for line in run.stdout.splitlines():
        if line.startswith("TERM|"):
            _, c, exp = line.split("|")
            entries.append((tuple(map(int, exp.split(","))), c))
        elif line == "ENDPOLY":
            ops.append(import_op(entries))
            entries = []
    if not ops or len(ops) % n:
        raise ValueError("missing reduction output")
    return [ops[i:i+n] for i in range(0, len(ops), n) if any(ops[i:i+n])]


def presented(relations, n, coefficients):
    """Solve from a whole polynomial presentation with n marked generators."""
    matrix, images, basis = generic_connection(relations, n)
    result = solve(matrix, images, basis, coefficients)
    torsion = modulo_source(result["torsion"], relations, n)
    kernel = (torsion if result["source_rank"] == result["image_rank"]
              else modulo_source(result["kernel"], relations, n))
    return dict(result, source_relations=relations, image_relations=result["kernel"],
                kernel=kernel, torsion=torsion)


def period(result, amplitude):
    """Coordinates of sum c*t^k*X^alpha given as triples (alpha,k,c) after gaussian()."""
    n = len(result["marks"][0])
    pending = {}
    for alpha, k, c in amplitude:
        if len(alpha) != n or any(type(j) is not int or j < 0 for j in (*alpha, k)):
            raise ValueError("invalid amplitude exponent")
        alpha = tuple(alpha)
        a = F(source.Field().parse(c))*t**k
        pending[alpha] = add(pending.get(alpha, ()), (a,))
    marks = dict(zip(result["marks"], result["coordinates"]))
    value = ()
    while pending:
        alpha = max(pending, key=sum)
        op = pending.pop(alpha)
        if alpha in marks:
            value = add(value, product(op, marks[alpha]))
            continue
        b = sum(c*sum(alpha)**i for i, c in enumerate(result["b"]))
        for e, c in result["drop"]:
            v = e[n+1:-1]
            beta = tuple(x+y-z for x, y, z in zip(alpha, e[:n], v))
            if min(beta) < 0:
                continue
            coeff = -c*(-1)**sum(v)/b
            for j, k in zip(beta, v):
                coeff *= fall(j+k, k)
            lower = (F.zero,)*e[-1]+(F(coeff)*t**e[n],)
            pending[beta] = add(pending.get(beta, ()), product(op, lower))
    return remainder(value, result["minimal"])
