"""Directed feasibility exclusions for planar right contacts at rho=3/4."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from itertools import product
import json
import lzma
from math import isqrt
from pathlib import Path

from flint import arb, ctx
import numpy as np

from check_three_cell_signed_contact_global import RHO, ANCHORS, exact_endpoint, simplex_numbers
from three_cell_signed_contact_directed_kernel import directed_rectangular_grid


HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "three_cell_signed_contact_coupled_verification.json.xz"
COARSE_PROBES = HERE / "three_cell_signed_contact_coupled_experiment.json"
PRECISION = 112
BITS = 42
UNIT = 1 << BITS
DEGREE = 12
HERMITE_DEGREES = (1, 1, 2, 2, 2)
PAIRS = ((0, 1), (0, 2), (1, 2))


def arbq(value):
    if isinstance(value, Fraction):
        return arb(value.numerator)/value.denominator
    return arb(value)


class Affine:
    """Sparse affine coefficients, with -1 indexing the constant."""

    def __init__(self, coefficients):
        self.coefficients = coefficients

    def __add__(self, other):
        if not isinstance(other, Affine):
            return self+constant(other)
        result = self.coefficients.copy()
        for index, value in other.coefficients.items():
            result[index] = result[index]+value if index in result else value
        return Affine({index: value for index, value in result.items() if not value.is_zero()})

    __radd__ = __add__

    def __neg__(self):
        return self*(-1)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, scalar):
        scalar = arbq(scalar)
        if scalar.is_zero():
            return Affine({})
        return Affine({index: scalar*value for index, value in self.coefficients.items()})


def constant(value):
    value = arbq(value)
    return Affine({-1: value} if not value.is_zero() else {})


def dot(coefficients, values):
    return sum((value*coefficient for coefficient, value in zip(coefficients, values, strict=True)),
               constant(0))


class ConicRows:
    def __init__(self):
        self.equalities, self.inequalities, self.socs = [], [], []
        self.box_inequalities = []
        self.variables = 0

    def new(self, *shape):
        count = int(np.prod(shape))
        indices = range(self.variables, self.variables+count)
        self.variables += count
        return np.array([Affine({index: arb(1)}) for index in indices], dtype=object).reshape(shape)

    def eq(self, *rows):
        self.equalities.extend(rows)

    def positive(self, *rows):
        self.inequalities.extend(rows)

    def box_positive(self, *rows):
        start = len(self.inequalities)
        self.box_inequalities.extend(range(start, start + len(rows)))
        self.positive(*rows)

    def soc(self, *rows):
        self.socs.append(rows)

    def energy(self, rows, energy, mass):
        self.soc(energy+mass, energy-mass, *(v*2 for v in rows))

    def rows(self):
        return (*self.equalities, *self.inequalities, *(r for cone in self.socs for r in cone))


@dataclass(frozen=True)
class PanelGrams:
    grid: object
    grams: tuple
    local: bool
    regression: tuple | None


def local_regression(grid):
    from flint import arb_mat
    from three_cell_signed_contact_directed_kernel import directed_joint_covariances

    matrices = directed_joint_covariances(grid,precision=PRECISION)
    coefficients, scale = [], []
    for covariance in matrices:
        # The omitted last kernel value is one minus all earlier values.
        cross = covariance[:5,5:]
        cross = np.column_stack((cross,-cross.sum(axis=1)))
        kernels = covariance[5:,5:]
        variances = [*kernels.diagonal(),kernels.sum()]
        a = np.array(arb_mat(covariance[:5,:5].tolist()).solve(
            arb_mat(cross.tolist())).tolist(),dtype=object)
        residual = [var-sum(cross[k,i]*a[k,i] for k in range(5))
                    for i,var in enumerate(variances)]
        if any(not x.is_finite() or not x>0 for x in residual):
            raise ArithmeticError("Could not bound the positive local regression variance")
        coefficients.append(a.T)
        scale.append([x.sqrt().upper() for x in residual])
    return np.array(coefficients,dtype=object), np.array(scale,dtype=object)


@lru_cache(maxsize=4)
def panel_data(bins, local=False):
    grid = directed_rectangular_grid(bins, RHO, precision=PRECISION)
    next_grid = directed_rectangular_grid(bins, RHO**2, precision=PRECISION)
    j = np.array([[x*p for x in h] for h,p in zip(grid.features, grid.mass, strict=True)], dtype=object)
    identity = np.diag(grid.mass)-j@j.T
    r, r2 = grid.tail_gram, next_grid.tail_gram
    joint = np.block([[identity, r], [r, r2]])
    grams = (identity, r, joint, *(x[1:,1:] for x in grid.feature_covariance))
    regression = local_regression(grid) if local else None
    return PanelGrams(grid, grams, local, regression)


def bound_whitening(weights, gram):
    product = weights@gram@weights.T
    return max((product[i,i]+sum(abs(product[i,j]) for j in range(len(product)) if i!=j)).upper()
               for i in range(len(product)))


def build_whitening(grams):
    records = []
    for gram in grams:
        numeric = np.vectorize(lambda x: float(x.mid()) if isinstance(x, arb) else float(x))(gram)
        values, vectors = np.linalg.eigh((numeric+numeric.T)/2)
        keep = values>2e-11
        vectors = (vectors[:,keep]/np.sqrt(values[keep])).T
        integers = [[round(x*UNIT) for x in row] for row in vectors]
        weights = dyadic_matrix(integers)
        bound = exact_endpoint(bound_whitening(weights, gram))
        numerator = max(UNIT, -((-bound.numerator*UNIT)//bound.denominator))
        records.append([numerator, integers])
    return records


def dyadic_matrix(rows):
    return np.array([[arb(x)/UNIT for x in row] for row in rows], dtype=object)


def checked_whitening(records, grams):
    result = []
    for (numerator, rows), gram in zip(records, grams, strict=True):
        if type(numerator) is not int or not UNIT<=numerator<=2*UNIT or not 1<=len(rows)<=len(gram):
            raise ValueError("Invalid whitening scale or row count")
        if any(len(row)!=len(gram) or any(type(x) is not int or abs(x)>UNIT*2**24 for x in row)
               for row in rows):
            raise ValueError("Invalid whitening matrix")
        weights = dyadic_matrix(rows)
        alpha = arb(numerator)/UNIT
        if not bound_whitening(weights, gram)<=alpha:
            raise ValueError("Whitening matrix fails the spectral bound")
        result.append((weights, alpha))
    return result


def affine_matrix_apply(matrix, array):
    return np.array([[dot(row, array[:, j]) for j in range(array.shape[1])]
                     for row in matrix], dtype=object)



def head_rows(problem, x, box):
    root_three = arb(3).sqrt()
    a, b, d = x[:3]
    first = np.array([a, b, *x[3:6]], dtype=object)
    second = np.array([(b*root_three-a)*Fraction(1,2), (d*root_three-b)*Fraction(1,2),
                       *x[6:9]], dtype=object)
    head = np.array([first, second, -(first+second)], dtype=object)
    for value, (lower, upper) in zip(x, box, strict=True):
        problem.box_positive(value-constant(lower), constant(upper)-value)
    # A balanced indicator has centered norm sqrt(2)/3 < 33/70.
    cap = arb(33)/70
    actual = {next(iter(value.coefficients)): arbq(l).union(arbq(h))
              for value,(l,h) in zip(x,box,strict=True)}
    enclosures = []
    for value in head.flat:
        ball = sum((coefficient*actual[index] for index, coefficient in value.coefficients.items()), arb(0))
        lower, upper = max((-cap).lower(), ball.lower()), min(cap.upper(), ball.upper())
        if lower>upper:
            raise ValueError("Empty retained head interval")
        problem.box_positive(value-constant(lower), constant(upper)-value)
        enclosures.append((lower, upper))
    return head, np.array(enclosures, dtype=object).reshape(3, 5, 2)


def simplex_stability(correlation):
    r = arbq(correlation)
    return arb(1)/3+3*((-r).acos()**2-(r/2).acos()**2)/(4*arb.pi()**2)


def spectrum_rows(problem, spectrum, head, bounds):
    r = RHO
    modes = tuple(range(1, DEGREE+1))
    w = spectrum[:DEGREE]
    mass_tail, energy_tail, square_tail, slope_tail = spectrum[-4:]
    cutoff = DEGREE+1
    total_energy = dot((r**m for m in modes), w)+energy_tail
    scaled_slope = dot((m*r**m for m in modes), w)+slope_tail
    square_score = dot((r**(2*m) for m in modes), w)+square_tail
    residual_mass = constant(Fraction(2,3))-w[0]-w[1]
    overlap = total_energy-w[0]*r-w[1]*(r*r)
    energy = square_score-w[0]*(r*r)-w[1]*(r**4)
    stability, slope = simplex_numbers()
    if not 0<slope<1:
        raise ArithmeticError("Could not verify the unit bound for the scaled slope")
    problem.eq(sum(w)+mass_tail-constant(Fraction(2,3)))
    problem.contact_equality = len(problem.equalities)
    problem.eq(total_energy-constant(stability-arb(1)/3))
    problem.positive(*spectrum, mass_tail*r**cutoff-energy_tail,
                     energy_tail*r**cutoff-square_tail, slope_tail-energy_tail*cutoff,
                     mass_tail*(cutoff*r**cutoff)-slope_tail)
    problem.contact_slope = len(problem.inequalities)
    problem.positive(constant(slope)-scaled_slope)
    problem.first_weight_floor = len(problem.inequalities)
    problem.positive(w[0]-constant(Fraction(2473,10000)), constant(9/(8*arb.pi()))-w[0])
    problem.energy([energy_tail], square_tail, mass_tail)
    for anchor in (*ANCHORS, r*r):
        value = square_score if anchor==r*r else dot((anchor**m for m in modes), w)
        problem.positive(constant(simplex_stability(anchor)-arb(1)/3)-value)
    for i, columns in enumerate((slice(0,2),slice(2,5))):
        entries = head[:,columns].ravel()
        limits = bounds[:,columns].reshape(-1,2)
        chord = sum(value*(l+h)-constant(l*h) for value,(l,h) in zip(entries,limits,strict=True))
        problem.box_positive(chord-w[i])
        problem.energy(entries, w[i], constant(1))
    return residual_mass, overlap, energy


def residual_rows(problem, z, m, charge, pair_charge, head, whiten, overlap_budget, energy):
    n = len(z)
    aggregate = z.sum(axis=1)
    overlap = z.sum(axis=0)
    problem.eq(*z.sum(axis=2).ravel(), *aggregate.sum(axis=0),
               *(overlap[i,j]-overlap[j,i] for i,j in PAIRS),
               sum(overlap[i,i] for i in range(3))-overlap_budget)
    center = (np.array((arb(1),arb(-1),arb(0)),dtype=object)/arb(2).sqrt(),
              np.array((arb(1),arb(1),arb(-2)),dtype=object)/arb(6).sqrt())
    b00,b01,b11 = (dot((center[i][a]*center[j][b] for a,b in product(range(3),repeat=2)),
                       overlap.ravel()) for i,j in ((0,0),(0,1),(1,1)))
    problem.soc(b00+b11,b00-b11,b01*2)
    problem.positive(energy-sum(charge.ravel()))
    weights, alpha = whiten[0]
    problem.energy(affine_matrix_apply(weights, aggregate).ravel(), energy*alpha, constant(1))
    for k,(i,j) in enumerate(PAIRS):
        value = overlap[i,i]+overlap[j,j]-overlap[i,j]-overlap[j,i]
        problem.positive(value*RHO**3-sum(pair_charge[k].ravel()))
        problem.energy(head[i]-head[j], constant(Fraction(2,3))-value*(1/RHO**3), constant(1))
    for c,i in product(range(n),range(3)):
        problem.energy(z[c,i], charge[c,i], m[c,i])
        for k,(j,l) in enumerate(PAIRS):
            problem.energy([z[c,i,j]-z[c,i,l]], pair_charge[k,c,i], m[c,i])
    return aggregate


def kernel_rows(problem, grid, head, m, aggregate, whiten, residual_mass, overlap):
    p = grid.mass
    phi = grid.features[:,1:]
    j = np.array([[x*mass for x in h] for h,mass in zip(phi,p,strict=True)],dtype=object)
    theta = np.array([[x*arbq(RHO**k) for x,k in zip(row,HERMITE_DEGREES,strict=True)]
                      for row in j],dtype=object)
    projected, head_score = (np.array([[dot(row,h)+constant(p[c]/3) for h in head]
                                      for c,row in enumerate(coeff)],dtype=object)
                             for coeff in (j,theta))
    v, full = m-projected, aggregate+head_score
    lo = affine_matrix_apply(grid.kernel_lo,m)
    hi = affine_matrix_apply(grid.kernel_hi,m)
    problem.positive(*(full-lo).ravel(), *(hi-full).ravel())
    weights, alpha = whiten[2]
    stacked = np.concatenate((v,aggregate))
    problem.energy(affine_matrix_apply(weights,stacked).ravel(), residual_mass*alpha, constant(1))
    weights, alpha = whiten[1]
    problem.energy(affine_matrix_apply(weights,aggregate).ravel(), overlap*alpha, constant(1))
    return full


def local_kernel_rows(problem, data, m, d, full, whiten):
    grid = data.grid
    n = len(grid.mass)
    coefficients, scale = data.regression
    error = problem.new(n,n,2)
    dev = problem.new(n,3)
    # e=(u-m*mu-a*d)/scale, with scale an upper bound on the exact
    # regression standard deviation. The third label is the negative sum.
    for source,label in product(range(n),range(3)):
        mass = grid.mass[source]
        piece = m[source,label]
        v = dev[source,label]
        weights,alpha = whiten[3+source]
        normalization = alpha.sqrt()
        deviations = [dot(row,d[source,label])*2 for row in weights]
        problem.positive(v)
        problem.soc(constant(mass*normalization),
                    (piece*2-constant(mass))*normalization,
                    *deviations, v*(2*normalization))
    flows = np.empty((n,n,3),dtype=object)
    for source,target,label in product(range(n),range(n),range(3)):
        centered = (error[source,target,label] if label<2 else
                    -(error[source,target,0]+error[source,target,1]))
        v = dev[source,label]
        problem.positive(v+centered,v-centered)
        piece = m[source,label]
        value = (piece*grid.kernel_mean[target,source]
                 +dot(coefficients[source,target],d[source,label])
                 +centered*scale[source,target])
        flows[source,target,label] = value
        problem.positive(value-piece*grid.kernel_lo[target,source],
                         piece*grid.kernel_hi[target,source]-value)
    # Source totals use the identities sum_C mu_CD=1 and sum_C a_CD=0.
    # Label totals follow from centered errors, sum_i m=p, and sum_i d=0.
    for source,label in product(range(n),range(2)):
        problem.eq(dot(scale[source],error[source,:,label]))
    # The final target equation follows from the source totals, and the
    # third label follows from the first two and the exact label totals.
    problem.eq(*(flows.sum(axis=0)[:-1,:2]-full[:-1,:2]).ravel())


def model(box, data, whiten):
    problem = ConicRows()
    grid = data.grid
    n = len(grid.mass)
    m, d, z = problem.new(n,3), problem.new(n,3,5), problem.new(n,3,3)
    charge, pair_charge = problem.new(n,3), problem.new(3,n,3)
    x, spectrum = problem.new(9), problem.new(DEGREE+4)
    problem.head_indices = tuple(next(iter(value.coefficients)) for value in x)
    problem.weight_indices = tuple(next(iter(value.coefficients)) for value in spectrum[:2])
    head, bounds = head_rows(problem,x,box)
    problem.eq(*(m.sum(axis=1)-np.array([constant(p) for p in grid.mass],dtype=object)),
               *(value-constant(Fraction(1,3)) for value in m.sum(axis=0)), *d.sum(axis=1).ravel())
    assigned = affine_matrix_apply(grid.features[:,1:].T,m).T
    problem.eq(*(assigned+d.sum(axis=0)-head).ravel())
    for c,i in product(range(n),range(3)):
        weights, alpha = whiten[3+c]
        values = [dot(row,d[c,i]) for row in weights]
        complement = constant(grid.mass[c])-m[c,i]
        problem.positive(m[c,i], complement)
        problem.energy(values, complement*alpha, m[c,i])
    residual_mass, overlap, energy = spectrum_rows(problem,spectrum,head,bounds)
    aggregate = residual_rows(problem,z,m,charge,pair_charge,head,whiten,overlap,energy)
    full = kernel_rows(problem,grid,head,m,aggregate,whiten,residual_mass,overlap)
    if data.local:
        local_kernel_rows(problem,data,m,d,full,whiten)
    return problem



def numeric_ray(problem):
    """Propose an integer ray from midpoint data. No solver enters replay."""
    import clarabel
    from scipy import sparse

    ii, jj, values = [], [], []
    rows = problem.rows()
    b = np.zeros(len(rows))
    for k,row in enumerate(rows):
        for j,value in row.coefficients.items():
            value = float(value.mid())
            if j<0:
                b[k] = value
            else:
                ii.append(k)
                jj.append(j)
                values.append(-value)
    p = problem.variables
    a = sparse.csc_matrix((values,(ii,jj)),shape=(len(rows),p))
    cones = [clarabel.ZeroConeT(len(problem.equalities)),
             clarabel.NonnegativeConeT(len(problem.inequalities)),
             *(clarabel.SecondOrderConeT(len(x)) for x in problem.socs)]
    settings = clarabel.DefaultSettings()
    settings.verbose, settings.max_threads, settings.time_limit = False, 1, 25.
    result = clarabel.DefaultSolver(sparse.csc_matrix((p,p)),np.zeros(p),a,b,cones,settings).solve()
    if str(result.status) not in ("PrimalInfeasible","AlmostPrimalInfeasible"):
        return None
    scale = max(map(abs,result.z))
    if not scale:
        return None
    ray = [round(x/scale*UNIT) for x in result.z]
    i = len(problem.equalities)
    j = i+len(problem.inequalities)
    ray[i:j] = map(lambda value: max(0,value), ray[i:j])
    for cone in problem.socs:
        square = sum(value*value for value in ray[j+1:j+len(cone)])
        root = isqrt(square)
        ray[j] = max(ray[j], root+(root*root<square))
        j += len(cone)
    return ray


def dual_affine(problem, ray, *, drop_box=False):
    rows = problem.rows()
    if len(ray)!=len(rows) or any(type(y) is not int or abs(y)>UNIT*2**12 for y in ray):
        raise ValueError("Invalid integer dual vector")
    i = len(problem.equalities)
    j = i+len(problem.inequalities)
    if any(y<0 for y in ray[i:j]):
        raise ValueError("Negative dual multiplier on the orthant")
    for cone in problem.socs:
        leader = ray[j]
        if leader<0 or leader*leader<sum(y*y for y in ray[j+1:j+len(cone)]):
            raise ValueError("Integer dual multiplier outside its Lorentz cone")
        j += len(cone)
    defect = [arb(0) for _ in range(problem.variables)]
    offset = arb(0)
    omit = {len(problem.equalities)+idx for idx in problem.box_inequalities} if drop_box else set()
    for k,(y,row) in enumerate(zip(ray,rows,strict=True)):
        if not y or k in omit:
            continue
        for index,value in row.coefficients.items():
            if index==-1:
                offset += y*value
            else:
                defect[index] += y*value
    return offset, defect


def dual_bound(problem, ray):
    offset, defect = dual_affine(problem, ray)
    # Every candidate has a realization of these auxiliaries in [-1,1].
    return (offset+sum(abs(x).upper() for x in defect)).upper()/UNIT


@lru_cache(maxsize=4)
def certificate_data(bins, local, serialized):
    data = panel_data(bins,local)
    whiten = checked_whitening(json.loads(serialized),data.grams)
    return data, whiten


def verify_exclusion(box, bins, whitening, ray, local=False):
    if type(local) is not bool or type(bins) is not int or bins not in (4,6) or local and bins!=4:
        raise ValueError("Unsupported directed panel size")
    if len(box)!=9 or any(not -1<=lo<=hi<=1 for lo,hi in box):
        raise ValueError("The retained moment box must lie in the unit cube")
    with ctx.workprec(PRECISION):
        data, whiten = certificate_data(bins,local,json.dumps(whitening,separators=(",",":")))
        return dual_bound(model(box,data,whiten),ray)


def path_id(path):
    return "".join(str(axis)+str(side) for axis,side in path)


def frontier_map(parent):
    return {path_id(entry["path"]): entry for entry in parent["frontier"]}


def box_of(entry):
    return tuple(tuple(map(Fraction,pair)) for pair in entry["box"])


def candidate_paths(path, frontier):
    source = json.loads(path.read_text())
    if "coarse_approximate_dual_probes" in source:
        chosen = [row["path"] for row in source["coarse_approximate_dual_probes"]]
    else:
        rows = [row for row in source["boxes"] if row["coupled"][0] in ("base","kernel-gap","winner")]
        rows.sort(key=lambda row: row["coupled"][1],reverse=True)
        chosen = [path_id(row["path"]) for row in rows]
    return [key for key in dict.fromkeys(chosen) if key in frontier]


def solve_path(key):
    inputs, grid, whiten = GENERATOR_DATA
    problem = model(box_of(inputs[key]),grid,whiten)
    ray = numeric_ray(problem)
    if ray is not None and dual_bound(problem,ray)<0:
        return {"path":key,"ray":ray}
    return None


def generate(parent, data, bins, paths, limit, workers, local):
    inputs = frontier_map(parent)
    choices = candidate_paths(paths,inputs)[:limit]
    grid = panel_data(bins,local)
    whitening = build_whitening(grid.grams)
    whiten = checked_whitening(whitening,grid.grams)
    global GENERATOR_DATA
    GENERATOR_DATA = inputs,grid,whiten
    if workers==1:
        witnesses = list(map(solve_path,choices))
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            witnesses = list(pool.map(solve_path,choices,chunksize=4))
    witnesses = [proof for proof in witnesses if proof is not None]
    return {"parent_sha256":sha256(data).hexdigest(),"bins":bins,"local":local,
            "whitening":whitening,"attempted":choices,"witnesses":witnesses}


def replay_task(index):
    key,box,settings,ray = REPLAY_TASKS[index]
    bound = verify_exclusion(box,**settings,ray=ray)
    if not bound<0:
        raise ValueError(f"Spatial ray has no directed separation at {key}")
    return exact_endpoint(bound.upper())


def verify(parent,data,record,materialize,workers=1):
    if record["parent_sha256"]!=sha256(data).hexdigest():
        raise ValueError("Directed overlay belongs to a different frontier")
    frontier = frontier_map(parent)
    covered, tasks, extra = set(), [], []
    fraction = Fraction(0)
    models = list(parent.get("coupled_models", []))
    for block in record.get("blocks",(record,)):
        settings = {"bins":block["bins"],"whitening":block["whitening"],
                    "local":block.get("local",False)}
        model_id = len(models)
        models.append(settings)
        for proof in block["witnesses"]:
            key, ray = proof["path"], proof["ray"]
            if key in covered or key not in frontier:
                raise ValueError("Invalid or repeated directed frontier path")
            covered.add(key)
            entry = frontier[key]
            tasks.append((key,box_of(entry),settings,ray))
            fraction += Fraction(1,2**len(entry["path"]))
            if materialize:
                extra.append({"path":entry["path"],"reason":"coupled-spatial",
                              "geometry":"coupled-spatial","witness":{"model":model_id,"ray":ray}})
    global REPLAY_TASKS
    REPLAY_TASKS = tasks
    indices = range(len(tasks))
    if workers==1:
        bounds = list(map(replay_task,indices))
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            bounds = list(pool.map(replay_task,indices,chunksize=8))
    if materialize:
        full = dict(parent,prunes=[*parent["prunes"],*extra],coupled_models=models,
                    frontier=[entry for key,entry in frontier.items() if key not in covered])
        full["status"] = "incomplete" if full["frontier"] else "excluded"
        full["counts"] = dict(parent["counts"])
        full["counts"]["coupled-spatial"] = full["counts"].get("coupled-spatial",0)+len(covered)
        materialize.write_text(json.dumps(full,separators=(",",":"))+"\n")
    return {"excluded":len(covered),"frontier":len(frontier)-len(covered),
            "excluded_ambient_fraction":str(fraction),
            "verify_upper_margin":arbq(max(bounds)).str(18) if bounds else None}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resume",required=True,type=Path)
    parser.add_argument("--verify",type=Path,nargs="?",const=RECEIPT)
    parser.add_argument("--generate",type=Path)
    parser.add_argument("--probes",type=Path,default=COARSE_PROBES)
    parser.add_argument("--bins",type=int,choices=(4,6),default=4)
    parser.add_argument("--limit",type=int,default=8)
    parser.add_argument("--workers",type=int,default=1)
    parser.add_argument("--local",action="store_true",help="generate using normalized local quadratic regression")
    parser.add_argument("--materialize",type=Path)
    args = parser.parse_args()
    if (args.generate is None)==(args.verify is None) or min(args.limit,args.workers)<1:
        parser.error("Choose either --generate or --verify, with a positive --limit")
    if args.local and args.bins!=4:
        parser.error("The directed local table is currently enabled at 4x4")
    ctx.prec = PRECISION
    data = args.resume.read_bytes()
    parent = json.loads(data)
    if parent["correlation"]!="3/4" or parent["settings"].get("regret_coordinates"):
        raise ValueError("Expected the expanded three-quarter linear-coordinate frontier")
    if args.generate:
        record = generate(parent,data,args.bins,args.probes,args.limit,args.workers,args.local)
        encoded = (json.dumps(record,separators=(",",":"))+"\n").encode()
        args.generate.write_bytes(lzma.compress(encoded,preset=9) if args.generate.suffix==".xz" else encoded)
    else:
        from check_three_cell_signed_contact_global import replay

        # The inherited records use the original 96-bit arithmetic.
        with ctx.workprec(96):
            replay(parent)
        encoded = args.verify.read_bytes()
        record = json.loads(lzma.decompress(encoded) if args.verify.suffix==".xz" else encoded)
    print(json.dumps(verify(parent,data,record,args.materialize,args.workers),sort_keys=True))


if __name__=="__main__":
    main()
