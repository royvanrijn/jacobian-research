"""Numerical pilot for fixed balanced panel rearrangements."""

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction
from itertools import combinations, product
import json
from pathlib import Path
from unittest.mock import patch

from flint import ctx
import numpy as np
from scipy.special import comb, eval_hermitenorm, factorial, ndtr, ndtri

import check_three_cell_signed_contact_exact_head as exact
import check_three_cell_signed_contact_signed_transfer as signed
from three_cell_signed_contact_finite_swaps import build, midpoint, solve, solved
import three_cell_signed_contact_finite_swaps as swaps
from three_cell_signed_contact_panel_kernel import HERMITE_INDICES
import three_cell_signed_contact_shared_head as shared
import three_cell_signed_contact_winner_transport as transport


BINS = signed.BINS
COUNT = BINS**2
INITIAL_RANDOM = 314241
COARSE_LEAVES = Path(__file__).with_name("three_cell_signed_contact_finite_swaps_experiment.json")


def arrangements(limit=3):
    identity = np.arange(COUNT)
    candidates = [identity]
    for i, j in combinations(range(COUNT), 2):
        permutation = identity.copy()
        permutation[i], permutation[j] = j, i
        candidates.append(permutation)
    if limit == 3:
        for i, j, k in combinations(range(COUNT), 3):
            permutation = identity.copy()
            permutation[[i,j,k]] = [j,k,i]
            candidates.append(permutation)
            permutation = identity.copy()
            permutation[[i,j,k]] = [k,i,j]
            candidates.append(permutation)
    return np.array(candidates, dtype=int)


def improve(masses, kernel, starts, rng):
    """Deterministic local permutation search using swap passes."""
    pair_swaps = arrangements(2)
    order = np.arange(COUNT)
    best = (-np.inf, order)
    def energy(permuted):
        return np.einsum("...ci,cd,...di->...",permuted,kernel,permuted,optimize=True)
    for start in [*starts, *(rng.permutation(order) for _ in range(12))]:
        for _ in range(100):
            vectors = masses[start[pair_swaps]]
            values = energy(vectors)
            candidate = int(np.argmax(values))
            if candidate == 0 or values[candidate] <= values[0] + 1e-14:
                break
            start = start[pair_swaps[candidate]]
        score = float(energy(masses[start]))
        if score > best[0]:
            best = (score, start)
    return best


def mass_search(masses, kernel, rng):
    vectors = masses[PERMUTATIONS]
    scores = np.einsum("...ci,cd,...di->...",vectors,kernel,vectors,optimize=True)
    cycle = int(np.argmax(scores))
    ordered = np.argsort(scores)
    score, permutation = improve(masses,kernel,PERMUTATIONS[ordered[-6:]],rng)
    return dict(identity=float(scores[0]), transposition=float(max(scores[:121])),
                three_cycle=float(scores[cycle]), local=score,
                permutation=permutation.tolist())


def conditional_moments(index, degree):
    lo, hi = ndtri(index/BINS), ndtri((index+1)/BINS)
    factor = BINS/np.sqrt(2*np.pi)
    def boundary(edge, n):
        if not np.isfinite(edge):
            return 0.
        return np.exp(-edge*edge/2)*eval_hermitenorm(n-1,edge)/np.sqrt(factorial(n))
    return np.array([1., *(factor*(boundary(lo,n)-boundary(hi,n)) for n in range(1,degree+1))])


def conditional_second(means, a, b):
    # Product decomposition for normalized probabilists' Hermites.
    k = np.arange(min(a,b)+1)
    terms = factorial(k)*comb(a,k)*comb(b,k)*np.sqrt(factorial(a+b-2*k)/(factorial(a)*factorial(b)))
    return terms @ means[a+b-2*k]


def one_dimensional_cross(source, target, reflect, degree, level):
    # Exact for the Gaussian symmetries; otherwise tanh-sinh in the
    # within-panel uniform variable. The reflected quantile avoids 1-u near 1.
    coarse = conditional_moments(source,degree+2)
    if (source == target and not reflect) or (source+target == BINS-1 and reflect):
        return np.array([[conditional_second(coarse,j,k)*((-1)**k if reflect else 1)
                          for k in range(degree+1)] for j in range(3)])
    # Stable evaluation of both logistic endpoints avoids subtracting
    # a number extremely close to one in the two outer panels.
    step = 2.**(-level)
    t = step*np.arange(-int(4.5/step), int(4.5/step)+1)
    z = np.pi*np.sinh(t)
    upper = np.exp(-np.logaddexp(0.,-z))
    lower = upper[::-1].copy()
    weights = step*np.pi*np.cosh(t)*upper*lower
    def quantile(j, orientation):
        u,v = (upper,lower) if not orientation else (lower,upper)
        return np.where(j<BINS/2,ndtri((j+u)/BINS),-ndtri((BINS-1-j+v)/BINS))
    x,y = quantile(source,False),quantile(target,reflect)
    ix,iy = np.arange(3)[:,None],np.arange(degree+1)
    # Index arrays broadcast across the integration nodes.
    f = eval_hermitenorm(ix,x[None,:])/np.sqrt(factorial(ix))
    g = eval_hermitenorm(iy[:,None],y[None,:])/np.sqrt(factorial(iy[:,None]))
    result = (f*weights)@g.T
    result[0] = conditional_moments(target,degree)
    result[:,0] = coarse[:3]
    return result


def probe_data(degree, level):
    modes = np.array([(i,n-i) for n in range(1,degree+1) for i in range(n,-1,-1)])
    cross = {(a,b,f): one_dimensional_cross(a,b,f,degree,level)
             for a,b,f in product(range(BINS),range(BINS),(0,1))}
    panels = list(product(range(BINS),repeat=2))
    styles = list(product((0,1),repeat=3))
    fit = np.empty((COUNT,COUNT,len(styles),1+len(HERMITE_INDICES[1:]),len(modes)))
    true_second = np.empty((COUNT,len(modes),len(modes)))
    source_ix = np.array(HERMITE_INDICES)
    for c, (a,b) in enumerate(panels):
        tx,ty = conditional_moments(a,2*degree),conditional_moments(b,2*degree)
        gx = np.array([[conditional_second(tx,i,j) for j in range(degree+1)]
                       for i in range(degree+1)])
        gy = np.array([[conditional_second(ty,i,j) for j in range(degree+1)]
                       for i in range(degree+1)])
        true_second[c] = (gx[modes[:,0,None],modes[None,:,0]]
                          *gy[modes[:,1,None],modes[None,:,1]])
        source_gram = np.array([[conditional_second(tx,i,k)*conditional_second(ty,j,l)
                                 for k,l in HERMITE_INDICES] for i,j in HERMITE_INDICES])
        for d,(xx,yy) in enumerate(panels):
            for style,(f,g,swap) in enumerate(styles):
                targets = (yy,xx) if swap else (xx,yy)
                ia,ib = modes.T[::-1] if swap else modes.T
                cross_x = cross[a,targets[0],f][source_ix[:,0,None],ia[None,:]]
                cross_y = cross[b,targets[1],g][source_ix[:,1,None],ib[None,:]]
                fit[c,d,style] = np.linalg.solve(source_gram,cross_x*cross_y)
    return modes, fit, true_second


def style_local(moments, weight, starts, rng, valid=None):
    """Optimize within-panel reflections and coordinate exchanges."""
    base = np.arange(COUNT)
    result = (-np.inf,None,None,None)
    vectors = moments*weight[None,None,None,None,:]

    if valid is None:
        valid = np.ones(vectors.shape[:3],dtype=bool)
        starts = [*starts,*(rng.permutation(base) for _ in range(10))]
    for permutation in [base,*starts]:
        style = valid[base,permutation].argmax(axis=1)
        stack = vectors[base,permutation,style]
        total = stack.sum(axis=0)
        for _ in range(12):
            changed = 0
            for i in range(COUNT):
                total -= stack[i]
                a = vectors[i,permutation[i]]+total
                scores = np.sum(a*a,axis=(1,2))
                scores[~valid[i,permutation[i]]] = -np.inf
                j = int(np.argmax(scores))
                changed += int(style[i]!=j)
                style[i] = j
                stack[i] = vectors[i,permutation[i],j]
                total += stack[i]
            remove = total-stack[:,None]-stack[None,:]
            forward = vectors[base[:,None],permutation[None,:]][:,:,:,None,:,:]
            backward = vectors[base[None,:],permutation[:,None]][:,:,None,:,:,:]
            a = remove[:,:,None,None]+forward+backward
            scores = np.square(a).sum(axis=(-1,-2))
            moves = valid[base[:,None],permutation[None,:]][:,:,:,None]
            moves = moves & valid[base[None,:],permutation[:,None]][:,:,None,:]
            scores[~moves] = -np.inf
            scores[np.tril_indices(COUNT)] = -np.inf
            i,j,k,l = np.unravel_index(int(np.argmax(scores)),scores.shape)
            if scores[i,j,k,l] <= np.sum(total*total)+1e-14:
                if not changed:
                    break
            else:
                permutation = permutation.copy()
                permutation[i],permutation[j] = permutation[j],permutation[i]
                style[i],style[j] = k,l
                stack[i],stack[j] = vectors[i,permutation[i],k],vectors[j,permutation[j],l]
                total = stack.sum(axis=0)
        score = float(np.sum(total*total))
        if score > result[0]:
            result = (score,permutation.copy(),style.copy(),(total/weight).copy())
    return result


def geometric_pieces():
    """Global sign/swap symmetry and its induced bin and Hermite permutations."""
    cells = np.array(list(product(range(BINS),repeat=2)))
    indices = list(HERMITE_INDICES[1:])
    for first, second, swap in product((1,-1),(1,-1),(0,1)):
        rows = cells[:,::-1].copy() if swap else cells.copy()
        for j, sign in enumerate((first,second)):
            if sign < 0:
                rows[:,j] = BINS-1-rows[:,j]
        destination = BINS*rows[:,0]+rows[:,1]
        pullback = [indices.index((b,a) if swap else (a,b)) for a,b in indices]
        sign = [first**a*second**b for a,b in indices]
        yield destination, np.array(pullback), np.array(sign)


def local_kernel_build(box, rate, lifted):
    """Reuse the exact cone and expose the existing normalized Mehler variables."""
    captured = []
    original = signed.mehler_rows

    def capture(problem,*args,**kwargs):
        captured.append(problem.variables)
        return original(problem,*args,**kwargs)

    with patch.object(signed,"mehler_rows",capture):
        data,matrices = build(box,rate,lifted=lifted)
    return data,matrices,captured[0]


def to_float(matrix):
    return np.array([float(a.mid()) for a in matrix.ravel()]).reshape(matrix.shape)


def exact_piece_vectors(masses, deviations, coordinates, weight, rate):
    """Each allowed entry is a weighted head and joint residual-test slice."""
    grid = swaps.SETUP[0].grid
    features = to_float(grid.features)
    head = masses[:,:,None]*features[:,None,1:]+deviations
    full = np.empty((COUNT,3,COUNT))
    for c, local in enumerate(swaps.SETUP[2]):
        whitened = coordinates[c]
        k = np.column_stack((whitened,-whitened.sum(axis=1)))
        full[c,:,:-1] = (masses[c,:,None]*to_float(grid.kernel_mean[:-1,c])
                        +deviations[c]@to_float(local.kernel_coefficients)
                        +k.T@to_float(local.kernel_root).T)
        full[c,:,-1] = masses[c]-full[c,:,:-1].sum(axis=1)
    rates = float(transport.RHO)**MODE_DEGREES[:5]
    panel_moments = features[:-1]/COUNT
    values = np.zeros((COUNT,COUNT,8,3,5+COUNT-1))
    valid = np.zeros(values.shape[:3],dtype=bool)
    orbits = np.empty((COUNT,8),dtype=int)
    for k,(destination,pullback,sign) in enumerate(geometric_pieces()):
        transformed = head[:,:,pullback]*sign
        moments = np.concatenate((masses[:,:,None],transformed*rates),axis=2)
        tail = full[:,:,np.argsort(destination)[:-1]]-moments@panel_moments.T
        whitened = tail@RESIDUAL_FACTOR[rate].T
        values[np.arange(COUNT),destination,k] = np.concatenate((transformed*weight,whitened),axis=2)
        valid[np.arange(COUNT),destination,k] = True
        orbits[:,k] = destination
    return values,valid,orbits


def orbit_seeds(orbits, rng):
    groups = sorted({tuple(sorted(set(row))) for row in orbits})
    seeds = [column.copy() for column in orbits.T]
    for _ in range(10):
        start = np.arange(COUNT)
        for group in groups:
            start[list(group)] = rng.permutation(group)
        seeds.append(start)
    return seeds


def regression_check(vector, prediction, permutation, style, weights):
    """Conservative support bound using the joint covariance of all new probes."""
    norm = np.linalg.norm(prediction*weights)
    directions = prediction*weights**2 / norm
    error = 0.
    for c,d in enumerate(permutation):
        # The exact conditional residual covariance is target variance minus
        # the known regression projection. Midpoint evaluation is diagnostic.
        residual = SECOND[d]-FIT[c,d,style[c]].T@GRAMS[c]@FIT[c,d,style[c]]
        scope = vector[c]
        for i,row in enumerate(scope):
            spent = row @ np.linalg.solve(GRAMS[c],row)
            budget = max(0., row[0]/COUNT-spent)
            error += np.sqrt(budget * max(0.,directions[i]@residual@directions[i]))
    return dict(raw_error=error, support_lower_bound=max(0.,norm-error)**2)


def run_trial(spec):
    path,rate,mode = spec
    box = signed.path_box(path) if path != "simplex" else transport.simplex_box(COORDINATES)
    if mode == "contracted":
        contracted = exact.contract(box)
        if contracted is None:
            return dict(path=path,rate=str(rate),mode=mode,status="EmptyContractedBox")
        box,_ = contracted
    try:
        data,matrices,local_start = local_kernel_build(box,rate,lifted=mode=="lifted")
    except ValueError as exc:
        if str(exc) != "Empty retained head interval":
            raise
        return dict(path=path,rate=str(rate),mode=mode,status="EmptyHeadInterval")
    result, report = solve(data[0],matrices)
    report.update(path=path,rate=str(rate),mode=mode)
    if not solved(result):
        return report
    _,grid,head,_,_,m,d,*_ = data
    masses = midpoint(m,result.x)
    deviations = midpoint(d,result.x)
    actual_head = midpoint(head,result.x)
    features = np.array([[float(x.mid()) for x in row] for row in grid.features[:,1:]])
    kernel = KERNELS[rate]
    rng = np.random.default_rng(INITIAL_RANDOM)
    report["panel_averages"] = mass_search(masses,kernel,rng)
    vector = np.concatenate((masses[:,:,None],masses[:,:,None]*features[:,None,:]+deviations),axis=2)
    projected = np.einsum("cif,cdsfn->cdsin",vector,FIT,optimize=True)
    weights = (float(rate)**MODE_DEGREES)**0.5
    score,permutation,style,prediction = style_local(
        projected,weights,[np.argsort(report["panel_averages"]["permutation"])],rng)
    report["quantile_projection"] = dict(energy=score, permutation=permutation.tolist(),
                                         styles=style.tolist(),
                                         **regression_check(vector,prediction,permutation,style,weights))
    end = local_start+COUNT*(COUNT-1)*2
    coordinates = np.array(result.x[local_start:end]).reshape(COUNT,COUNT-1,2)
    exacts,valid,orbits = exact_piece_vectors(masses,deviations,coordinates,weights[:5],rate)
    best,best_permutation,best_style,_ = style_local(
        exacts,np.ones(exacts.shape[-1]),orbit_seeds(orbits,rng),rng,valid)
    report["orthogonal_pieces"] = dict(energy=best, permutation=best_permutation.tolist(),
                                       styles=best_style.tolist())
    report["actual_head_energy"] = float(np.sum(actual_head**2*(float(rate)**np.array([1,1,2,2,2]))))
    report["threshold"] = float(signed.simplex_values(rate)[0].mid())
    return report


def main():
    import clarabel
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=5)
    parser.add_argument("--degree",type=int,default=8)
    parser.add_argument("--limit",type=int,default=0)
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    ctx.prec = signed.PRECISION

    global COORDINATES, PERMUTATIONS, KERNELS, FIT, MODE_DEGREES, SECOND, GRAMS, RESIDUAL_FACTOR
    archive = signed.read_record(signed.RECEIPT)
    caps,data,_,whiten,local,reference = signed.prepare(archive,args.workers)
    swaps.SETUP = data,whiten,local,reference,caps
    COORDINATES = transport.coordinates_matrix()
    PERMUTATIONS = arrangements()
    KERNELS, RESIDUAL_FACTOR = {}, {}
    from three_cell_signed_contact_directed_kernel import directed_rectangular_grid
    for rate in transport.BAND + (transport.RHO,):
        table = signed.panel_data(BINS) if rate==transport.RHO else None
        if table is None:
            grid = directed_rectangular_grid(BINS,rate)
        else:
            grid = table.grid
        KERNELS[rate] = to_float(grid.kernel_joint)*COUNT**2
        comparison = directed_rectangular_grid(BINS,transport.RHO**2/rate)
        RESIDUAL_FACTOR[rate] = np.linalg.inv(np.linalg.cholesky(to_float(comparison.tail_gram[:-1,:-1])))
    modes,FIT,SECOND = probe_data(args.degree,4)
    means = to_float(data.grid.features)
    GRAMS = to_float(data.grid.feature_covariance)+means[:,:,None]*means[:,None,:]
    MODE_DEGREES = modes.sum(axis=1)
    previous = json.loads(COARSE_LEAVES.read_text())
    specs = [(case["path"],Fraction(case["rate"]),case["mode"]) for case in previous["cases"]
             if case["status"] in transport.FEASIBLE]
    if args.limit:
        specs = specs[:args.limit]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        jobs = {pool.submit(run_trial,spec):i for i,spec in enumerate(specs)}
        cases = [None]*len(jobs)
        for job in as_completed(jobs):
            case = job.result()
            cases[jobs[job]] = case
            print(case["path"],case["mode"],case.get("panel_averages"),case.get("quantile_projection"),
                  case.get("threshold"),flush=True)
    receipt = dict(assurance="floating-point midpoint and quadrature", clarabel=clarabel.__version__,
                   degree=args.degree, requested_cases=len(specs), cases=cases)
    args.output.write_text(json.dumps(receipt,indent=2)+"\n")


if __name__=="__main__":
    main()
