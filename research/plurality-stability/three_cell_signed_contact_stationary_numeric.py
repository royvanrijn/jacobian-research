"""Floating right-contact tests from shared Hermite-transport tail budgets.

The input encloses ordinary three-label coefficients through degree two.
Positive margins identify candidate exclusions for later directed replay.
"""

from functools import lru_cache

import numpy as np
from scipy.linalg import cho_factor, cho_solve, eigh


def _simplex_values(rho):
    high, low = np.arccos(-rho), np.arccos(rho/2)
    stability = 1/3 + 3*(high*high-low*low)/(4*np.pi**2)
    slope = (3*rho/(2*np.pi**2)
             * (high/np.sqrt(1-rho*rho)+low/(2*np.sqrt(1-rho*rho/4))))
    return stability, slope


def _degree_slice(m):
    return slice(m*(m+1)//2-1, (m+1)*(m+2)//2-1)


def _blocks(m):
    rotation = np.zeros((m+1, m+1))
    create_x = np.zeros((m+2, m+1))
    create_y = np.zeros_like(create_x)
    for k in range(m+1):
        if k:
            rotation[k-1, k] = -np.sqrt(k*(m-k+1))
        if k < m:
            rotation[k+1, k] = np.sqrt((k+1)*(m-k))
        create_x[k, k] = np.sqrt(m-k+1)
        create_y[k+1, k] = np.sqrt(k+1)
    return rotation, create_x @ rotation, create_y @ rotation


def _operators(rho, order, axes):
    """Assemble [D,T] and sum of [D,[D,T]], including the true diagonal."""
    size = (order+1)*(order+2)//2-1
    first = np.zeros((size, size))
    second = np.zeros_like(first)
    blocks = [_blocks(m) for m in range(order+1)]
    weights = (1-rho)*rho**np.arange(order+1)
    for m in range(1, order+1):
        curr = _degree_slice(m)
        for axis in axes:
            up = blocks[m][axis]
            down = blocks[m-1][axis]
            second[curr, curr] += 2*(weights[m-1]*(down @ down.T)-weights[m]*(up.T @ up))
            if m+1 <= order and len(axes) == 1:
                nxt = _degree_slice(m+1)
                first[nxt, curr] = weights[m]*up
                first[curr, nxt] = first[nxt, curr].T
            if m+2 <= order:
                nxt = _degree_slice(m+2)
                second[nxt, curr] = (second[nxt, curr]
                                     + (weights[m]-weights[m+1])*(blocks[m+1][axis] @ up))
                second[curr, nxt] = second[nxt, curr].T
    return first, second


def _tail_edge_charges(rho, order, second_count, first_scale):
    """Separate the finite and infinite tail using the angular block norm bounds."""
    def weight(m):
        return (1-rho)*rho**m

    def raising(m):
        return m*np.sqrt(m+1)

    def edge_one(m):
        return abs(first_scale)*weight(m)*raising(m)

    def edge_two(m):
        return (second_count*(1-rho)*weight(m)*raising(m)*raising(m+1))

    start = order-1
    # The ratios of all three positive scalar sequences decrease in m.
    assert rho*(start+1)*(start+2)/start**2 < 1
    assert rho*np.sqrt((start+1)*(start+2))/start < 1
    assert rho*(start+2)*np.sqrt((start+3)/(start+1))/start < 1

    # Charge each cross-edge norm to both endpoint diagonal blocks.
    charge = np.zeros((order+1)*(order+2)//2-1)
    charge[_degree_slice(order-1)] = edge_two(order-1)
    charge[_degree_slice(order)] = edge_two(order)+edge_one(order)
    m = order+1
    # Uniform lower bound on the infinitely many exterior block rows, including
    # their side of the charges. Each summand decreases past this first row.
    exterior = (2*second_count*(weight(m-1)*raising(m-1)**2+weight(m)*raising(m)**2)
                + edge_one(m-1)+edge_one(m)+edge_two(m-2)+edge_two(m))
    return charge, exterior


def _rotation(angle):
    c, s = np.cos(angle), np.sin(angle)
    return np.array([[c, s, 0, 0, 0], [-s, c, 0, 0, 0],
                     [0, 0, c*c, np.sqrt(2)*c*s, s*s],
                     [0, 0, -np.sqrt(2)*c*s, c*c-s*s, np.sqrt(2)*c*s],
                     [0, 0, s*s, -np.sqrt(2)*c*s, c*c]])


def _penalty_diagonal(rho, tau, energy, slope):
    return tau+energy*rho**np.arange(1, 3).repeat((2, 3)) + slope*np.array(
        [rho, rho, 2*rho*rho, 2*rho*rho, 2*rho*rho])


@lru_cache(maxsize=8)
def _transport_bank(rho, order):
    """Precompute shared-tail Schur lower bounds for the MP1–MP4 tests."""
    diag_index = np.diag_indices((order+1)*(order+2)//2-1)
    degree = np.arange(1, order+1).repeat(np.arange(2, order+2))
    t = rho**degree
    z = degree*t
    rotations = tuple(_rotation(angle) for angle in np.linspace(0, 7*np.pi/4, 8))
    # Transport trace and directional tests share the same residual budgets.
    first, directional = _operators(rho, order, (1,))
    _, perpendicular = _operators(rho, order, (2,))
    modes = [
        ("transport-trace", directional+perpendicular, 2, 0., (np.eye(5),)),
        ("transport-directional", directional, 1, 0., rotations[:4]),
        ("transport-first", first, 0, 1., rotations),
        ("transport-coupled", directional+3*first, 1, 3., rotations),
    ]
    bank = {name: [] for name, *_ in modes}
    for name, q, second_count, first_scale, directions in modes:
        charge, exterior = _tail_edge_charges(rho, order, second_count, first_scale)
        q = q.copy()
        q[diag_index] -= charge
        coupling = q[5:, :5]
        for energy in (-12., -3., 0., 4., 12., 28.):
            for slope in (0., .5, 2.):
                matrix = q[5:, 5:].copy()
                matrix[np.diag_indices_from(matrix)] += energy*t[5:] + slope*z[5:]
                eigenvalue = eigh(matrix, subset_by_index=[0, 0], eigvals_only=True)[0]
                lower_shift = max(-eigenvalue, exterior + max(0., -energy)*rho**(order+1))
                for ridge in (.12, .5, 1.7):
                    tau = lower_shift + ridge
                    shifted = matrix.copy()
                    shifted[np.diag_indices_from(shifted)] += tau
                    head = q[:5, :5]-coupling.T @ cho_solve(cho_factor(shifted), coupling)
                    head[np.diag_indices(5)] += tau+energy*t[:5]+slope*z[:5]
                    for rotation in directions:
                        bank[name].append((rotation.T @ head @ rotation, tau, energy, slope))
    return bank


@lru_cache(maxsize=8)
def _angular_bank(rho, order):
    """MP6 with the nonnegative last term dropped and a shared tail ledger."""
    degrees = np.arange(3, order+2)
    blocks = []
    for m in (1, 2):
        rot = _blocks(m)[0]
        blocks.append(rho**m*(m*np.eye(m+1)-(3+rho)*rot.T @ rot))
    head = np.zeros((5, 5))
    head[:2, :2], head[2:, 2:] = blocks
    output = []
    for energy in (-10., 0., 10., 25., 45., 80.):
        for slope in (0., 2., 6., 12.):
            deficits = rho**degrees*((3+rho)*degrees**2-degrees-energy-slope*degrees)
            far = rho**(order+2)*((3+rho)*(order+2)**2+max(0., -energy))
            # The positive upper envelope defining far is decreasing thereafter.
            assert rho*(order+3)**2/(order+2)**2 < 1
            tau = max(0., deficits.max(), far)
            output.append((head+np.diag(_penalty_diagonal(rho, tau, energy, slope)), tau, energy, slope))
    return output


def _lower_forms(matrices, lo, hi):
    """Max of interval termwise and midpoint quadratic lower bounds."""
    mid, radius = (lo+hi)/2, (hi-lo)/2
    eigenvalue = np.minimum(np.linalg.eigvalsh(matrices)[:, 0], 0.)
    norms = np.sum(radius*radius, axis=(1, 2))
    products = np.einsum("fij,blj->fbli", matrices, mid, optimize=True)
    quadratic = np.einsum("fbli,bli->fb", products, mid, optimize=True)
    linear = 2*np.einsum("fbli,bli->fb", abs(products), radius, optimize=True)
    local = quadratic - linear + eigenvalue[:, None]*norms
    ys, xs = np.tril_indices(5)
    products = np.stack((lo[:, :, ys]*lo[:, :, xs], lo[:, :, ys]*hi[:, :, xs],
                         hi[:, :, ys]*lo[:, :, xs], hi[:, :, ys]*hi[:, :, xs]))
    product_lo, product_hi = products.min(axis=0), products.max(axis=0)
    diagonal = xs == ys
    nonnegative = lo[:, :, xs[diagonal]]*hi[:, :, xs[diagonal]] >= 0
    product_lo[:, :, diagonal] = np.where(nonnegative, np.minimum(
        lo[:, :, xs[diagonal]]**2, hi[:, :, xs[diagonal]]**2), 0.)
    coefficients = matrices[:, ys, xs]*np.where(diagonal, 1., 2.)
    termwise = (np.maximum(coefficients, 0.) @ product_lo.sum(axis=1).T
                + np.minimum(coefficients, 0.) @ product_hi.sum(axis=1).T)
    return np.maximum(local, termwise)


def transport_margins(head_lo, head_hi, rho=.75, scaled_slope=None, *, order=None):
    """Return one lower-margin array per family on a batch of (3,5) heads.

    The tie imposes S_r(A)=S_r(T); right contact imposes r S'_r(A) <=
    scaled_slope, which defaults to the simplex's value. A positive entry
    is a numerical rejection proposal. The result is not interval arithmetic.
    """
    lo, hi = np.asarray(head_lo, dtype=float), np.asarray(head_hi, dtype=float)
    if lo.shape != hi.shape or lo.ndim != 3 or lo.shape[1:] != (3, 5) or np.any(lo > hi):
        raise ValueError("Expected ordered endpoint arrays of shape (n, 3, 5)")
    if not 0 < rho < 1:
        raise ValueError("Expected an interior positive correlation")
    stability, cap = _simplex_values(rho)
    if scaled_slope is not None:
        cap = scaled_slope
    if order is None:
        order = max(30, int(np.ceil(7/(1-rho))))
    families = dict(_transport_bank(rho, order))
    families["transport-angular-mp6"] = _angular_bank(rho, order)
    answer = {}
    for family, entries in families.items():
        best = np.full(len(lo), -np.inf)
        for start in range(0, len(entries), 32):
            rows = entries[start:start+32]
            matrices = np.stack([row[0] for row in rows])
            tau, energy, slope = np.array([row[1:] for row in rows]).T
            constants = (2/3)*tau + (stability-1/3)*energy + cap*slope
            lower = _lower_forms(matrices, lo, hi) - constants[:, None]
            best = np.maximum(best, lower.max(axis=0))
        answer[family] = best
    return answer


def pair_winner_rows(model, gaps, lo, hi, prices, *, price_free=True, unshifted=False,
                     rho=.75, eps=2e-8):
    """Build stationarity rows for three pair contrasts of the shared score residual.

    A row uses the contrast between labels i and j on their winner regions.
    The half-tail shift bounds its squared score residual by (rho^3/2)^2
    times the exact remaining pair Parseval mass. Transfer rows express the
    full disagreement Parseval mass as a linear panel-assignment feature.
    """
    rows, rhs = [], []
    price_lo, price_hi = prices
    cap = rho**3
    for transfer, shift, polynomial_gaps in gaps:
        if shift != cap/2 and not (unshifted and shift == 0):
            continue
        factor = max(shift**2, (cap-shift)**2)
        for i, j in ((0, 1), (0, 2), (1, 2)):
            contrast = np.eye(3)[i]-np.eye(3)[j]
            ref = model.ref[i]-model.ref[j] if transfer else np.zeros(5)
            if transfer:
                reference_contrast = model.reference_label @ contrast
                full_budget = (contrast[None, :]-reference_contrast[:, None])**2
            else:
                full_budget = 2/3
            # At any head contrast z, the tangent to ||c-ref||² is a lower bound.
            contrast_lo, contrast_hi = lo[i]-hi[j], hi[i]-lo[j]
            center = (contrast_lo+contrast_hi)/2
            nearest_reference = np.clip(ref, contrast_lo, contrast_hi)
            anchors = (center,) if np.array_equal(center, nearest_reference) else (center, nearest_reference)
            for free in (False, True) if price_free else (False,):
                if free:
                    # Each residual coordinate has zero mean, so subtracting
                    # the true price contrast charges its square on the full space.
                    gap_ij = polynomial_gaps[:, i, j]
                    gap_ji = polynomial_gaps[:, j, i]
                    price_budget = max(abs(price_hi[i]-price_lo[j]),
                                       abs(price_hi[j]-price_lo[i]))**2
                else:
                    gap_ij = polynomial_gaps[:, i, j] - (price_hi[j]-price_lo[i])
                    gap_ji = polynomial_gaps[:, j, i] - (price_hi[i]-price_lo[j])
                    price_budget = 0.
                cost = np.zeros((model.n, 3))
                cost[:, i] = np.maximum(gap_ij, 0.)**2
                cost[:, j] = np.maximum(gap_ji, 0.)**2
                if transfer:
                    cost -= factor*full_budget
                for anchor in anchors:
                    row = model.row()
                    row[:model.assign] = cost.ravel()
                    head_i = model.assign+5*i
                    head_j = model.assign+5*j
                    tangent = 2*factor*(anchor-ref)
                    row[head_i:head_i+5] = tangent
                    row[head_j:head_j+5] = -tangent
                    row[model.slack] = -1
                    limit = factor*(anchor @ anchor-ref @ ref)+price_budget+eps
                    rows.append(row)
                    rhs.append(limit if transfer else limit+factor*full_budget)
    return rows, rhs
