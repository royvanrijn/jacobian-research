"""Directed raw-moment and mean bounds for the full adverse radial form."""

from flint import arb, arb_mat, arb_poly
import numpy as np

from check_three_cell_ellipsoidal_phase_tilts import square_enclosure
from check_three_cell_profile_sine import a_row


def _core_moments(denominator, decays, size, panels):
    """Integrate the Hankel moments by midpoint quadrature with relative exponents."""
    step = arb(10)/panels
    moments = [[arb(0) for _ in range(count)] for count in size]
    errors = [[arb(0) for _ in range(count)] for count in size]
    derivative = denominator.derivative()
    second_derivative = derivative.derivative()
    for i in range(panels):
        cell = (i*step).union((i+1)*step).nonnegative_part()
        midpoint = (i+arb(1)/2)*step
        divisor = denominator(cell)
        if not divisor > 0:
            raise ValueError(f"Tilted diagonal lost positivity in panel {i}")
        d1, d2 = derivative(cell), second_derivative(cell)
        inv = 1/divisor
        for family, decay in enumerate(decays):
            weight = 2*(-decay*cell**2).exp()*inv
            log_first = -2*decay*cell-d1*inv
            first = weight*log_first
            second = weight*(square_enclosure(log_first)-2*decay-d2*inv+square_enclosure(d1*inv))
            center = 2*(-decay*midpoint**2).exp()/denominator(midpoint)
            power, first_power, second_power = arb(1), arb(0), arb(0)
            for j in range(size[family]):
                moments[family][j] += center
                curvature = second*power+2*j*first*first_power+j*(j-1)*weight*second_power
                errors[family][j] += abs(curvature).upper()
                center *= midpoint
                power, first_power, second_power = power*cell, power, first_power
    for family, e in enumerate(errors):
        for j, bound in enumerate(e):
            radius = (step**3*bound/24).upper()
            moments[family][j] = step*moments[family][j]+(-radius).union(radius)
    return moments


def _add_tail(moments, denominator, decays):
    for family, decay in enumerate(decays):
        start = 100*decay
        for j in range(len(moments[family])):
            order = (arb(j)+2)/2
            moments[family][j] += start.gamma_upper(order)/(denominator*decay**order)


def full_resolvent(rate, stage, price, *, reserve, panels=4000):
    """Enclose (raw modulus, signed mean slope, mean budget, spectral margin).

    The caller must pass the live flat-row singleton stage with its
    mode weights and the certified omitted spectral tail. The reserve
    defines the threshold for that same adverse set. The input
    stage's modal trial, row and spectrum must describe the same operator.
    """
    if not (arb(7)/10 <= rate < 1 and price > 0 and reserve >= 0 and panels > 0):
        raise ValueError("The full tilted resolvent needs a positive price and the flat row")
    bank = stage["bank"]
    weights = list(map(a_row, stage["spectrum"]["mode_weights"]))
    if len(weights) < 2 or not all(w > 0 for w in weights):
        raise ValueError("Nonpositive finite kernel mode")
    n = len(weights)
    roots = [w.sqrt() for w in weights]
    rho_squared = square_enclosure(rate)
    tail = a_row(stage["spectrum"]["tail"]).upper()
    threshold = (2-tail-reserve).lower()
    diagonal = price*threshold
    row_coefficients = list(map(a_row, bank["row"]))
    modal_coefficients = list(map(a_row, bank["coefficients"]))
    if len(modal_coefficients) != n or not all(c > 0 for c in row_coefficients):
        raise ValueError("Invalid polynomial data for the stage row or modal trial")
    row = arb_poly(row_coefficients)
    denominator = (diagonal/4)*row-2/arb.pi().sqrt()
    tail_d = diagonal*arb(11)/25
    tail_w1 = 20*(-100*rho_squared).exp()/arb.pi().sqrt()
    if not (denominator[0]>0 and tail_d>tail_w1 and 200*rho_squared>1):
        raise ValueError("Trial price does not bound the tilted diagonal")
    core = _core_moments(denominator, (1-2*rho_squared, 1-rho_squared, arb(1)),
                         (1, n, 2*n-1), panels)
    _add_tail(core, (tail_d-tail_w1).union(tail_d),
              (1-rho_squared, arb(1), 1+rho_squared))

    # Coordinate zero represents the balance vector. The remaining
    # coordinates represent the finite spectral feature vectors.
    raw = arb_mat(n+1,n+1)
    raw[0,0] = core[0][0]
    for i in range(n):
        raw[0,i+1] = raw[i+1,0] = roots[i]*core[1][i]
        for j in range(i,n):
            raw[i+1,j+1] = raw[j+1,i+1] = roots[i]*roots[j]*core[2][i+j]

    U = arb_mat(n+1,2)
    U[0,0] = 1
    norm = a_row(bank["norm"]).sqrt()
    U[0,1] = -a_row(bank["center"])/norm
    for i, coef in enumerate(modal_coefficients):
        U[i+1,1] = coef/(roots[i]*norm)
    g = arb_mat(n+1,1)
    g[2,0] = 2/(arb.pi().sqrt()*roots[1])
    UR = raw*U
    G = U.transpose()*UR
    if not (G[0,0] > 0 and G.det() > 0):
        raise ValueError("The balance and modal probe Gram is not positive definite")
    inverse = G.inv()
    # Project both constraints in the diagonal inverse metric before
    # subtracting the finite adverse spectral operator.
    B = UR*inverse
    restricted = raw-B*UR.transpose()
    ell_full = restricted*g
    ell = arb_mat(n,1,[ell_full[i,0] for i in range(1,n+1)])
    modal = arb_mat(n,1,[B[i,1] for i in range(1,n+1)])

    M = arb_mat(n,n,[(1 if i==j else 0)-price*restricted[i+1,j+1]
                      for i in range(n) for j in range(n)])
    middle = np.array([[float(M[i,j].mid()) for j in range(n)] for i in range(n)])
    factor = np.linalg.inv(np.linalg.cholesky(middle))
    scale = 2**40
    proposal = arb_mat(n,n,[arb(round(t*scale))/scale for t in factor.flat])
    projected = proposal*M*proposal.transpose()
    margin = min((projected[i,i]-sum(abs(projected[i,j]).upper()
                                     for j in range(n) if j!=i)).lower() for i in range(n))
    if not margin > 0:
        raise ValueError(f"The finite resolvent did not verify positivity: {margin}")
    rhs = arb_mat(n,2,[v for i in range(n) for v in (modal[i,0],ell[i,0])])
    proposed = np.linalg.solve(middle,np.array([[float(rhs[i,j].mid()) for j in range(2)]
                     for i in range(n)]))
    z = arb_mat(n,2,[arb(round(t*scale))/scale for t in proposed.flat])
    image = M*z
    residual = proposal*(rhs-image)
    r2 = [sum(square_enclosure(abs(residual[i,j]).upper())
              for i in range(n)) for j in range(2)]
    base = rhs.transpose()*z+z.transpose()*rhs-z.transpose()*image

    def inverse_entry(i,j):
        radius = (r2[i]*r2[j]).sqrt()/margin
        return base[i,j]+(-radius.upper()).union(radius.upper())

    amplitude = price*inverse_entry(0,0)-inverse[1,1]
    slope = (g.transpose()*B)[0,1]+price*inverse_entry(1,0)
    variance = (g.transpose()*restricted*g)[0,0]+price*inverse_entry(1,1)
    if not (amplitude > 0 and variance > 0 and slope.is_finite()):
        raise ValueError("A finite positive tilted ellipse was not established")
    return amplitude,slope,variance,margin
