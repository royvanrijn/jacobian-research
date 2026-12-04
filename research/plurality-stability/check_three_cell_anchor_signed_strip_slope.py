"""Directed relative correlation derivative using both arc-defect strips."""

from fractions import Fraction as Q

from flint import arb, ctx

from check_three_cell_two_anchor_curvature import flat, initial_row_data


LEFT = Q(393, 500)
RIGHT = Q(197, 250)
STEP = Q(1, 364000)


def enclose(x):
    return arb(x.numerator) / x.denominator


def bound(panels_per_unit=80):
    r0, r1 = map(enclose, (LEFT, RIGHT))
    d, kappa, row = initial_row_data(LEFT, LEFT)
    rlow, rhigh = r0.lower(), r1.upper()
    dlow, dhigh = (1-r1*r1).lower(), d.upper()
    a = ((1-r1)/(1+r1)).lower()
    b = (r0/d).lower()
    radius = d.sqrt()
    floor = flat.base.enclose(flat.EXTERIOR_FLOOR)
    cutoff = 10*radius
    outer = 14*radius
    if not (10*r0 > 7 and flat.flat_row_lower(arb(7)) > floor
            and 2*a*cutoff**2 > 3 and kappa-a*d > 0):
        raise ValueError("The fixed positive row bounds failed")

    c0, c1 = (2*r0/d).lower(), (2*rhigh/dlow).upper()
    b0, b1 = (2/(1+r1)**2).lower(), (2/(1+r0)**2).upper()
    d0, d1 = (2*rlow/dhigh**2).lower(), (2*rhigh/dlow**2).upper()
    g = ((1+rhigh**2)/(rlow*dlow)).upper()
    two_g_over_e = (2*g/arb(1).exp()).upper()
    if not c0 > g/arb(1).exp():
        raise ValueError("The polynomial bound failed")

    step = arb(1)/panels_per_unit
    core_count, count = 10*panels_per_unit, 14*panels_per_unit
    radial_cells = []
    for j in range(count):
        lo, hi = j*step, (j+1)*step
        if j < core_count:
            denominator = row(lo).lower()
            if not denominator > 0:
                raise ValueError("A core row denominator is not positive")
            mass = 8*d*step*((kappa-a*d)*hi**2).exp()/denominator
        else:
            mass = 2*d*lo*step*(-a*d*lo**2).exp()/floor
        radial_cells.append((lo.lower(), hi.upper(), mass.upper()))

    def exterior(source_cut):
        mw = [(
            2*source_cut**(j+1)*(-a*source_cut**2).exp()/floor
        ).upper() for j in range(3)]
        return ((arb.pi()/b).sqrt()*(c1*mw[0]+b1*mw[2]+d1*mw[0]/(2*b))
                +b1*mw[1]/b).upper()

    tail_mass = exterior(outer)
    maximum = arb(0)
    for xlo, xhi, _ in radial_cells:
        total = tail_mass
        for ylo, yhi, mass in radial_cells:
            distance = max(arb(0), (xlo-yhi).lower(), (ylo-xhi).lower())
            spread = max((xhi-ylo).upper(), (yhi-xlo).upper())
            xylo, xyhi = (d*xlo*ylo).lower(), (d*xhi*yhi).upper()
            flo = (c0+b0*xylo-d1*d*spread**2).lower()
            fhi = (c1+b1*xyhi-d0*d*distance**2).upper()
            # Exact maximum of the negative branch over all w >= 0.
            neg = -flo if flo <= -g else (g*(-1-flo/g).exp()).upper()
            same = max(fhi, neg)
            alo = (c0*xylo).lower()
            if alo > 0:
                cross = (max(abs(flo), abs(fhi))*min(arb(1), (arb(9)/(4*alo)).upper())
                         +two_g_over_e*min(arb(1), (arb(9)/(2*alo)).upper())).upper()
                factor = ((same+min(same, cross))/2).upper()
            else:
                factor = same
            total += (mass*factor*(-r0*distance**2).exp()).upper()
        maximum = max(maximum, total.upper())

    # Beyond the last observation cell, core sources are separated.
    sep = outer-cutoff
    if not b*sep**2 > 1:
        raise ValueError("The separated polynomial-Gaussian is not decreasing")
    core_mass = sum(mass for _, _, mass in radial_cells[:core_count])
    separated = ((c1+b1*cutoff**2+b1*cutoff*sep+d1*sep**2)
                 *(-b*sep**2).exp()*core_mass)
    maximum = max(maximum, (separated+exterior(cutoff)).upper())
    return (maximum/dlow).upper()


def main():
    ctx.prec = 100
    slope = bound()
    if not slope < arb(90) or not 90*STEP < Q(1,4000):
        raise ValueError(f"Unverified improved continuation slope: {slope}")
    print("Fixed .786 signed-strip slope <", slope, "on [.786,.788].")
    print("Right step", STEP, "leaves reserve", Q(1,4000)-90*STEP)


if __name__ == "__main__":
    main()
